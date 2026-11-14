#!/usr/bin/env python3
"""Resolve direct-only hit accessions against a complete index, preserving hit rows."""

import argparse
import bisect
import collections
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import time

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq


def save(path, value):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(path)


def lookup_bucket(root, bucket, accessions, receipt):
    path = root / 'buckets' / (bucket + '.parquet')
    stat = path.stat()
    if (stat.st_size, stat.st_mtime_ns) != (receipt['bytes'], receipt['mtime_ns']):
        raise RuntimeError('Bucket changed since final checksum validation: ' + bucket)
    p = pq.ParquetFile(path)
    try:
        bounds = [p.metadata.row_group(i).column(0).statistics for i in range(p.num_row_groups)]
        maxima = [s.max for s in bounds]
        selected = collections.defaultdict(set)
        for accession in accessions:
            for rg in range(bisect.bisect_left(maxima, accession), len(bounds)):
                if bounds[rg].min > accession:
                    break
                selected[rg].add(accession)
        results = []
        for rg, targets in sorted(selected.items()):
            table = p.read_row_group(rg, use_threads=False)
            results.extend(table.filter(pc.is_in(table['accession'], value_set=pa.array(sorted(targets)))).to_pylist())
        return results, len(selected)
    finally:
        p.close()


def summarize_strategy(config):
    """Calculate comparison metrics from completed exports without repeating lookups."""
    clusters = collections.defaultdict(set)
    with open(config['source_expansion']) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            clusters[row['cluster_id']].add(row['member_id'])
    expanded = set().union(*clusters.values())
    with open(config['direct_hits']) as f:
        direct = {row['sseqid'] for row in csv.DictReader(f, delimiter='\t')}
    summary_path = Path(config['summary']); summary = json.loads(summary_path.read_text())
    if summary['status'] != 'complete' or summary['input_accessions'] != len(direct - expanded):
        raise RuntimeError('Comparison inputs disagree with completed lookup')
    with open(summary['output']) as f:
        mapped_clusters = {row['cluster_id'] for row in csv.DictReader(f, delimiter='\t') if row['cluster_id']}
    common = len(expanded & direct)
    available = len(direct) - summary['categories'].get('accession_absent_from_sequence_parquet', 0)
    ranked = [dict(cluster_id=k, expanded_unique_members=len(v), direct_hit_members=len(v & direct),
                   expanded_without_direct_hit=len(v - direct), support_percent=100 * len(v & direct) / len(v))
              for k, v in clusters.items()]
    ranked.sort(key=lambda row: (-row['expanded_without_direct_hit'], row['cluster_id']))
    with open(config['cluster_ranking_output'], 'x') as f:
        writer = csv.DictWriter(f, fieldnames=list(ranked[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(ranked)
    rep = json.loads(Path(config['representative_search_summary']).read_text())
    full = json.loads(Path(config['direct_search_summary']).read_text())
    expansion = json.loads(Path(config['expansion_summary']).read_text())
    rep_seconds = rep['wall_seconds_including_queue'] + expansion['elapsed_seconds']
    summary['strategy_comparison'] = dict(
        expanded_unique_proteins=len(expanded), direct_unique_proteins=len(direct), common=common,
        expanded_only=len(expanded - direct), direct_only=len(direct - expanded), union=len(expanded | direct),
        selected_clusters=len(clusters), direct_hit_coverage_percent=100 * common / len(direct),
        expansion_direct_support_percent=100 * common / len(expanded), jaccard_percent=100 * common / len(expanded | direct),
        expansion_candidates_per_supported_hit=len(expanded) / common,
        direct_hits_accounted_for_in_parquet=available,
        parquet_accounted_direct_hit_coverage_percent=100 * common / available,
        parquet_accounting_basis='Common IDs occur in the verified Parquet cluster expansion; direct-only IDs use the complete accession index.',
        unselected_cluster_representatives_also_found_by_full_search=len(mapped_clusters & direct),
        representative_search_plus_expansion_seconds=rep_seconds,
        full_search_seconds=full['wall_seconds_including_queue'],
        observed_wall_time_ratio=full['wall_seconds_including_queue'] / rep_seconds,
        observed_worker_time_ratio=full['total_worker_seconds'] / rep['total_worker_seconds'],
        caveats='Direct DIAMOND hits are a reference set, not biological truth. Search populations/search spaces differ. Wall time includes queues and is not an intrinsic speed guarantee. Representative timing is the coverage rerun; expansion timing is the earlier verified expansion of the identical representative subject set.',
        cluster_ranking_output=config['cluster_ranking_output'],
        top_clusters_by_expanded_without_direct_hit=ranked[:config['ranked_cluster_count']])
    save(summary_path, summary)
    print(json.dumps(summary['strategy_comparison'], indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    parser.add_argument('--summarize-existing', action='store_true')
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text())
    if args.summarize_existing:
        summarize_strategy(config)
        return
    root = Path(config['index_directory'])
    output = Path(config['output']); summary_path = Path(config['summary'])
    if output.exists() or summary_path.exists():
        raise RuntimeError('Refusing to overwrite existing comparison results')
    spec = importlib.util.spec_from_file_location('frozen_index', root / 'worker.py')
    frozen = importlib.util.module_from_spec(spec); spec.loader.exec_module(frozen)
    original = json.loads((root / 'config.json').read_text())
    frozen.checked(original)
    complete = json.loads((root / 'complete.json').read_text())
    if complete['status'] != 'complete' or complete['manifest_sha256'] != frozen.sha(root / 'manifest.json'):
        raise RuntimeError('Invalid index completion receipt')
    if len(complete['buckets']) != 256 or sum(r['rows'] for r in complete['buckets']) != complete['rows']:
        raise RuntimeError('Incomplete bucket population')
    ids = set(Path(config['ids']).read_text().splitlines())
    selected_clusters = set(); expanded_members = set()
    with open(config['source_expansion']) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            selected_clusters.add(row['cluster_id']); expanded_members.add(row['member_id'])
    hits = collections.defaultdict(list); all_direct = set()
    with open(config['direct_hits']) as f:
        reader = csv.DictReader(f, delimiter='\t'); columns = reader.fieldnames
        for row in reader:
            all_direct.add(row['sseqid'])
            if row['sseqid'] in ids:
                hits[row['sseqid']].append(row)
    if ids != all_direct - expanded_members or set(hits) != ids:
        raise RuntimeError('Input IDs are not exactly the direct-only accession set')
    grouped = collections.defaultdict(list)
    for accession in sorted(ids):
        grouped[hashlib.md5(accession.encode()).hexdigest()[:2]].append(accession)
    progress = dict(status='running', started=time.time(), input_accessions=len(ids),
                    buckets_completed=0, row_groups_read=0, membership_rows_found=0)
    progress_path = summary_path.with_name(summary_path.stem + '.progress.json')
    save(progress_path, progress)
    matches = collections.defaultdict(list)
    with ThreadPoolExecutor(max_workers=config['workers']) as pool:
        futures = [pool.submit(lookup_bucket, root, bucket, accessions, complete['buckets'][int(bucket, 16)])
                   for bucket, accessions in grouped.items()]
        for future in as_completed(futures):
            rows, rg = future.result()
            for row in rows:
                matches[row['accession']].append(row)
            progress['buckets_completed'] += 1; progress['row_groups_read'] += rg
            progress['membership_rows_found'] += len(rows); progress['updated'] = time.time()
            save(progress_path, progress)
    categories = collections.Counter(); cluster_members = collections.defaultdict(set)
    examples = collections.defaultdict(list); output_rows = 0
    tmp = output.with_suffix(output.suffix + '.partial')
    with tmp.open('x') as out:
        writer = csv.DictWriter(out, fieldnames=columns + ['cluster_id', 'source_row_group', 'comparison_status'],
                                delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for accession in sorted(ids):
            rows = sorted(matches.get(accession, []), key=lambda x: (x['cluster'], x['source_row_group']))
            if not rows:
                category = 'accession_absent_from_sequence_parquet'
                rows = [dict(cluster='', source_row_group='')]
            elif any(row['cluster'] in selected_clusters for row in rows):
                category = 'selected_cluster_member_missing_from_expansion'
            else:
                category = 'cluster_not_selected_by_representative_search'
            categories[category] += 1
            if len(examples[category]) < 10:
                best = max(hits[accession], key=lambda h: float(h['bitscore']))
                examples[category].append(dict(accession=accession, clusters=sorted({x['cluster'] for x in rows if x['cluster']}),
                                               best_hit=best))
            for row in rows:
                if row['cluster']:
                    cluster_members[row['cluster']].add(accession)
                for hit in hits[accession]:
                    writer.writerow(dict(hit, cluster_id=row['cluster'], source_row_group=row['source_row_group'],
                                         comparison_status=category)); output_rows += 1
    tmp.replace(output)
    result = dict(progress, status='complete', finished=time.time(), categories=dict(categories),
                  input_accessions=len(ids), mapped_accessions=len(matches), distinct_mapped_clusters=len(cluster_members),
                  output_rows=output_rows, output=str(output), output_sha256=frozen.sha(output),
                  input_sha256=frozen.sha(config['ids']), index_completion_sha256=frozen.sha(root / 'complete.json'),
                  comparison_units='Exact accession IDs; absence does not prove absence of the amino-acid sequence under another ID.',
                  top_clusters=[dict(cluster=k, direct_only_members=len(v), representative_selected=k in selected_clusters,
                                     representative_in_direct_hits=k in all_direct)
                                for k, v in sorted(cluster_members.items(), key=lambda item: (-len(item[1]), item[0]))[:20]],
                  examples=dict(examples))
    save(summary_path, result); save(progress_path, dict(progress, status='complete', finished=result['finished']))
    print(json.dumps({'categories': result['categories'], 'mapped_accessions': len(matches),
                      'distinct_mapped_clusters': len(cluster_members), 'output': str(output)}), flush=True)


if __name__ == '__main__':
    main()
