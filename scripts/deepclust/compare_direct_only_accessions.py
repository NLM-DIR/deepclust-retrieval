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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text())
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
