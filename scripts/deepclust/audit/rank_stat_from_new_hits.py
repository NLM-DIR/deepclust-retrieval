#!/usr/bin/env python3
"""Find unsearched LOGAN candidates near STAT profiles of newly hit runs."""
import argparse
import bisect
import csv
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq


def table(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def groups_covering(parquet, column, sorted_values):
    index = parquet.schema_arrow.get_field_index(column)
    selected = []
    for number in range(parquet.metadata.num_row_groups):
        group = parquet.metadata.row_group(number)
        stats = group.column(index).statistics
        if stats is None:
            selected.append(number)
        elif not stats.has_min_max:
            if stats.null_count is None or stats.null_count < group.num_rows:
                selected.append(number)
        else:
            at = bisect.bisect_left(sorted_values, stats.min)
            if at < len(sorted_values) and sorted_values[at] <= stats.max:
                selected.append(number)
    return selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    with open(args.config) as handle:
        cfg = json.load(handle)
    root = Path(cfg['output']); root.mkdir()
    start = time.monotonic()
    with open(cfg['initial_summary']) as handle:
        initial = json.load(handle)['runs']
    followup = table(cfg['followup_runs'])
    extension = [r for r in table(cfg['extension_runs']) if r['status'] == 'complete']
    searched = initial + followup + extension
    hit_runs = {row['run'] for row in searched if int(row['hits']) > 0}
    excluded = {row['run'] for row in searched}
    excluded.update(row['acc'] for row in table(cfg['original_query_runs']))
    print(f'hit_query_runs={len(hit_runs)} excluded_prior_runs={len(excluded)}', flush=True)

    full = pq.ParquetFile(cfg['accession_sorted_stat'])
    query_list = sorted(hit_runs)
    rowgroups = groups_covering(full, 'acc', query_list)
    print(f'query_lookup_rowgroups={len(rowgroups)} of {full.metadata.num_row_groups}', flush=True)
    query_set = pa.array(query_list, type=pa.string())
    fields = ['acc', 'tax_id', 'rank', 'name', 'self_count', 'total_count']
    profiles = {acc: {} for acc in query_list}
    reasons = {acc: set() for acc in query_list}
    found = set()
    for n, group in enumerate(rowgroups, 1):
        batch = full.read_row_group(group, columns=fields)
        subset = batch.filter(pc.is_in(batch.column('acc'), value_set=query_set))
        if subset.num_rows:
            cols = [subset.column(name).to_pylist() for name in fields]
            for acc, tax, rank, name, count, total in zip(*cols):
                found.add(acc)
                if tax is None or count is None or count < 0:
                    reasons[acc].add('missing_tax_id_or_invalid_self_count')
                    continue
                value = (count, rank, name, total)
                previous = profiles[acc].get(tax)
                if previous is not None and previous != value:
                    reasons[acc].add('conflicting_run_tax_id')
                else:
                    profiles[acc][tax] = value
        if n % 100 == 0:
            print(f'query_lookup_groups_read={n}/{len(rowgroups)} elapsed_seconds={time.monotonic()-start:.1f}', flush=True)
    del full
    query_profiles = {}
    with (root/'query_profiles_top100.tsv').open('x', newline='') as out, (root/'unresolved_queries.tsv').open('x', newline='') as unresolved:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['acc','position','tax_id','self_count','fraction'])
        uw = csv.writer(unresolved, delimiter='\t', lineterminator='\n'); uw.writerow(['acc','reason'])
        for acc in query_list:
            if acc not in found:
                uw.writerow([acc, 'no_stat_rows']); continue
            if reasons[acc]:
                uw.writerow([acc, ','.join(sorted(reasons[acc]))]); continue
            values = [(tax, item[0]) for tax, item in profiles[acc].items() if item[0] > 0]
            values.sort(key=lambda v: (-v[1], v[0])); values = values[:100]
            total = sum(value for _, value in values)
            if not total:
                uw.writerow([acc, 'zero_self_count']); continue
            query_profiles[acc] = {tax: count/total for tax, count in values}
            for position in range(1, 101):
                if position <= len(values):
                    tax, count = values[position-1]; writer.writerow([acc, position, tax, count, format(count/total, '.17g')])
                else:
                    writer.writerow([acc, position, '', 0, 0])
    del profiles
    query_names = sorted(query_profiles)
    if not query_names:
        raise RuntimeError('No usable new-hit query profiles')
    print(f'usable_query_profiles={len(query_names)} unresolved={len(query_list)-len(query_names)}', flush=True)

    candidates = {}
    with open(cfg['candidate_contigs'], newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            acc = row['accession']
            if acc not in excluded:
                candidates[acc] = row['v1_0_status']
    print(f'unsearched_contig_candidates={len(candidates)} intersecting_usable_catalogue', flush=True)
    names, positions = [], {}
    valid = pq.ParquetFile(cfg['valid_targets'])
    for batch in valid.iter_batches(batch_size=cfg['batch_rows'], columns=['target_run'], use_threads=False):
        for acc in batch.column(0).to_pylist():
            if acc in candidates and acc not in positions:
                positions[acc] = len(names); names.append(acc)
    print(f'eligible_unsearched_targets={len(names)} allocating_accumulators', flush=True)
    corrections = np.zeros((len(query_names),len(names)), dtype=np.float64)
    by_tax = {}
    for qi, name in enumerate(query_names):
        for tax, fraction in query_profiles[name].items():
            by_tax.setdefault(tax, []).append((qi, fraction))
    taxa = sorted(by_tax); tax_set = pa.array(taxa, type=pa.int32())
    groups = [{tax: [(q, f) for q, f in pairs if q % cfg['workers'] == i]
               for tax, pairs in by_tax.items()} for i in range(cfg['workers'])]

    def update(task):
        group, postings = task
        for tax, ids, p in postings:
            for qi, q in groups[group].get(tax, ()):
                corrections[qi, ids] += 0.5*(p*np.log2(1+q/p)+q*np.log2(1+p/q))

    source = pq.ParquetFile(cfg['taxid_sorted_top100'])
    selected = groups_covering(source, 'tax_id', taxa)
    print(f'query_taxa={len(taxa)} selected_taxon_rowgroups={len(selected)} of {source.metadata.num_row_groups}', flush=True)
    with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
        for n, group in enumerate(selected, 1):
            data = source.read_row_group(group, columns=['acc','tax_id','fraction','status'])
            mask = pc.fill_null(pc.and_(pc.is_in(data.column('tax_id'), value_set=tax_set),pc.equal(data.column('status'),'ok')),False)
            data = data.filter(mask)
            if data.num_rows:
                acc = data.column('acc').to_pylist()
                tax = data.column('tax_id').combine_chunks().to_numpy(zero_copy_only=False)
                fractions = data.column('fraction').combine_chunks().to_numpy(zero_copy_only=False)
                bounds = np.r_[0,np.flatnonzero(tax[1:] != tax[:-1])+1,len(tax)]
                postings = []
                for begin, end in zip(bounds[:-1],bounds[1:]):
                    ids = np.fromiter((positions.get(a,-1) for a in acc[begin:end]),dtype=np.int64)
                    keep = ids >= 0
                    if keep.any():postings.append((int(tax[begin]),ids[keep],fractions[begin:end][keep]))
                list(pool.map(update,((i,postings) for i in range(cfg['workers']))))
            if n % 100 == 0:
                print(f'taxon_groups_read={n}/{len(selected)} elapsed_seconds={time.monotonic()-start:.1f}', flush=True)
    print('target scan complete; selecting nearest query and distance threshold', flush=True)
    results = []
    for begin in range(0,len(names),cfg['batch_rows']):
        end = min(len(names),begin+cfg['batch_rows']);block = corrections[:,begin:end]
        best = np.argmax(block,axis=0); columns = np.arange(end-begin)
        distances = np.sqrt(np.clip(1.0-block[best,columns],0.0,1.0))
        for ix in np.flatnonzero(distances < cfg['distance_limit']):
            acc = names[begin+int(ix)]
            results.append((acc,query_names[int(best[ix])],float(distances[ix]),candidates[acc]))
    results.sort(key=lambda row:(row[2],row[0]))
    with (root/'ranked_candidates.tsv').open('x',newline='') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(['target_run','closest_new_hit_run','distance','v1_0_contig_status'])
        writer.writerows(results)
    summary={'hit_query_runs':len(hit_runs),'usable_query_profiles':len(query_names),
             'excluded_prior_runs':len(excluded),'eligible_unsearched_targets':len(names),
             'matching_candidates':len(results),'distance_rule':'strictly less than '+str(cfg['distance_limit']),
             'taxon_rowgroups_read':len(selected),'elapsed_seconds':round(time.monotonic()-start,1)}
    with (root/'summary.json').open('x') as handle:json.dump(summary,handle,indent=2);handle.write('\n')
    print('finished '+json.dumps(summary),flush=True)


if __name__ == '__main__':
    main()
