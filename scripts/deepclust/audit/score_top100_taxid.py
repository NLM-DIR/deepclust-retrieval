#!/usr/bin/env python3
"""Compare top-taxon profiles in one taxon-ordered pass."""
import argparse
import csv
import io
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('stat', 'catalogue', 'zstdcat', 'queries', 'query-runs', 'output'):
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--workers', type=int, required=True)
    parser.add_argument('--batch-rows', type=int, required=True)
    parser.add_argument('--output-batch-rows', type=int, required=True)
    args = parser.parse_args()
    if min(args.workers, args.batch_rows, args.output_batch_rows) < 1:
        parser.error('worker and batch counts must be positive')
    output = Path(args.output)
    output.mkdir()
    sorted_dir = output / 'sorted'
    sorted_dir.mkdir()
    start = time.monotonic()
    csv.field_size_limit(100000000)
    print('loading catalogue', flush=True)
    process = subprocess.Popen([args.zstdcat, args.catalogue], stdout=subprocess.PIPE)
    names, positions = [], {}
    with io.TextIOWrapper(process.stdout, encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream):
            acc = row['acc']
            if acc and acc not in positions:
                positions[acc] = len(names)
                names.append(acc)
    if process.wait():
        raise RuntimeError('catalogue decompression failed')
    print(f'catalogue_runs={len(names)} elapsed_seconds={time.monotonic()-start:.1f}', flush=True)

    profiles = {}
    with open(args.queries, newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            profiles.setdefault(row['acc'], {})
            if row['tax_id'] and float(row['fraction']) > 0:
                profiles[row['acc']][int(row['tax_id'])] = float(row['fraction'])
    query_names = sorted(profiles)
    by_tax = {}
    for qi, name in enumerate(query_names):
        for tax, fraction in profiles[name].items():
            by_tax.setdefault(tax, []).append((qi, fraction))
    query_taxa = pa.array(sorted(by_tax), type=pa.int32())
    print(f'query_profiles={len(query_names)} query_taxa={len(by_tax)} allocating_accumulators', flush=True)
    corrections = np.zeros((len(query_names), len(names)), dtype=np.float64)
    statuses = np.zeros(len(names), dtype=np.uint8)
    codes = {'ok': 1, 'conflicting_or_invalid': 2, 'zero_self_count': 3}
    query_groups = [{tax: [(q, f) for q, f in pairs if q % args.workers == group]
                     for tax, pairs in by_tax.items()} for group in range(args.workers)]

    def update_group(task):
        group, postings = task
        lookup = query_groups[group]
        for tax, ids, target_fractions in postings:
            for query_index, q in lookup.get(tax, ()):
                p = target_fractions
                value = 0.5 * (p * np.log2(1.0 + q / p) + q * np.log2(1.0 + p / q))
                corrections[query_index, ids] += value

    rows = 0
    columns = ['acc', 'tax_id', 'position', 'fraction', 'status']
    parquet = pq.ParquetFile(args.stat)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for batch in parquet.iter_batches(batch_size=args.batch_rows, columns=columns, use_threads=False):
            acc, tax, position, fraction, status = [batch.column(i) for i in range(5)]
            first = pc.equal(position, 1)
            first_names = pc.filter(acc, first).to_pylist()
            first_status = pc.filter(status, first).to_pylist()
            for name, state in zip(first_names, first_status):
                ix = positions.get(name)
                if ix is not None:
                    statuses[ix] = codes.get(state, 2)
            mask = pc.and_(pc.is_in(tax, value_set=query_taxa), pc.equal(status, 'ok'))
            mask = pc.fill_null(mask, False)
            selected = pc.filter(tax, mask).to_numpy(zero_copy_only=False)
            if len(selected):
                selected_acc = pc.filter(acc, mask).to_pylist()
                p = pc.filter(fraction, mask).to_numpy(zero_copy_only=False)
                boundaries = np.r_[0, np.flatnonzero(selected[1:] != selected[:-1]) + 1, len(selected)]
                postings = []
                for begin, end in zip(boundaries[:-1], boundaries[1:]):
                    ids = np.fromiter((positions.get(a, -1) for a in selected_acc[begin:end]), dtype=np.int64)
                    keep = ids >= 0
                    if keep.any():
                        postings.append((int(selected[begin]), ids[keep], p[begin:end][keep]))
                list(pool.map(update_group, ((group, postings) for group in range(args.workers))))
            rows += batch.num_rows
            if rows % (args.batch_rows * 64) == 0:
                print(f'stat_rows_read={rows} elapsed_seconds={time.monotonic()-start:.1f}', flush=True)
    valid = np.flatnonzero(statuses == 1)
    print(f'scan_complete stat_rows={rows} valid_targets={len(valid)} elapsed_seconds={time.monotonic()-start:.1f}', flush=True)
    with (output / 'unresolved_targets.tsv').open('x', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['acc', 'reason'])
        reasons = {0: 'no_stat_rows', 2: 'conflicting_or_invalid', 3: 'zero_self_count'}
        for i in np.flatnonzero(statuses != 1):
            writer.writerow([names[i], reasons[int(statuses[i])]])
    with open(args.query_runs, newline='') as handle, (output/'unresolved_queries.tsv').open('x', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['acc', 'reason'])
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['status'] != 'included':
                writer.writerow([row['acc'], row['reason']])
    target_names = pa.array(names, type=pa.string())
    schema = pa.schema([('target_run', pa.string()), ('distance', pa.float64())])
    for qi, name in enumerate(query_names):
        distances = np.sqrt(np.clip(1.0 - corrections[qi, valid], 0.0, 1.0))
        order = np.argsort(distances, kind='stable')
        with pq.ParquetWriter(sorted_dir / (name+'.parquet'), schema, compression='zstd') as writer:
            for begin in range(0, len(order), args.output_batch_rows):
                chosen = order[begin:begin+args.output_batch_rows]
                indices = valid[chosen]
                writer.write_table(pa.Table.from_arrays([pc.take(target_names, pa.array(indices)),
                                                         pa.array(distances[chosen])], schema=schema))
        print(f'sorted_query={name} elapsed_seconds={time.monotonic()-start:.1f}', flush=True)
    with (output/'summary.json').open('x') as handle:
        json.dump({'catalogue_runs': len(names), 'valid_targets': len(valid), 'queries': len(query_names),
                   'stat_rows_read': rows, 'stat': args.stat, 'catalogue': args.catalogue,
                   'query_profiles': args.queries}, handle, indent=2)
        handle.write('\n')
    print(f'finished elapsed_seconds={time.monotonic()-start:.1f}', flush=True)


if __name__ == '__main__':
    main()
