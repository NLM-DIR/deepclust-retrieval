#!/usr/bin/env python3
"""Cluster explicitly supplied SRA runs using local NCBI STAT Parquet files."""
import argparse
import csv
import json
import math
from pathlib import Path

import duckdb
import numpy as np
import pyarrow as pa
from scipy.cluster.hierarchy import leaves_list, linkage


def distance(a, b):
    """Jensen–Shannon distance in base 2 for sparse probability dictionaries."""
    value = 0.0
    for key in a.keys() | b.keys():
        x, y = a.get(key, 0.0), b.get(key, 0.0)
        mid = (x + y) / 2.0
        if x:
            value += 0.5 * x * math.log2(x / mid)
        if y:
            value += 0.5 * y * math.log2(y / mid)
    return math.sqrt(max(0.0, value))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--stat-glob', help='Explicit local Parquet glob; use only a complete source copy')
    source.add_argument('--stat-tsv', type=Path, help='Previously extracted six-column STAT TSV')
    parser.add_argument('--hit-table', type=Path, required=True, help='Headered TSV with run accessions')
    parser.add_argument('--run-column', required=True)
    parser.add_argument('--output-dir', type=Path, required=True, help='Fresh output directory')
    parser.add_argument('--temp-dir', type=Path, required=True, help='Explicit DuckDB temporary directory on VAST')
    parser.add_argument('--threads', type=int, required=True)
    parser.add_argument('--memory-limit', required=True, help='DuckDB memory limit, for example 4GB')
    parser.add_argument('--distance', choices=['jensen-shannon'], required=True)
    parser.add_argument('--linkage', choices=['single', 'complete', 'average'], required=True)
    parser.add_argument('--duplicate-policy', choices=['unresolved', 'collapse-identical'], required=True)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be positive')
    if not args.temp_dir.is_dir():
        parser.error('--temp-dir must be an existing directory')
    if args.output_dir.exists():
        parser.error('--output-dir must not already exist')
    with args.hit_table.open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not reader.fieldnames or args.run_column not in reader.fieldnames:
            parser.error('run column is missing from the hit table')
        hits = list(reader)
    runs = sorted({row[args.run_column].strip() for row in hits if row[args.run_column].strip()})
    if not runs:
        parser.error('no run accessions supplied')
    args.output_dir.mkdir()
    def source_rows():
        if args.stat_tsv:
            with args.stat_tsv.open(newline='') as source_handle:
                for row in csv.DictReader(source_handle, delimiter='\t'):
                    if row['acc'] not in entries:
                        continue
                    yield (row['acc'], int(row['tax_id']) if row['tax_id'] else None,
                           row['rank'], row['name'],
                           int(row['self_count']) if row['self_count'] else None,
                           int(row['total_count']) if row['total_count'] else None)
        else:
            con = duckdb.connect(':memory:')
            try:
                con.execute('SET threads = ' + str(args.threads))
                con.execute('SET memory_limit = ?', [args.memory_limit])
                con.execute('SET temp_directory = ?', [str(args.temp_dir)])
                con.register('requested_runs', pa.table({'acc': runs}))
                sql = '''SELECT s.acc, s.tax_id, s.rank, s.name, s.self_count, s.total_count
                         FROM read_parquet(?) AS s JOIN requested_runs AS r ON s.acc = r.acc'''
                batches = con.execute(sql, [args.stat_glob]).to_arrow_reader(65536)
                for batch in batches:
                    columns = [batch.column(i).to_pylist() for i in range(batch.num_columns)]
                    yield from zip(*columns)
            finally:
                con.close()
    raw = args.output_dir / 'stat_rows.tsv'
    entries = {run: {} for run in runs}
    problems = {run: [] for run in runs}
    seen = set()
    identical_duplicates = 0
    with raw.open('x', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['acc', 'tax_id', 'rank', 'name', 'self_count', 'total_count'])
        for acc, tax_id, rank, name, count, total in source_rows():
            writer.writerow([acc, tax_id, rank, name, count, total])
            seen.add(acc)
            if tax_id is None or count is None or count < 0:
                problems[acc].append('missing_tax_id_or_invalid_self_count')
            elif tax_id in entries[acc]:
                same = entries[acc][tax_id] == (count, rank or '', name or '', total)
                if same:
                    identical_duplicates += 1
                if not same or args.duplicate_policy == 'unresolved':
                    problems[acc].append('duplicate_run_tax_id' if same else 'conflicting_run_tax_id')
            else:
                entries[acc][tax_id] = (count, rank or '', name or '', total)
    profiles = {}
    with (args.output_dir/'runs.tsv').open('x', newline='') as out, (args.output_dir/'profiles.tsv').open('x', newline='') as prof:
        run_writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        prof_writer = csv.writer(prof, delimiter='\t', lineterminator='\n')
        run_writer.writerow(['acc', 'status', 'positive_self_count_sum', 'reason'])
        prof_writer.writerow(['acc', 'tax_id', 'rank', 'name', 'self_count', 'fraction'])
        for run in runs:
            total = sum(value[0] for value in entries[run].values())
            reasons = sorted(set(problems[run]))
            if run not in seen:
                reasons.append('no_stat_rows')
            elif not total:
                reasons.append('zero_self_count')
            if reasons:
                run_writer.writerow([run, 'unresolved', total, ','.join(reasons)])
                continue
            vector = {tax: value[0]/total for tax, value in entries[run].items() if value[0] > 0}
            profiles[run] = vector
            run_writer.writerow([run, 'included', total, ''])
            for tax, (count, rank, name, _total) in sorted(entries[run].items()):
                if count > 0:
                    prof_writer.writerow([run, tax, rank, name, count, count/total])
    included = sorted(profiles)
    condensed = []
    with (args.output_dir/'pairwise_distances.tsv').open('x', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['run_a', 'run_b', 'distance'])
        for i, a in enumerate(included):
            for b in included[i+1:]:
                d = distance(profiles[a], profiles[b])
                condensed.append(d)
                writer.writerow([a, b, d])
    if len(included) >= 2:
        tree = linkage(np.asarray(condensed), method=args.linkage)
        with (args.output_dir/'linkage.tsv').open('x', newline='') as out:
            writer = csv.writer(out, delimiter='\t', lineterminator='\n')
            writer.writerow(['left_node', 'right_node', 'distance', 'members'])
            writer.writerows(tree)
        order = [included[int(i)] for i in leaves_list(tree)]
    else:
        order = included
    with (args.output_dir/'leaf_order.tsv').open('x') as out:
        out.write('index\tacc\n')
        for index, run in enumerate(order):
            out.write(f'{index}\t{run}\n')
    with (args.output_dir/'summary.json').open('x') as out:
        json.dump({'stat_glob': args.stat_glob, 'stat_tsv': str(args.stat_tsv) if args.stat_tsv else None,
                   'duplicate_policy': args.duplicate_policy, 'identical_duplicates': identical_duplicates,
                   'hit_table': str(args.hit_table),
                   'run_column': args.run_column, 'input_rows': len(hits),
                   'requested_runs': len(runs), 'runs_with_stat_rows': len(seen),
                   'included_runs': len(included), 'unresolved_runs': len(runs)-len(included),
                   'distance': args.distance, 'linkage': args.linkage,
                   'threads': args.threads, 'memory_limit': args.memory_limit,
                   'temp_dir': str(args.temp_dir)}, out, indent=2)
        out.write('\n')


if __name__ == '__main__':
    main()
