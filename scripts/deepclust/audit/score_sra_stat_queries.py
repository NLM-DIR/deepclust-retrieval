#!/usr/bin/env python3
"""Scan accession-sorted STAT once and score each run against query profiles."""
import argparse
import csv
import json
import math
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess
import io
import time

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

INVERTED = None
QUERY_GROUPS = None


def initialize_workers(groups, queries):
    global INVERTED, QUERY_GROUPS
    QUERY_GROUPS = groups
    INVERTED = []
    for group in groups:
        inverted = {}
        for index, query in enumerate(group):
            for tax_id, fraction in queries[query].items():
                inverted.setdefault(tax_id, []).append((index, fraction))
        INVERTED.append({tax: (np.asarray([p[0] for p in pairs], dtype=np.int32),
                                    np.asarray([p[1] for p in pairs], dtype=np.float64))
                         for tax, pairs in inverted.items()})


def score_group(task):
    """Compute exact base-2 Jensen–Shannon distances for one query group."""
    group, targets = task
    inverted = INVERTED[group]
    result = np.empty((len(targets), len(QUERY_GROUPS[group])), dtype=np.float64)
    for row, (_accession, profile) in enumerate(targets):
        # Non-overlapping probability mass contributes one bit of divergence.
        divergence = np.ones(len(QUERY_GROUPS[group]), dtype=np.float64)
        for tax, p in profile.items():
            match = inverted.get(tax)
            if match is None:
                continue
            indices, q = match
            correction = 0.5 * (p * np.log2(1.0 + q / p) + q * np.log2(1.0 + p / q))
            divergence[indices] -= correction
        result[row] = np.sqrt(np.clip(divergence, 0.0, 1.0))
    return group, result


def load_catalogue(path, zstdcat):
    process = subprocess.Popen([zstdcat, str(path)], stdout=subprocess.PIPE)
    stream = io.TextIOWrapper(process.stdout, encoding='utf-8', newline='')
    accessions = {row['acc'] for row in csv.DictReader(stream) if row['acc']}
    stream.close()
    if process.wait():
        raise RuntimeError('Catalogue decompression failed')
    return accessions


def load_queries(path):
    profiles = {}
    with path.open(newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            profiles.setdefault(row['acc'], {})[int(row['tax_id'])] = float(row['fraction'])
    if not profiles:
        raise ValueError('No query profiles supplied')
    return profiles


def group_targets(source, catalogue, unresolved, source_batch_rows):
    """Yield complete run profiles from one sequential pass of the sorted file."""
    fields = ['acc', 'tax_id', 'rank', 'name', 'self_count', 'total_count']
    parquet = pq.ParquetFile(source)
    current = None
    values = {}
    reasons = set()

    def finish():
        if current is None or current not in catalogue:
            return None
        catalogue.remove(current)
        total = sum(item[0] for item in values.values())
        if reasons or total <= 0:
            unresolved.writerow([current, ','.join(sorted(reasons)) or 'zero_self_count'])
            return None
        return current, {tax: item[0]/total for tax, item in values.items() if item[0] > 0}

    for batch in parquet.iter_batches(batch_size=source_batch_rows, columns=fields, use_threads=False):
        columns = [batch.column(i).to_pylist() for i in range(len(fields))]
        for acc, tax_id, rank, name, count, total_count in zip(*columns):
            if acc != current:
                target = finish()
                if target is not None:
                    yield target
                current, values, reasons = acc, {}, set()
            if acc not in catalogue:
                continue
            if tax_id is None or count is None or count < 0:
                reasons.add('missing_tax_id_or_invalid_self_count')
                continue
            value = (count, rank or '', name or '', total_count)
            if tax_id in values and values[tax_id] != value:
                reasons.add('conflicting_run_tax_id')
            else:
                values[tax_id] = value
    target = finish()
    if target is not None:
        yield target
    for accession in catalogue:
        unresolved.writerow([accession, 'no_stat_rows'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stat-sorted', required=True, type=Path)
    parser.add_argument('--logan-catalogue', required=True, type=Path)
    parser.add_argument('--zstdcat', required=True)
    parser.add_argument('--query-profiles', required=True, type=Path)
    parser.add_argument('--query-runs', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--temp-dir', required=True, type=Path)
    parser.add_argument('--workers', required=True, type=int)
    parser.add_argument('--batch-runs', required=True, type=int)
    parser.add_argument('--source-batch-rows', required=True, type=int)
    parser.add_argument('--compression', required=True, choices=['zstd'])
    parser.add_argument('--sort-threads', required=True, type=int)
    parser.add_argument('--sort-memory-limit', required=True)
    args = parser.parse_args()
    if min(args.workers, args.batch_runs, args.source_batch_rows, args.sort_threads) < 1:
        parser.error('worker, batch and thread counts must be positive')
    if args.output_dir.exists():
        parser.error('output-dir must be fresh')
    if not args.temp_dir.is_dir():
        parser.error('temp-dir must be an existing directory')
    args.output_dir.mkdir()
    unsorted_dir = args.output_dir / 'unsorted'
    sorted_dir = args.output_dir / 'sorted'
    unsorted_dir.mkdir(); sorted_dir.mkdir()
    csv.field_size_limit(100000000)
    start = time.monotonic()
    catalogue = load_catalogue(args.logan_catalogue, args.zstdcat)
    catalogue_size = len(catalogue)
    queries = load_queries(args.query_profiles)
    names = sorted(queries)
    groups = [names[i::args.workers] for i in range(args.workers)]
    groups = [group for group in groups if group]
    with args.query_runs.open(newline='') as handle, (args.output_dir/'unresolved_queries.tsv').open('x', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['acc', 'reason'])
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['status'] != 'included':
                writer.writerow([row['acc'], row['reason']])
    schema = pa.schema([('target_run', pa.string()), ('distance', pa.float64())])
    writers = {name: pq.ParquetWriter(unsorted_dir/(name+'.parquet'), schema, compression=args.compression) for name in names}
    scored = 0
    with (args.output_dir/'unresolved_targets.tsv').open('x', newline='') as output:
        unresolved = csv.writer(output, delimiter='\t', lineterminator='\n')
        unresolved.writerow(['acc', 'reason'])
        context = multiprocessing.get_context('spawn')
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=context,
                                 initializer=initialize_workers, initargs=(groups, queries)) as pool:
            targets = []

            def flush():
                nonlocal scored
                if not targets:
                    return
                accessions = pa.array([item[0] for item in targets], type=pa.string())
                tasks = [(group, targets) for group in range(len(groups))]
                for group, values in pool.map(score_group, tasks):
                    for column, name in enumerate(groups[group]):
                        writers[name].write_table(pa.Table.from_arrays(
                            [accessions, pa.array(values[:, column], type=pa.float64())], schema=schema))
                scored += len(targets)
                print(f'scored_target_runs={scored} elapsed_seconds={time.monotonic()-start:.1f}', flush=True)
                targets.clear()

            for target in group_targets(args.stat_sorted, catalogue, unresolved, args.source_batch_rows):
                targets.append(target)
                if len(targets) >= args.batch_runs:
                    flush()
            flush()
    for writer in writers.values(): writer.close()
    print('source scan complete; sorting per-query distances', flush=True)
    con = duckdb.connect(':memory:')
    con.execute('SET threads = ' + str(args.sort_threads))
    con.execute('SET memory_limit = ?', [args.sort_memory_limit])
    con.execute('SET temp_directory = ?', [str(args.temp_dir)])
    for name in names:
        destination = str(sorted_dir/(name+'.parquet')).replace("'", "''")
        sql = ("COPY (SELECT target_run, distance FROM read_parquet(?) ORDER BY distance, target_run) "
               "TO '" + destination + "' (FORMAT PARQUET, COMPRESSION ZSTD)")
        con.execute(sql, [str(unsorted_dir/(name+'.parquet'))])
        print(f'sorted_query={name}', flush=True)
    con.close()
    with (args.output_dir/'summary.json').open('x') as handle:
        json.dump({'stat_sorted': str(args.stat_sorted), 'logan_catalogue': str(args.logan_catalogue),
                   'query_profiles': str(args.query_profiles), 'query_runs': str(args.query_runs),
                   'catalogue_runs': catalogue_size, 'query_count': len(names), 'scored_runs': scored,
                   'unresolved_target_runs': len(catalogue), 'workers': args.workers,
                   'batch_runs': args.batch_runs, 'source_batch_rows': args.source_batch_rows,
                   'compression': args.compression, 'sort_threads': args.sort_threads,
                   'sort_memory_limit': args.sort_memory_limit, 'temp_dir': str(args.temp_dir),
                   'elapsed_seconds': time.monotonic()-start}, handle, indent=2)
        handle.write('\n')


if __name__ == '__main__':
    main()
