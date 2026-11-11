#!/usr/bin/env python3
"""Expand representative DIAMOND hits to cluster members, preserving every hit field."""

from script_config import ArgumentParser, default_value, source_setting
import argparse
import bisect
import collections
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import time

import duckdb
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

COLUMNS = 'qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore'.split()


def report(message):
    print(datetime.datetime.now().astimezone().isoformat(), message, flush=True)


def fingerprint(path):
    stat = path.stat()
    return dict(path=str(path.resolve()), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def expand(hits, sequences, index, output, index_database=None,threads=None,memory_limit=None,hits_manifest=None):
    started = time.monotonic()
    receipt = Path(str(output) + '.json')
    partial = Path(str(output) + '.partial')
    if any(p.exists() for p in [output, partial, receipt]):
        raise FileExistsError('Output, partial output, or receipt already exists')
    columns=list(COLUMNS)
    if hits_manifest is not None:
        columns=json.loads(Path(hits_manifest).read_text())['columns']
        if not isinstance(columns,list) or columns[:len(COLUMNS)]!=COLUMNS or len(set(columns))!=len(columns):
            raise ValueError('Hit manifest must preserve the standard BLAST column prefix without duplicates')
    rows = []
    by_cluster = collections.defaultdict(list)
    with hits.open(newline='') as handle:
        for number, row in enumerate(csv.reader(handle, delimiter='\t'), 1):
            if len(row) != len(columns):
                raise ValueError('Expected %s declared hit columns at row %s' % (len(columns),number))
            rows.append(row)
            by_cluster[row[1]].append(row)
    if not rows:
        raise ValueError('Hit file is empty')
    targets = sorted(by_cluster)
    report('INPUT %s hit rows; %s distinct representative IDs' % (len(rows), len(targets)))
    # This input is a search of the representative database: sseqid is the cluster key.
    # Confirm every key in f2 below, including keys absent from the cluster index.
    con = duckdb.connect(str(index_database), read_only=True) if index_database else duckdb.connect()
    con.execute('SET threads = ?', [threads if threads is not None else default_value(__file__,'threads')])
    con.execute('SET memory_limit = ?', [memory_limit if memory_limit is not None else default_value(__file__,'memory_limit')])
    con.execute('CREATE TEMP TABLE requested(cluster_id VARCHAR)')
    con.executemany('INSERT INTO requested VALUES (?)', [(x,) for x in targets])
    if index_database:
        indexed = con.execute('SELECT i.CLUSTER, i.NMEMBER, i.RowGroup FROM clust_idx i '
                              'JOIN requested r ON i.CLUSTER=r.cluster_id').fetchall()
    else:
        indexed = con.execute('SELECT i.CLUSTER, i.NMEMBER, i.RowGroup FROM read_parquet(?) i '
                              'JOIN requested r ON i.CLUSTER=r.cluster_id', [str(index)]).fetchall()
    expected = {}
    indexed_groups = {}
    for key, size, groups in indexed:
        if key in expected:
            raise ValueError('Duplicate cluster index key: ' + key)
        expected[key] = int(size)
        indexed_groups[key] = {int(x) for x in groups.split(',')}
    con.close()
    report('INDEX %s clusters found; checking %s other IDs in sequence Parquet' %
           (len(expected), len(targets) - len(expected)))
    parquet = pq.ParquetFile(sequences)
    candidates = []
    located = set()
    # Sorted cluster statistics allow pruning without scanning the 1.7 TB sequence file.
    for group in range(parquet.num_row_groups):
        stat = parquet.metadata.row_group(group).column(parquet.schema_arrow.get_field_index('f2')).statistics
        if stat is None or not stat.has_min_max:
            raise ValueError('Missing f2 row-group bounds; refusing an unbounded full scan')
        lo, hi = stat.min, stat.max
        if isinstance(lo, bytes):
            lo, hi = lo.decode(), hi.decode()
        first = bisect.bisect_left(targets, lo)
        last = bisect.bisect_right(targets, hi)
        selected = targets[first:last]
        if selected:
            candidates.append((group, selected))
            located.update(selected)
    missing_bounds = set(targets) - located
    if missing_bounds:
        raise ValueError('Hit IDs outside sequence cluster bounds: ' + repr(sorted(missing_bounds)))
    report('EXTRACT %s candidate row groups; reading protein IDs, sequences, and cluster IDs' % len(candidates))
    counts = collections.Counter()
    unique_proteins = set()
    groups_seen = collections.defaultdict(set)
    output_rows = 0
    output.parent.mkdir(parents=True, exist_ok=True)
    last_report = time.monotonic()
    with partial.open('x', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(columns + ['cluster_id', 'member_id', 'member_sequence'])
        for position, (group, selected) in enumerate(candidates, 1):
            table = parquet.read_row_group(group, columns=['f0', 'f1', 'f2'], use_threads=False)
            table = table.filter(pc.is_in(table['f2'], value_set=pa.array(selected)))
            for batch in table.to_batches(max_chunksize=16384):
                values = batch.to_pydict()
                for member, sequence, cluster in zip(values['f0'], values['f1'], values['f2']):
                    if member is None or sequence is None or cluster is None:
                        raise ValueError('Null member ID, sequence, or cluster ID')
                    counts[cluster] += 1
                    unique_proteins.add(member)
                    groups_seen[cluster].add(group)
                    for row in by_cluster[cluster]:
                        writer.writerow(row + [cluster, member, sequence])
                        output_rows += 1
            if time.monotonic() - last_report >= 30:
                report('PROGRESS %s/%s row groups; %s members; %s output rows' %
                       (position, len(candidates), sum(counts.values()), output_rows))
                last_report = time.monotonic()
        handle.flush()
        os.fsync(handle.fileno())
    missing = set(targets) - set(counts)
    if missing:
        raise ValueError('Representative IDs not found as cluster keys: ' + repr(sorted(missing)))
    for cluster, count in counts.items():
        if cluster in expected:
            if count != expected[cluster]:
                raise ValueError('NMEMBER mismatch for %s: %s != %s' % (cluster, count, expected[cluster]))
            if not groups_seen[cluster].issubset(indexed_groups[cluster]):
                raise ValueError('Cluster row groups disagree with index for ' + cluster)
    if output_rows != sum(len(by_cluster[k]) * n for k, n in counts.items()):
        raise ValueError('Expanded output count mismatch')
    digest = hashlib.sha256()
    with partial.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 2**20), b''):
            digest.update(block)
    partial.replace(output)
    result = dict(status='complete', hits=fingerprint(hits),hit_columns=columns,
                  hits_manifest=fingerprint(Path(hits_manifest)) if hits_manifest is not None else None,
                  hits_sha256=hashlib.sha256(hits.read_bytes()).hexdigest(),
                  sequences=fingerprint(sequences), index=fingerprint(index),
                  index_database=fingerprint(index_database) if index_database else None,
                  duckdb_version=duckdb.__version__, pyarrow_version=pa.__version__,
                  hit_rows=len(rows), distinct_hits=len(targets), clusters=len(counts),
                  indexed_clusters=len(expected), unindexed_clusters=len(counts)-len(expected),
                  verified_singletons=sum(n == 1 for n in counts.values()),
                  cluster_members=sum(counts.values()), unique_proteins=len(unique_proteins), output_rows=output_rows,
                  output_sha256=digest.hexdigest(), elapsed_seconds=time.monotonic()-started,
                  cluster_sizes=dict(sorted(counts.items())))
    receipt.write_text(json.dumps(result, indent=2) + '\n')
    report('COMPLETE %s clusters; %s proteins retrieved from Parquet; %s expanded hit rows; %.1f seconds' %
           (len(counts), len(unique_proteins), output_rows, result['elapsed_seconds']))
    return result


if __name__ == '__main__':
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--hits', required=True, type=Path)
    parser.add_argument('--hits-manifest',type=Path,help='Explicit DIAMOND manifest declaring every input column, including appended coverage fields')
    parser.add_argument('--sequences', required=True, type=Path)
    parser.add_argument('--index', required=True, type=Path)
    parser.add_argument('--index-database', type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--threads',type=int,default=default_value(__file__,'threads'))
    parser.add_argument('--memory-limit',default=default_value(__file__,'memory_limit'))
    args = parser.parse_args()
    expand(args.hits, args.sequences, args.index, args.output, args.index_database,args.threads,args.memory_limit,args.hits_manifest)
