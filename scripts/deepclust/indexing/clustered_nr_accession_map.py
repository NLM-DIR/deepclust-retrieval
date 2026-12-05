#!/usr/bin/env python3
"""Bulk-export ClusteredNR representative to every accession in NR records.

The ClusteredNR metadata and NR BLAST database are separate releases. NR
accessions belonging to one sequence record are expanded together when at
least one accession on that record appears as a ClusteredNR member.
"""
import argparse
import collections
import gzip
import itertools
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import time


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ('cluster-metadata', 'clustered-nr-db', 'nr-db', 'blastdbcmd', 'work-dir', 'output', 'sort-memory'):
        p.add_argument('--' + opt, required=True)
    p.add_argument('--sort-threads', required=True, type=int)
    a = p.parse_args()
    if sqlite3.sqlite_version_info < (3, 37, 0):
        p.error('SQLite 3.37 or newer is required for the STRICT source tables')
    work = Path(a.work_dir).resolve()
    output = Path(a.output).resolve()
    if not work.is_dir() or not output.parent.is_dir():
        p.error('Work and output directories must already exist')
    if a.sort_threads < 1 or not output.name.endswith('.gz'):
        p.error('Positive sort threads and a .gz output are required')
    paths = {name: work / name for name in ('nr_accessions.tsv.gz', 'clustered_nr_representatives.tsv.gz', 'cluster_members.tsv.gz', 'accession_sort.txt', 'record_sort.txt')}
    paths['partial'] = Path(str(output) + '.partial')
    if any(path.exists() for path in (*paths.values(), output)):
        raise FileExistsError('A dump, intermediate, partial, or output already exists')
    tmp = work / 'sort-tmp'
    tmp.mkdir(exist_ok=False)
    env = dict(os.environ, LC_ALL='C', TMPDIR=str(tmp))
    started = time.monotonic()
    metadata = Path(a.cluster_metadata).resolve(strict=True)
    before = metadata.stat()
    db = sqlite3.connect(metadata.as_uri() + '?mode=ro', uri=True)
    query = ('SELECT C.representative_id, C.member_accession, R.accession '
             'FROM ClusterInfo C LEFT JOIN Representative R ON R.id=C.representative_id '
             'ORDER BY C.representative_id,C.member_accession')
    print('Dumping cluster memberships', flush=True)
    rows = duplicates = 0
    previous = None
    with gzip.open(paths['cluster_members.tsv.gz'], 'wt', encoding='utf-8', newline='') as out:
        for rid, member, rep in db.execute(query):
            if not member or not rep or any(c in member + rep for c in '\t\r\n'):
                raise ValueError('Invalid cluster accession')
            key = (rid, member)
            if key == previous:
                duplicates += 1
                continue
            out.write(member + '\t' + rep + '\n')
            previous = key
            rows += 1
    db.close()
    after = metadata.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError('Cluster metadata changed during dump')
    print(json.dumps({'stage': 'cluster_dump_complete', 'member_pairs': rows,
                      'duplicate_taxonomy_rows': duplicates}), flush=True)
    cluster_metadata = json.loads(subprocess.check_output(
        [a.blastdbcmd, '-db', a.clustered_nr_db, '-dbtype', 'prot', '-metadata'], text=True))
    cluster_identity = {k: cluster_metadata.get(k) for k in ('number-of-sequences', 'number-of-letters', 'last-updated', 'files')}
    print(json.dumps({'stage': 'clustered_nr_snapshot', 'metadata': cluster_identity}), flush=True)
    cluster_process = subprocess.Popen([a.blastdbcmd, '-db', a.clustered_nr_db, '-dbtype', 'prot',
                                        '-entry', 'all', '-outfmt', '%o\t%a'], stdout=subprocess.PIPE)
    cluster_records = 0
    last_oid = None
    try:
        with gzip.open(paths['clustered_nr_representatives.tsv.gz'], 'wt', encoding='utf-8', newline='') as out:
            for line in cluster_process.stdout:
                fields = line.decode('utf-8').rstrip('\n').split('\t')
                if len(fields) != 2 or not fields[0].isdecimal() or not fields[1]:
                    raise ValueError('Invalid ClusteredNR representative row')
                if fields[0] != last_oid:
                    out.write(fields[1] + '\n')
                    last_oid = fields[0]
                    cluster_records += 1
        if cluster_process.wait():
            raise RuntimeError('ClusteredNR blastdbcmd failed')
    finally:
        if cluster_process.poll() is None:
            cluster_process.terminate()
            cluster_process.wait()
    if cluster_records != cluster_identity['number-of-sequences']:
        raise ValueError('ClusteredNR representative count does not match metadata')
    print(json.dumps({'stage': 'clustered_nr_dump_complete', 'representatives': cluster_records}), flush=True)
    nr_metadata = json.loads(subprocess.check_output(
        [a.blastdbcmd, '-db', a.nr_db, '-dbtype', 'prot', '-metadata'], text=True))
    nr_identity = {k: nr_metadata.get(k) for k in ('number-of-sequences', 'number-of-letters', 'last-updated', 'files')}
    print(json.dumps({'stage': 'nr_snapshot', 'metadata': nr_identity}), flush=True)
    print('Dumping all NR defline accessions', flush=True)
    process = subprocess.Popen([a.blastdbcmd, '-db', a.nr_db, '-dbtype', 'prot',
                                '-entry', 'all', '-outfmt', '%o\t%a'], stdout=subprocess.PIPE)
    count = 0
    try:
        with gzip.open(paths['nr_accessions.tsv.gz'], 'wb') as out:
            for line in process.stdout:
                if line.count(b'\t') != 1 or not line.endswith(b'\n'):
                    raise ValueError('Invalid NR defline row')
                out.write(line)
                count += 1
        if process.wait():
            raise RuntimeError('blastdbcmd failed')
    finally:
        if process.poll() is None:
            process.terminate()
            process.wait()
    print(json.dumps({'stage': 'nr_dump_complete', 'nr_defline_rows': count}), flush=True)

    def sort_input(source, target):
        cmd = ['sort', '-T', str(tmp), '-S', a.sort_memory, '--parallel', str(a.sort_threads), '-u', '-o', str(target)]
        proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, env=env)
        try:
            for data in source:
                proc.stdin.write(data.encode('utf-8'))
            proc.stdin.close()
            if proc.wait():
                raise RuntimeError('sort failed')
        finally:
            if proc.poll() is None:
                proc.terminate()
                proc.wait()

    def first_sort_rows():
        with gzip.open(paths['cluster_members.tsv.gz'], 'rt', encoding='utf-8') as inp:
            for line in inp:
                member, rep = line.rstrip('\n').split('\t')
                yield member + '\tC\t' + rep + '\n'
        with gzip.open(paths['nr_accessions.tsv.gz'], 'rt', encoding='utf-8') as inp:
            for line in inp:
                oid, accession = line.rstrip('\n').split('\t')
                if not oid.isdecimal() or not accession:
                    raise ValueError('Invalid NR accession or OID')
                # BLAST %a renders these legacy PRF accessions with a database
                # prefix, whereas the ClusteredNR metadata stores the bare ID.
                key = accession[5:] if accession.startswith('prf||') else accession
                yield key + '\tN\t' + oid.zfill(20) + '\t' + accession + '\n'

    print('Sorting source dumps by accession', flush=True)
    sort_input(first_sort_rows(), paths['accession_sort.txt'])
    accession_groups = unmatched_members = 0

    def record_sort_rows():
        nonlocal accession_groups, unmatched_members
        with paths['accession_sort.txt'].open(encoding='utf-8') as inp:
            for _, group in itertools.groupby(inp, key=lambda line: line.split('\t', 1)[0]):
                accession_groups += 1
                reps, nr = set(), []
                for line in group:
                    part = line.rstrip('\n').split('\t')
                    if part[1] == 'C' and len(part) == 3:
                        reps.add(part[2])
                    elif part[1] == 'N' and len(part) == 4:
                        nr.append((part[2], part[3]))
                    else:
                        raise ValueError('Invalid accession sort row')
                if not nr:
                    unmatched_members += len(reps)
                for oid, accession in nr:
                    yield oid + '\tA\t' + accession + '\n'
                    for rep in reps:
                        yield oid + '\tR\t' + rep + '\n'

    print('Joining accessions and sorting NR records', flush=True)
    sort_input(record_sort_rows(), paths['record_sort.txt'])
    nr_records = matched_records = unmatched_records = matched_pairs = unmatched_accessions = 0
    print('Writing representative-to-NR-accession table', flush=True)
    with paths['record_sort.txt'].open(encoding='utf-8') as inp, gzip.open(paths['partial'], 'wt', encoding='utf-8', newline='') as out:
        out.write('representative_accession\tmember_accession\n')
        for _, group in itertools.groupby(inp, key=lambda line: line.split('\t', 1)[0]):
            nr_records += 1
            accessions, reps = [], []
            for line in group:
                _, typ, value = line.rstrip('\n').split('\t')
                if typ == 'A': accessions.append(value)
                elif typ == 'R': reps.append(value)
                else: raise ValueError('Invalid NR record sort row')
            if not accessions:
                raise ValueError('NR record without accession')
            if reps:
                matched_records += 1
                for rep in reps:
                    for accession in accessions:
                        out.write(rep + '\t' + accession + '\n')
                        matched_pairs += 1
            else:
                unmatched_records += 1
                unmatched_accessions += len(accessions)
    if nr_records != nr_identity['number-of-sequences']:
        raise ValueError('NR record count does not match database metadata')
    final_metadata = json.loads(subprocess.check_output(
        [a.blastdbcmd, '-db', a.nr_db, '-dbtype', 'prot', '-metadata'], text=True))
    if {k: final_metadata.get(k) for k in nr_identity} != nr_identity:
        raise RuntimeError('NR database metadata changed during export')
    final_cluster_metadata = json.loads(subprocess.check_output(
        [a.blastdbcmd, '-db', a.clustered_nr_db, '-dbtype', 'prot', '-metadata'], text=True))
    if {k: final_cluster_metadata.get(k) for k in cluster_identity} != cluster_identity:
        raise RuntimeError('ClusteredNR database metadata changed during export')
    if (before.st_size, before.st_mtime_ns) != (metadata.stat().st_size, metadata.stat().st_mtime_ns):
        raise RuntimeError('Cluster metadata changed during export')
    os.replace(paths['partial'], output)
    print(json.dumps({'stage': 'complete', 'nr_records': nr_records, 'matched_nr_records': matched_records,
                      'unmatched_nr_records': unmatched_records, 'unmatched_nr_accessions': unmatched_accessions,
                      'cluster_member_pairs_without_nr_accession': unmatched_members,
                      'output_pairs': matched_pairs, 'output': str(output),
                      'elapsed_seconds': round(time.monotonic()-started, 1)}), flush=True)


if __name__ == '__main__':
    main()
