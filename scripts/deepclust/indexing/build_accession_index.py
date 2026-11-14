#!/usr/bin/env python3
"""Persistent exact accession lookup: streamed partitioning, sorted buckets, receipts.

MD5 is only a routing function. Exact strings are retained and compared; it is
not a protein hash and collisions cannot merge accessions. No sequences read.
"""

import argparse
import hashlib
import json
import os
import re
from pathlib import Path
import shutil
import shlex
import socket
import subprocess
import time

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq


def save(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2) + '\n')
    tmp.replace(path)


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def fingerprint(path):
    st = Path(path).stat()
    # Footer fingerprints schema and all Parquet row-group/column metadata.
    with open(path, 'rb') as f:
        f.seek(-8, 2)
        tail = f.read(8)
        size = int.from_bytes(tail[:4], 'little')
        f.seek(-(size + 8), 2)
        footer = f.read(size + 8)
    p = pq.ParquetFile(path)
    return dict(path=str(Path(path).resolve()), size=st.st_size,
                mtime_ns=st.st_mtime_ns, footer_sha256=hashlib.sha256(footer).hexdigest(),
                rows=p.metadata.num_rows, row_groups=p.num_row_groups)


def quote(value):
    return "'" + str(value).replace("'", "''") + "'"


def memory_bytes(value):
    match = re.fullmatch(r'\s*([0-9]+(?:\.[0-9]+)?)\s*(B|KB|MB|GB|TB|KiB|MiB|GiB|TiB)\s*', value)
    if not match:
        raise ValueError('Memory must be an explicit byte quantity: ' + str(value))
    unit = match[2]
    power = {'B': 0, 'K': 1, 'M': 2, 'G': 3, 'T': 4}[unit[0]]
    return int(float(match[1]) * (1024 if 'i' in unit else 1000) ** power)


def cgroup_memory_limits(membership=Path('/proc/self/cgroup'), mount=Path('/sys/fs/cgroup')):
    """Read finite v1/v2 memory ceilings, including tighter ancestor limits."""
    limits = {}
    if not membership.exists():
        return limits
    for line in membership.read_text().splitlines():
        _, controllers, relative = line.split(':', 2)
        if controllers == '':
            base, filename = mount, 'memory.max'
        elif 'memory' in controllers.split(','):
            base, filename = mount / 'memory', 'memory.limit_in_bytes'
        else:
            continue
        current = base / relative.lstrip('/')
        if '..' in Path(relative).parts:
            continue
        while True:
            path = current / filename
            if path.exists():
                raw = path.read_text().strip()
                if raw.isdigit() and 0 < int(raw) < (1 << 60):
                    limits[str(path)] = int(raw)
            if current == base:
                break
            current = current.parent
    return limits


def memory_preflight(c, limits=None):
    fraction = float(c['max_memory_fraction'])
    if not 0 < fraction < 1:
        raise ValueError('max_memory_fraction must be strictly between zero and one')
    limits = cgroup_memory_limits() if limits is None else limits
    requested = memory_bytes(c['memory_limit'])
    ceiling = min(limits.values()) if limits else None
    result = dict(duckdb_memory_bytes=requested, cgroup_limit_bytes=ceiling,
                  max_memory_fraction=fraction, cgroup_limits=limits)
    if ceiling is not None and requested > ceiling * fraction:
        raise RuntimeError(f'Insufficient process memory headroom: DuckDB requests {requested} bytes '
                           f'under a {ceiling}-byte cgroup ceiling; maximum fraction is {fraction}. '
                           'Increase the scheduler memory limit or lower DuckDB memory_limit.')
    return result


def connect(c, scratch):
    memory_preflight(c)
    scratch.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.execute('SET threads = ' + str(int(c['threads'])))
    con.execute('SET memory_limit = ' + quote(c['memory_limit']))
    con.execute('SET temp_directory = ' + quote(scratch))
    con.execute('SET max_temp_directory_size = ' + quote(c['max_temp_directory_size']))
    con.execute('SET preserve_insertion_order = false')
    con.execute('SET partitioned_write_max_open_files = ' + str(c['max_open_files']))
    con.execute('SET partitioned_write_flush_threshold = ' + str(c['partition_flush_rows']))
    return con


def checked(c):
    root = Path(c['output'])
    m = json.loads((root / 'manifest.json').read_text())
    st = Path(c['source']).stat()
    if (st.st_size, st.st_mtime_ns) != (m['source']['size'], m['source']['mtime_ns']):
        raise RuntimeError('Source changed since preparation')
    if sha(root / 'config.json') != m['config_sha256']:
        raise RuntimeError('Configuration changed since preparation')
    if sha(__file__) != m['worker_sha256']:
        raise RuntimeError('Worker changed since preparation')
    if shutil.disk_usage(root).free < c['minimum_free_bytes']:
        raise RuntimeError('Free-space reserve reached')
    return root, m


def prepare(c, config_path):
    root = Path(c['output'])
    root.mkdir(parents=True, exist_ok=False)
    for name in ['parts', 'buckets', 'receipts', 'logs', 'scratch']:
        (root / name).mkdir()
    shutil.copyfile(__file__, root / 'worker.py')
    shutil.copyfile(config_path, root / 'config.json')
    save(root / 'manifest.json', dict(status='prepared', source=fingerprint(c['source']),
         config_sha256=sha(root / 'config.json'), worker_sha256=sha(root / 'worker.py'),
         routing='UTF-8 accession MD5 hexadecimal first two characters',
         bucket_count=256, partition_tasks=c['partition_tasks'],
         columns=['accession', 'cluster', 'source_row_group'],
         duckdb=duckdb.__version__, pyarrow=pa.__version__, created=time.time()))


def partition(c, task):
    root, m = checked(c)
    if not 1 <= task <= c['partition_tasks']:
        raise ValueError('Invalid task')
    path = root / 'parts' / f'{task:04d}'
    path.mkdir(exist_ok=False)
    p = pq.ParquetFile(c['source'])
    start = p.num_row_groups * (task - 1) // c['partition_tasks']
    end = p.num_row_groups * task // c['partition_tasks']
    schema = pa.schema([('accession', pa.string()), ('cluster', pa.string()),
                        ('source_row_group', pa.int32())])
    progress = dict(status='running', task=task, host=socket.gethostname(),
                    start_rg=start, end_rg=end, rows=0, started=time.time())
    status = root / 'receipts' / f'partition_{task:04d}.status.json'
    save(status, progress)

    def batches():
        for rg in range(start, end):
            if shutil.disk_usage(root).free < c['minimum_free_bytes']:
                raise RuntimeError('Free-space reserve reached')
            for b in p.iter_batches(row_groups=[rg], columns=['f0', 'f2'],
                                    batch_size=c['batch_rows'], use_threads=False):
                if b.column(0).null_count or b.column(1).null_count:
                    raise RuntimeError(f'Null accession/cluster in row group {rg}')
                progress['rows'] += b.num_rows
                yield pa.RecordBatch.from_arrays([b.column(0).cast(pa.string()),
                     b.column(1).cast(pa.string()), pa.array([rg] * b.num_rows, type=pa.int32())], schema=schema)
            progress.update(last_completed_rg=rg, updated=time.time())
            save(status, progress)

    con = connect(c, root / 'scratch' / f'partition_{task:04d}')
    con.register('input_rows', pa.RecordBatchReader.from_batches(schema, batches()))
    con.execute(f"COPY (SELECT *, substr(md5(accession),1,2) AS bucket FROM input_rows) TO {quote(path)} "
                f"(FORMAT PARQUET, PARTITION_BY(bucket), COMPRESSION ZSTD, ROW_GROUP_SIZE {c['row_group_rows']})")
    con.close()
    expected = sum(p.metadata.row_group(rg).num_rows for rg in range(start, end))
    files = []
    for f in sorted(path.glob('bucket=*/*.parquet')):
        files.append(dict(path=str(f.relative_to(root)), rows=pq.ParquetFile(f).metadata.num_rows,
                          bytes=f.stat().st_size, sha256=sha(f)))
    if progress['rows'] != expected or sum(f['rows'] for f in files) != expected:
        raise RuntimeError('Partition row conservation failed')
    progress.update(status='complete', finished=time.time(), files=files)
    save(root / 'receipts' / f'partition_{task:04d}.json', progress)
    save(status, {k: v for k, v in progress.items() if k != 'files'})


def sort_bucket(c, task):
    root, m = checked(c)
    if not 1 <= task <= 256:
        raise ValueError('Invalid bucket task')
    bucket = f'{task-1:02x}'
    files = []
    for i in range(1, c['partition_tasks'] + 1):
        receipt = json.loads((root / 'receipts' / f'partition_{i:04d}.json').read_text())
        if receipt['status'] != 'complete':
            raise RuntimeError('Partition incomplete')
        files.extend(f for f in receipt['files'] if '/bucket=' + bucket + '/' in f['path'])
    for f in files:
        if sha(root / f['path']) != f['sha256']:
            raise RuntimeError('Partition checksum mismatch')
    out = root / 'buckets' / f'{bucket}.parquet'
    if out.exists():
        raise RuntimeError('Refusing to overwrite sorted bucket')
    tmp = out.with_suffix('.partial.parquet')
    con = connect(c, root / 'scratch' / f'bucket_{bucket}')
    if files:
        con.read_parquet([str(root / f['path']) for f in files], hive_partitioning=False).create_view('bucket_rows')
    else:
        con.execute('CREATE VIEW bucket_rows AS SELECT NULL::VARCHAR accession, NULL::VARCHAR "cluster", NULL::INTEGER source_row_group WHERE false')
    con.execute(f'COPY (SELECT * FROM bucket_rows ORDER BY accession, "cluster", source_row_group) TO {quote(tmp)} '
                f'(FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE {c["row_group_rows"]})')
    con.close()
    p = pq.ParquetFile(tmp)
    if p.metadata.num_rows != sum(f['rows'] for f in files):
        raise RuntimeError('Sorted bucket row conservation failed')
    previous = None
    for rg in range(p.num_row_groups):
        stats = p.metadata.row_group(rg).column(0).statistics
        if not stats or not stats.has_min_max or (previous is not None and stats.min < previous):
            raise RuntimeError('Missing or unsorted accession statistics')
        previous = stats.max
    tmp.replace(out)
    save(root / 'receipts' / f'bucket_{bucket}.json', dict(status='complete', bucket=bucket,
         rows=p.metadata.num_rows, bytes=out.stat().st_size, mtime_ns=out.stat().st_mtime_ns,
         sha256=sha(out), finished=time.time()))


def finalize(c):
    root, m = checked(c)
    if fingerprint(c['source']) != m['source']:
        raise RuntimeError('Source fingerprint changed')
    total = 0
    previous = 0
    for i in range(1, c['partition_tasks'] + 1):
        r = json.loads((root / 'receipts' / f'partition_{i:04d}.json').read_text())
        if r['status'] != 'complete' or r['start_rg'] != previous:
            raise RuntimeError('Incomplete row-group coverage')
        previous = r['end_rg']
        total += r['rows']
    if previous != m['source']['row_groups'] or total != m['source']['rows']:
        raise RuntimeError('Source row conservation failed')
    buckets = []
    for i in range(256):
        r = json.loads((root / 'receipts' / f'bucket_{i:02x}.json').read_text())
        if r['status'] != 'complete' or sha(root / 'buckets' / f'{i:02x}.parquet') != r['sha256']:
            raise RuntimeError('Bucket validation failed')
        buckets.append(r)
    if sum(r['rows'] for r in buckets) != total:
        raise RuntimeError('Final row conservation failed')
    save(root / 'complete.json', dict(status='complete', rows=total, buckets=buckets,
         source=m['source'], manifest_sha256=sha(root / 'manifest.json'), finished=time.time()))


def lookup(c, ids, output):
    import bisect
    import csv
    root, m = checked(c)
    complete = json.loads((root / 'complete.json').read_text())
    if complete['manifest_sha256'] != sha(root / 'manifest.json'):
        raise RuntimeError('Index completeness receipt mismatch')
    grouped = {}
    for accession in ids:
        grouped.setdefault(hashlib.md5(accession.encode()).hexdigest()[:2], []).append(accession)
    with open(output, 'x') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['accession', 'cluster', 'source_row_group', 'status'])
        for bucket, accessions in sorted(grouped.items()):
            path = root / 'buckets' / f'{bucket}.parquet'
            receipt = complete['buckets'][int(bucket, 16)]
            st = path.stat()
            if (st.st_size, st.st_mtime_ns) != (receipt['bytes'], receipt['mtime_ns']):
                raise RuntimeError('Lookup bucket changed since full checksum validation')
            p = pq.ParquetFile(path)
            bounds = [p.metadata.row_group(i).column(0).statistics for i in range(p.num_row_groups)]
            maxima = [s.max for s in bounds]
            for accession in accessions:
                found = False
                for rg in range(bisect.bisect_left(maxima, accession), len(bounds)):
                    if bounds[rg].min > accession:
                        break
                    table = p.read_row_group(rg)
                    import pyarrow.compute as pc
                    rows = table.filter(pc.equal(table['accession'], accession)).to_pylist()
                    for row in rows:
                        writer.writerow([accession, row['cluster'], row['source_row_group'], 'found'])
                        found = True
                if not found:
                    writer.writerow([accession, '', '', 'absent_from_complete_index'])


def submit(c):
    root, _ = checked(c)
    s = c['scheduler']
    receipt_path = root / 'submission.json'
    if receipt_path.exists():
        raise RuntimeError('Submission receipt already exists; inspect jobs before resubmitting')
    jobs = {}
    save(receipt_path, jobs)
    for phase, count in [('partition', c['partition_tasks']), ('sort', 256), ('finalize', None)]:
        command = [s['python'], str(root / 'worker.py'), phase, '--config', str(root / 'config.json')]
        script = root / (phase + '.sh')
        script.write_text('#!/bin/bash\nset -euo pipefail\nexec ' + shlex.join(command) + '\n')
        args = [s['qsub'], '-terse', '-N', 'dc_acc_' + phase, '-P', s['project'],
                '-q', s['queue'], '-pe', s['parallel_environment'], str(c['threads']),
                '-l', s['resources'], '-S', '/bin/bash', '-cwd', '-o', str(root / 'logs'),
                '-e', str(root / 'logs')]
        if count:
            args += ['-t', f'1-{count}', '-tc', str(s['max_parallel_jobs'])]
        if jobs:
            args += ['-hold_jid', list(jobs.values())[-1]['job_id']]
        result = subprocess.run(args + [str(script)], check=True, capture_output=True, text=True)
        job = result.stdout.strip().split('.')[0]
        if not job.isdigit():
            raise RuntimeError('Unexpected qsub response: ' + result.stdout)
        jobs[phase] = dict(job_id=job, command=args + [str(script)], submitted=time.time())
        save(receipt_path, jobs)
    print(json.dumps(jobs, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['prepare', 'submit', 'partition', 'sort', 'finalize', 'lookup'])
    parser.add_argument('--config', required=True)
    parser.add_argument('--task', type=int)
    parser.add_argument('--ids')
    parser.add_argument('--output')
    args = parser.parse_args()
    c = json.loads(Path(args.config).read_text())
    if args.command == 'prepare':
        prepare(c, args.config)
    elif args.command == 'submit':
        submit(c)
    elif args.command == 'partition':
        partition(c, args.task or int(os.environ['SGE_TASK_ID']))
    elif args.command == 'sort':
        sort_bucket(c, args.task or int(os.environ['SGE_TASK_ID']))
    elif args.command == 'finalize':
        finalize(c)
    else:
        lookup(c, Path(args.ids).read_text().splitlines(), args.output)


if __name__ == '__main__':
    main()
