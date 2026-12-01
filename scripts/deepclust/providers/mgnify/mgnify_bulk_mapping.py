#!/usr/bin/env python3
"""Resume a release metadata download, then index requested MGYP occurrences.

Use the DeepClust isolated environment (PyArrow required for the mapping stage).
Download ranges are checksummed, fsynced and journalled before being reusable.
No nucleotide download is attempted until the metadata file is complete.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting, configuration_arguments
import argparse
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import sqlite3
import subprocess
import threading
import time

import requests

from scripts.deepclust.common.nucleotide_common import now, write_json


DEFAULT_URL = (source_setting(__file__, 'DEFAULT_URL'))
RELEASE = source_setting(__file__, 'RELEASE')
COLUMNS = ['occurrence_id', 'protein_id', 'study_accession', 'assembly_accession',
           'contig_id', 'contig_name', 'contig_length', 'start_position',
           'end_position', 'strand', 'pipeline_version', 'gene_caller_id']


def progress(root, **values):
    result = dict(updated=now(), **values)
    write_json(root / 'bulk_status.json', result)
    print(json.dumps(result), flush=True)


def probe(url):
    with requests.get(url, headers={'Range': 'bytes=0-0', 'Accept-Encoding': 'identity'},
                      timeout=(15, 90), stream=True) as response:
        response.raise_for_status()
        match = re.fullmatch(r'bytes 0-0/(\d+)', response.headers.get('Content-Range', ''))
        if response.status_code != 206 or not match:
            raise ValueError('Server did not honor the probe byte range')
        return dict(url=url, bytes=int(match[1]), etag=response.headers.get('ETag'),
                    last_modified=response.headers.get('Last-Modified'))


def worker_limit(root, default):
    """Allow concurrency changes without abandoning any in-flight ranges."""
    control = root/'metadata_transfer_control.json'
    if not control.exists():
        return default
    value = json.loads(control.read_text()).get('workers')
    if isinstance(value, bool) or not isinstance(value, int) or not 1 <= value <= 32:
        raise ValueError('metadata_transfer_control.json workers must be an integer from 1 to 32')
    return value


def download(root, url, workers=4, chunk_bytes=256 * 2**20):
    source = probe(url)
    target = root / ('mgy_proteins_metadata.' + RELEASE + '.parquet')
    partial = Path(str(target) + '.partial')
    manifest = root / 'metadata_download.sqlite'
    db = sqlite3.connect(manifest)
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('CREATE TABLE IF NOT EXISTS settings(key TEXT PRIMARY KEY,value TEXT)')
    db.execute('CREATE TABLE IF NOT EXISTS chunks(start INTEGER PRIMARY KEY,bytes INTEGER,sha256 TEXT)')
    identity = dict(source=source, chunk_bytes=chunk_bytes)
    old = db.execute("SELECT value FROM settings WHERE key='identity'").fetchone()
    if old and json.loads(old[0]) != identity:
        db.close()
        raise ValueError('Source identity or chunk size changed; refusing to mix download versions')
    if not old:
        if target.exists() or partial.exists():
            raise ValueError('Unjournalled metadata file exists; inspect it before adopting')
        db.execute("INSERT INTO settings VALUES ('identity',?)", (json.dumps(identity),))
        db.commit()
    if target.exists():
        if target.stat().st_size != source['bytes']:
            raise ValueError('Completed metadata file size changed')
        if not db.execute("SELECT 1 FROM settings WHERE key='complete'").fetchone():
            raise ValueError('Completed metadata file lacks its receipt')
        db.close()
        return target
    completed = dict(db.execute('SELECT start,bytes FROM chunks'))
    if completed and (not partial.exists() or partial.stat().st_size != source['bytes']):
        raise ValueError('Journalled download file is missing or truncated')
    fd = os.open(partial, os.O_CREAT | os.O_RDWR, 0o664)
    os.ftruncate(fd, source['bytes'])
    stat = os.fstat(fd)
    inode = json.dumps([stat.st_dev, stat.st_ino])
    prior_inode = db.execute("SELECT value FROM settings WHERE key='inode'").fetchone()
    if completed and prior_inode and prior_inode[0] != inode:
        raise ValueError('Partial download inode changed')
    db.execute("INSERT OR REPLACE INTO settings VALUES ('inode',?)", (inode,))
    db.commit()
    live = {}
    live_lock = threading.Lock()
    stop = threading.Event()

    def fetch(start):
        end = min(start + chunk_bytes, source['bytes']) - 1
        position = start
        digest = hashlib.sha256()
        for attempt in range(5):
            if stop.is_set():
                raise RuntimeError('Download stopped after another range failed')
            headers = {'Range': f'bytes={position}-{end}', 'Accept-Encoding': 'identity'}
            validator = source['etag'] or source['last_modified']
            if validator:
                headers['If-Range'] = validator
            try:
                with requests.get(url, headers=headers, timeout=(15, 90), stream=True) as response:
                    response.raise_for_status()
                    expected = f'bytes {position}-{end}/{source["bytes"]}'
                    if response.status_code != 206 or response.headers.get('Content-Range') != expected:
                        raise ValueError('Range or source version mismatch: ' + str(response.headers.get('Content-Range')))
                    if source['etag'] and response.headers.get('ETag') != source['etag']:
                        raise ValueError('Source ETag changed')
                    if source['last_modified'] and response.headers.get('Last-Modified') != source['last_modified']:
                        raise ValueError('Source Last-Modified changed')
                    for block in response.iter_content(2**20):
                        if stop.is_set():
                            raise RuntimeError('Download stopped')
                        if position + len(block) > end + 1:
                            raise ValueError('Range response exceeded requested bytes')
                        view = memoryview(block)
                        written = 0
                        while written < len(view):
                            count = os.pwrite(fd, view[written:], position + written)
                            if count <= 0:
                                raise OSError('Short pwrite')
                            written += count
                        digest.update(block)
                        position += len(block)
                        with live_lock:
                            live[start] = position - start
                if position != end + 1:
                    raise requests.ConnectionError('Short range response')
                os.fsync(fd)
                return start, end + 1 - start, digest.hexdigest()
            except requests.RequestException:
                if attempt == 4:
                    raise
                time.sleep(min(2 ** attempt, 16))
        raise RuntimeError('Range retry limit')

    started = time.monotonic()
    initial_bytes = sum(completed.values())
    ranges = iter(start for start in range(0, source['bytes'], chunk_bytes) if start not in completed)
    last_report = 0
    sampled_at, sampled_bytes = started, initial_bytes
    try:
        # Threads start lazily. The control file limits actual submitted work.
        with ThreadPoolExecutor(max_workers=max(32,workers)) as pool:
            pending = {}
            def refill():
                desired = worker_limit(root,workers)
                while len(pending) < desired:
                    start = next(ranges, None)
                    if start is None:
                        break
                    pending[pool.submit(fetch, start)] = start
            refill()
            try:
                while pending:
                    done, _ = wait(pending, timeout=5, return_when=FIRST_COMPLETED)
                    for future in done:
                        start, size, digest = future.result()
                        db.execute('INSERT OR REPLACE INTO chunks VALUES (?,?,?)', (start, size, digest))
                        db.commit()
                        completed[start] = size
                        with live_lock:
                            live.pop(start, None)
                        del pending[future]
                    refill()
                    if time.monotonic() - last_report >= 60:
                        with live_lock:
                            current = sum(completed.values()) + sum(live.values())
                        elapsed = max(time.monotonic() - started, .001)
                        rate = (current - initial_bytes) / elapsed
                        sample_time = time.monotonic()
                        recent_rate = (current-sampled_bytes)/max(sample_time-sampled_at,.001)
                        progress(root, stage='downloading', source=source, bytes_received=current,
                                 bytes_committed=sum(completed.values()), percent=100 * current / source['bytes'],
                                 bytes_per_second=rate, recent_bytes_per_second=recent_rate,
                                 workers_configured=worker_limit(root,workers),active_ranges=len(pending),
                                 eta_seconds=(source['bytes'] - current) / rate if rate else None)
                        sampled_at,sampled_bytes = sample_time,current
                        last_report = time.monotonic()
            except BaseException:
                stop.set()
                raise
        if sum(completed.values()) != source['bytes']:
            raise ValueError('Incomplete range coverage')
        os.fsync(fd)
        # Validate the full Parquet footer and required mapping schema before publication.
        import pyarrow.parquet as pq
        parquet = pq.ParquetFile(partial)
        if not set(COLUMNS).issubset(parquet.schema_arrow.names):
            raise ValueError('Metadata schema lacks required mapping columns')
        receipt = dict(source=source, rows=parquet.metadata.num_rows,
                       row_groups=parquet.metadata.num_row_groups, chunks=len(completed), completed=now())
        db.execute("INSERT OR REPLACE INTO settings VALUES ('complete',?)", (json.dumps(receipt),))
        db.commit()
        partial.replace(target)
        write_json(root / 'metadata_download.complete.json', receipt)
        progress(root, stage='metadata_download_complete', **receipt)
        return target
    finally:
        os.close(fd)
        db.close()


def build_mapping(root, parquet_path, proteins_path, release=None):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    release = RELEASE if release is None else release
    requested = {}
    with proteins_path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            match = re.fullmatch(r'(?:Mgnify_)?MGYP(\d+)', row['protein_id'])
            if not match:
                raise ValueError('Invalid MGYP identifier: ' + row['protein_id'])
            requested[int(match[1])] = row['protein_id']
    request_hash = hashlib.sha256(json.dumps(sorted(requested)).encode()).hexdigest()
    source_stat = parquet_path.stat()
    key = hashlib.sha256(json.dumps([request_hash, str(parquet_path.resolve()),
                                   source_stat.st_size, source_stat.st_mtime_ns]).encode()).hexdigest()
    db = sqlite3.connect(root / ('occurrences.' + release + '.sqlite'))
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('CREATE TABLE IF NOT EXISTS occurrences(occurrence_id INTEGER PRIMARY KEY,protein_id INTEGER,payload TEXT)')
    db.execute('CREATE INDEX IF NOT EXISTS occurrence_protein ON occurrences(protein_id)')
    db.execute('CREATE TABLE IF NOT EXISTS searched(protein_id INTEGER PRIMARY KEY,build_key TEXT,occurrences INTEGER)')
    db.execute('CREATE TABLE IF NOT EXISTS builds(key TEXT PRIMARY KEY,next_group INTEGER,status TEXT,receipt TEXT)')
    db.execute('CREATE TABLE IF NOT EXISTS metadata_source(identity TEXT)')
    source_identity = json.dumps([str(parquet_path.resolve()), source_stat.st_size, source_stat.st_mtime_ns])
    prior_source = db.execute('SELECT identity FROM metadata_source').fetchone()
    if prior_source and prior_source[0] != source_identity:
        raise ValueError('Occurrence index belongs to a different metadata file')
    if not prior_source:
        db.execute('INSERT INTO metadata_source VALUES (?)', (source_identity,))
    db.commit()
    parquet = pq.ParquetFile(parquet_path)
    if not set(COLUMNS).issubset(parquet.schema_arrow.names):
        raise ValueError('Metadata schema lacks required columns')
    previous = db.execute('SELECT next_group,status FROM builds WHERE key=?', (key,)).fetchone()
    next_group = previous[0] if previous else 0
    values = pa.array(sorted(requested), type=pa.int64())
    last_report = 0
    for group in range(next_group, parquet.metadata.num_row_groups):
        ids = parquet.read_row_group(group, columns=['protein_id'], use_threads=False)['protein_id']
        selected = pc.indices_nonzero(pc.is_in(ids, value_set=values))
        if len(selected):
            rows = parquet.read_row_group(group, columns=COLUMNS).take(selected).to_pylist()
            db.executemany('INSERT OR IGNORE INTO occurrences VALUES (?,?,?)',
                           [(row['occurrence_id'], row['protein_id'], json.dumps(row)) for row in rows])
        if group % 64 == 63 or group + 1 == parquet.metadata.num_row_groups:
            db.execute('INSERT OR REPLACE INTO builds VALUES (?,?,?,?)', (key, group + 1, 'running', '{}'))
            db.commit()
        if time.monotonic() - last_report >= 60:
            progress(root, stage='mapping', requested_proteins=len(requested), row_groups_done=group + 1,
                     row_groups_total=parquet.metadata.num_row_groups)
            last_report = time.monotonic()
    found = 0
    for protein in requested:
        count = db.execute('SELECT COUNT(*) FROM occurrences WHERE protein_id=?', (protein,)).fetchone()[0]
        found += bool(count)
        db.execute('INSERT OR REPLACE INTO searched VALUES (?,?,?)', (protein, key, count))
    receipt = dict(release=release, requested=len(requested), found=found, not_found=len(requested)-found,
                   parquet=str(parquet_path), request_sha256=request_hash, completed=now())
    db.execute('INSERT OR REPLACE INTO builds VALUES (?,?,?,?)',
               (key, parquet.metadata.num_row_groups, 'complete', json.dumps(receipt)))
    db.commit()
    destination = proteins_path.parent / 'bulk_occurrences.tsv'
    with Path(str(destination) + '.partial').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['deepclust_protein_id'] + COLUMNS)
        for protein, native in requested.items():
            for (payload,) in db.execute('SELECT payload FROM occurrences WHERE protein_id=? ORDER BY occurrence_id', (protein,)):
                row = json.loads(payload)
                writer.writerow([native] + [row[column] for column in COLUMNS])
    Path(str(destination) + '.partial').replace(destination)
    hits = proteins_path.parent / 'hits.tsv'
    if hits.exists():
        destination = proteins_path.parent / 'hits_with_bulk_occurrences.tsv'
        extra = ['mgnify_mapping_status'] + ['mgnify_' + column for column in COLUMNS]
        with hits.open() as inp, Path(str(destination) + '.partial').open('w') as out:
            reader = csv.DictReader(inp, delimiter='\t')
            writer = csv.writer(out, delimiter='\t', lineterminator='\n')
            writer.writerow(reader.fieldnames + extra)
            for hit in reader:
                match = re.fullmatch(r'(?:Mgnify_)?MGYP(\d+)', hit['member_id'])
                if not match:
                    raise ValueError('Non-MGnify member in MGnify hits file')
                rows = db.execute('SELECT payload FROM occurrences WHERE protein_id=? ORDER BY occurrence_id',
                                  (int(match[1]),)).fetchall()
                original = [hit[field] for field in reader.fieldnames]
                if not rows:
                    writer.writerow(original + ['not_found_in_release'] + [''] * len(COLUMNS))
                for (payload,) in rows:
                    row = json.loads(payload)
                    writer.writerow(original + ['mapped'] + [row[column] for column in COLUMNS])
        Path(str(destination) + '.partial').replace(destination)
    db.close()
    write_json(proteins_path.parent / 'bulk_mapping.complete.json', receipt)
    progress(root, stage='mapping_complete', **receipt)
    print('MGnify proteins found in release metadata: %d / %d' % (found, len(requested)), flush=True)
    return receipt


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--url', default=default_value(__file__, 'url'))
    parser.add_argument('--workers', type=int, default=default_value(__file__, 'workers'))
    parser.add_argument('--chunk-mib', type=int, default=default_value(__file__, 'chunk_mib'))
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--local-metadata', type=Path, help='Skip download; map this complete local Parquet')
    parser.add_argument('--download-only', action='store_true')
    parser.add_argument('--retrieve', action='store_true', help='After mapping, run the contig worker with bulk occurrences')
    parser.add_argument('--handoff-pid', type=int, help='Replace this verified existing contig worker after mapping completes')
    parser.add_argument('--watch-network-errors', action='store_true',
                        help='Retry transient download connection/server failures every 60 seconds')
    args = parser.parse_args()
    if args.workers < 1 or args.chunk_mib < 1:
        parser.error('workers and chunk-mib must be positive')
    args.cache.mkdir(parents=True, exist_ok=True)
    previous_process = None
    if args.handoff_pid:
        proc = Path('/proc') / str(args.handoff_pid)
        if proc.exists():
            command = (proc / 'cmdline').read_bytes().split(b'\0')
            expected_worker = str(Path(__file__).with_name('retrieve_mgnify_contigs.py')).encode()
            if expected_worker not in command or b'--root' not in command or str(args.root).encode() not in command:
                raise ValueError('Handoff PID is not the expected MGnify worker for this run')
            previous_process = (proc / 'stat').read_text().rsplit(')', 1)[1].split()[19]
    with (args.cache / 'bulk.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            while True:
                try:
                    metadata = args.local_metadata or download(args.cache, args.url, args.workers, args.chunk_mib * 2**20)
                    break
                except requests.RequestException as error:
                    code = error.response.status_code if error.response is not None else None
                    transient = isinstance(error, (requests.ConnectionError, requests.Timeout)) or code in (408,429,500,502,503,504)
                    if not args.watch_network_errors or not transient:
                        raise
                    progress(args.cache, stage='waiting_for_network', error=repr(error), retry_seconds=60)
                    time.sleep(60)
            if args.download_only:
                return
            build_mapping(args.cache, metadata, args.root / 'mgnify/proteins.tsv')
            if args.retrieve:
                if previous_process:
                    proc = Path('/proc') / str(args.handoff_pid)
                    if proc.exists():
                        current = (proc / 'stat').read_text().rsplit(')', 1)[1].split()[19]
                        if current != previous_process:
                            raise RuntimeError('Handoff PID was reused; refusing to signal it')
                        os.kill(args.handoff_pid, signal.SIGTERM)
                # Existing workers see the published occurrence cache on each protein.
                # Wait for their process lock; then retry their unresolved proteins.
                worker_lock = args.root / 'mgnify/worker.lock'
                progress(args.cache, stage='waiting_for_existing_contig_worker')
                with worker_lock.open('a') as worker:
                    fcntl.flock(worker, fcntl.LOCK_EX)
                command = [os.sys.executable, '-u', str(Path(__file__).with_name('retrieve_mgnify_contigs.py')),
                           '--root', str(args.root), '--mgnify-cache', str(args.cache),
                           '--http-cache', str(args.cache), '--retry-unresolved']
                command.extend(configuration_arguments(args))
                progress(args.cache, stage='retrieving_contigs', command=command)
                log = (args.root / 'mgnify/worker.log').open('a')
                process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT)
                write_json(args.root / 'mgnify/worker.launch.json', dict(pid=process.pid, command=command))
                result = process.wait()
                log.close()
                if result:
                    raise subprocess.CalledProcessError(result, command)
                progress(args.cache, stage='finished_contig_pass')
        except Exception as error:
            progress(args.cache, stage='error', error=repr(error))
            raise


if __name__ == '__main__':
    main()
