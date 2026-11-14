#!/usr/bin/env python3
"""Acquire ranked IMG projects in explicit batches, reusing verified cached source files."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import time
from types import SimpleNamespace

import requests

from scripts.deepclust.providers.imgvr.acquire_imgvr_parent_projects import select_files
from scripts.deepclust.providers.img.img_project_cache import ProjectCache, digest_file
from scripts.deepclust.providers.img.jgi_zip_transport import download_member
from scripts.deepclust.providers.img.manage_img_restoration import authenticate, connection, restore
from scripts.deepclust.common.nucleotide_common import now, write_json
from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting


def main():
    p = ArgumentParser(source_id=__file__, description=__doc__)
    for name in ('cache', 'ranked-projects', 'token-file', 'workdir'):
        p.add_argument('--' + name, type=Path, required=True)
    for name in ('start-rank', 'end-rank', 'batch-size'):
        p.add_argument('--' + name, type=int, required=True)
    for name in ('poll-seconds', 'retry-seconds', 'max-wait-hours'):
        p.add_argument('--' + name, type=float, required=True)
    p.add_argument('--acquisition-mode', required=True, choices=['whole_project'])
    a = p.parse_args()
    if min(a.start_rank, a.batch_size, a.poll_seconds, a.retry_seconds, a.max_wait_hours) <= 0 or a.end_rank < a.start_rank:
        p.error('Invalid rank range or wait settings')
    a.workdir.mkdir(parents=True, exist_ok=True)
    lock = (a.workdir / 'worker.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    try:
        deadline = time.monotonic() + a.max_wait_hours * 3600
        with a.ranked_projects.open() as f:
            selected = [r for r in csv.DictReader(f, delimiter='\t') if a.start_rank <= int(r['rank']) <= a.end_rank]
        if len(selected) != a.end_rank - a.start_rank + 1:
            raise ValueError('Rank range is incomplete')
        progress = dict(started=now(), state='running', projects={})
        def report(state=None):
            if state:
                progress['state'] = state
            progress['updated'] = now()
            write_json(a.workdir / 'status.json', progress)
            print(json.dumps(progress), flush=True)
        def sources_cached(project):
            cache = ProjectCache(a.cache, readonly=True)
            try:
                return cache.cached_source_pair(project) is not None
            finally:
                cache.db.close()
        def wait():
            if time.monotonic() >= deadline:
                raise TimeoutError('Acquisition deadline reached; cached transfers and receipts retained')
            time.sleep(a.retry_seconds)
        def inventory(row, directory):
            project = row['hit_project_label']
            taxa = row['img_taxon_ids'].split(' | ')
            if len(taxa) != 1 or not taxa[0].isdigit():
                raise ValueError('Project lacks one verified taxon: ' + project)
            url = source_setting(__file__, 'inventory_url')
            while True:
                try:
                    response = requests.get(url, params={'img_taxon_oid': taxa[0]}, timeout=tuple(default_value(__file__, "inventory_timeout")))
                    response.raise_for_status()
                    data = response.json()
                    if data.get('next_page'):
                        raise ValueError('Incomplete paginated inventory')
                    write_json(directory / (project + '.inventory.json'), data)
                    return select_files(data, project, taxa[0])
                except requests.RequestException as e:
                    print(now(), 'INVENTORY_RETRY', project, type(e).__name__, flush=True)
                    wait()
        def stage(file, directory):
            target = directory / file['file_id']
            receipt = target.with_suffix('.verified.json')
            if receipt.exists():
                record = json.loads(receipt.read_text())
                path = Path(record['path'])
                if path.exists() and path.stat().st_size == file['bytes'] and digest_file(path, 'md5') == file['md5']:
                    return record
            base = source_setting('retry_img_file.py', 'download_base_url')
            while True:
                try:
                    headers = authenticate(a.token_file)
                    headers['Accept-Encoding'] = 'identity'
                    offset = target.stat().st_size if target.exists() else 0
                    if offset != file['bytes']:
                        if offset:
                            headers['Range'] = 'bytes=%d-' % offset
                        with requests.get(base + file['file_id'] + '/', headers=headers, stream=True, timeout=tuple(default_value(__file__, "download_timeout")), allow_redirects=False) as response:
                            if response.status_code in (404, 500, 502, 503, 504):
                                response.close()
                                archive = download_member(file, target, authenticate(a.token_file))
                            else:
                                response.raise_for_status()
                                if response.status_code not in (200, 206):
                                    raise ValueError('Unexpected download response')
                                append = offset and response.status_code == 206
                                if append and not response.headers.get('Content-Range', '').startswith('bytes %d-' % offset):
                                    raise ValueError('Incorrect resume offset')
                                with target.open('ab' if append else 'wb') as f:
                                    for block in response.iter_content(default_value(__file__, "chunk_bytes")):
                                        if block:
                                            f.write(block)
                                    f.flush()
                                    os.fsync(f.fileno())
                    if target.stat().st_size != file['bytes'] or digest_file(target, 'md5') != file['md5']:
                        raise ValueError('Source file size or MD5 verification failed')
                    sha = digest_file(target)
                    obj = a.cache / 'objects' / sha
                    if obj.exists():
                        if digest_file(obj) != sha:
                            raise ValueError('Immutable object collision')
                        target.unlink()
                    else:
                        target.replace(obj)
                    record = dict(path=str(obj), sha256=sha, bytes=file['bytes'], md5=file['md5'], metadata=file)
                    write_json(receipt, record)
                    archive = Path(str(target) + '.jgi.zip')
                    if archive.exists():
                        archive.unlink()
                    print(now(), 'VERIFIED_OBJECT', file['file_name'], file['bytes'], flush=True)
                    return record
                except requests.RequestException as e:
                    print(now(), 'DOWNLOAD_RETRY', file['file_name'], getattr(getattr(e, 'response', None), 'status_code', None), flush=True)
                    wait()
        def wait_for_writer():
            while True:
                db = sqlite3.connect(a.cache / 'cache.sqlite', timeout=default_value(__file__, 'writer_probe_timeout'))
                try:
                    db.execute('BEGIN IMMEDIATE')
                    db.rollback()
                    return
                except sqlite3.OperationalError as e:
                    if 'locked' not in str(e):
                        raise
                    print(now(), 'WAITING_FOR_EXISTING_CACHE_WRITER', flush=True)
                finally:
                    db.close()
                if time.monotonic() >= deadline:
                    raise TimeoutError('Cache publication deadline reached')
                time.sleep(a.poll_seconds)
        for offset in range(0, len(selected), a.batch_size):
            batch = selected[offset:offset+a.batch_size]
            report('running')
            directory = a.workdir / ('batch_%d_%d' % (int(batch[0]['rank']), int(batch[-1]['rank'])))
            directory.mkdir(exist_ok=True)
            pending = []
            for row in batch:
                project = row['hit_project_label']
                progress['projects'][project] = dict(rank=int(row['rank']), proteins=int(row['protein_count']))
                if sources_cached(project):
                    progress['projects'][project]['state'] = 'already_cached'
                    report()
                    continue
                files = inventory(row, directory)
                progress['projects'][project].update(state='planned', files=files, source_bytes=sum(f['bytes'] for f in files))
                report()
                pending.append((row, files))
            files = [f for _, selected_files in pending for f in selected_files]
            if any(f['file_status'] != 'RESTORED' for f in files):
                write_json(directory / 'download_plan.json', dict(files=files))
                args = SimpleNamespace(root=directory, watch=True, token_file=a.token_file, poll_seconds=a.poll_seconds, max_wait_hours=max(0.01, (deadline-time.monotonic())/3600))
                db = connection(directory)
                session = requests.Session()
                session.headers.update(authenticate(a.token_file))
                restore(args, db, session)
                if db.execute("SELECT count(*) FROM files WHERE state='awaiting_restoration'").fetchone()[0]:
                    raise TimeoutError('Some files remain archived')
                db.close()
            staged = {}
            for row, files in pending:
                project = row['hit_project_label']
                progress['projects'][project]['state'] = 'downloading'
                report()
                staged[project] = [stage(f, directory) for f in files]
                progress['projects'][project]['state'] = 'verified_downloaded_waiting_for_publication'
                report()
            for row, files in pending:
                project = row['hit_project_label']
                wait_for_writer()
                cache = ProjectCache(a.cache)
                key = cache.project(project, row['img_taxon_ids'])
                queue = connection(a.cache)
                versions = {}
                for record in staged[project]:
                    f = record['metadata']
                    version = hashlib.sha256((f['file_id'] + ':' + f['md5'] + ':' + str(f['bytes'])).encode()).hexdigest()
                    # The owned immutable object was fully checked before registration.
                    cache.db.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?,?,?,?,?,?,?,?,?)', (key, version, f['file_id'], f['file_name'], f['role'], f['bytes'], f['md5'], record['sha256'], record['path'], 'complete', source_setting('retry_img_file.py', 'download_base_url')+f['file_id']+'/', time.time()))
                    cache.db.commit()
                    cache.link(key, version, Path(record['path']), f['file_name'], f['role'])
                    queue.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?,?,?)', (f['file_id'], json.dumps(f), 'cached', version, '', time.time()))
                    queue.commit()
                    versions[f['role']] = version
                progress['projects'][project]['state'] = 'preparing_sources'
                report()
                cache.prepare_sources(key, versions)
                cache.db.close()
                queue.close()
                if not sources_cached(project):
                    raise ValueError('Cached source-pair validation failed')
                progress['projects'][project]['state'] = 'sources_cached'
                report()
            report('batch_complete')
        report('complete')
    finally:
        lock.close()


if __name__ == '__main__':
    main()
