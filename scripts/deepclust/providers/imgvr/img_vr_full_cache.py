#!/usr/bin/env python3
"""Cache complete pinned IMG/VR release files, reusing verified metadata and identical source bytes."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import fcntl
import hashlib
import json
from pathlib import Path
import time

import requests

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.manage_img_restoration import authenticate
from scripts.deepclust.common.nucleotide_common import now, write_json
from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting


def select_files(inventory, release, assets):
    entries = [(org, f) for org in inventory['organisms'] for f in org['files']]
    selected = []
    for name, role in assets.items():
        matches = [(org, f) for org, f in entries if f['file_name'] == name and
                   release in f.get('metadata', {}).get('portal', {}).get('display_location', [])]
        if len(matches) != 1:
            raise ValueError('Expected exactly one pinned release asset: ' + name)
        org, wanted = matches[0]
        same = [(o, f) for o, f in entries if o['id'] == org['id'] and f['file_name'] == name and
                f['file_size'] == wanted['file_size'] and f.get('md5sum') == wanted.get('md5sum') and
                f['file_status'] == 'RESTORED']
        if not wanted.get('md5sum') or not same:
            raise ValueError('No restored checksum-verified source for ' + name)
        source_org, source = min(same, key=lambda pair: pair[1]['_id'] != wanted['_id'])
        selected.append(dict(file_id=wanted['_id'], file_name=name, role=role,
                             bytes=wanted['file_size'], md5=wanted['md5sum'],
                             source_file_id=source['_id'], organism_id=source_org['id'],
                             top_hit=source_org['top_hit']['_id'], source_status=source['file_status'],
                             identical_source=source['_id'] != wanted['_id']))
    return sorted(selected, key=lambda f: f['bytes'])


def main():
    p = ArgumentParser(source_id=__file__, description=__doc__)
    for name in ('cache', 'inventory', 'token-file'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--release', required=True)
    p.add_argument('--acquisition-mode', choices=['whole_project'], required=True)
    p.add_argument('--watch', action='store_true')
    p.add_argument('--retry-seconds', type=float, default=default_value(__file__, 'retry_seconds'))
    p.add_argument('--max-wait-hours', type=float, default=default_value(__file__, 'max_wait_hours'))
    a = p.parse_args()
    if a.retry_seconds <= 0 or a.max_wait_hours <= 0:
        p.error('Wait settings must be positive')
    a.cache.mkdir(parents=True, exist_ok=True)
    with (a.cache / 'full_cache_download.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        inventory = json.loads(a.inventory.read_text())
        if inventory.get('next_page'):
            raise ValueError('Incomplete paginated inventory')
        files = select_files(inventory, a.release, source_setting(__file__, 'assets'))
        plan = dict(release=a.release, files=files, source_bytes=sum(f['bytes'] for f in files))
        plan_path = a.cache / 'full_download_plan.json'
        if plan_path.exists():
            old = json.loads(plan_path.read_text())
            identity = lambda data: (data['release'], [(f['file_id'], f['bytes'], f['md5']) for f in data['files']])
            if identity(old) != identity(plan):
                raise ValueError('Pinned release asset identity changed')
        write_json(plan_path, plan)
        cache = ProjectCache(a.cache)
        project = cache.project(a.release)
        records = []
        deadline = time.monotonic() + a.max_wait_hours * 3600
        def report(stage, **extra):
            state = dict(updated=now(), stage=stage, release=a.release, files_cached=len(records),
                         files_total=len(files), source_bytes=plan['source_bytes'], **extra)
            write_json(a.cache / 'full_cache_status.json', state)
            print(json.dumps(state), flush=True)
        for f in files:
            version = hashlib.sha256((f['file_id'] + ':' + f['md5'] + ':' + str(f['bytes'])).encode()).hexdigest()
            report('checking_or_downloading', file=f['file_name'], file_bytes=f['bytes'], version=version)
            while True:
                try:
                    source_url = source_setting(__file__, 'download_base_url') + f['source_file_id'] + '/'
                    context = dict(f, file_id=f['source_file_id'])
                    version, path, reused = cache.fetch(project, f['file_id'], source_url, f['file_name'], f['role'],
                        f['bytes'], f['md5'], auth_headers=authenticate(a.token_file),
                        acquisition_mode=a.acquisition_mode, jgi_context=context)
                    break
                except requests.RequestException as error:
                    status = getattr(getattr(error, 'response', None), 'status_code', None)
                    report('waiting_for_authentication' if status in (401, 403) else 'waiting_for_network',
                           file=f['file_name'], http_status=status)
                    if not a.watch or time.monotonic() >= deadline or (status is not None and status < 500 and status not in (401, 403, 408, 429)):
                        raise
                    time.sleep(a.retry_seconds)
            stored = dict(f, version=version, path=str(path), reused=reused)
            if f['role'] == 'nucleotide_gzip' and path.suffix == '.bgz':
                stored.update(storage_format='bgzf', stored_bytes=path.stat().st_size)
            records.append(stored)
            report('verified_cached', file=f['file_name'], reused=reused)
        write_json(a.cache / 'full_cache_ready.json', dict(release=a.release, completed=now(), files=records,
                   source_bytes=plan['source_bytes'], scope='Complete compressed source release; derived membership index not included'))
        report('full_cache_ready')
        cache.db.close()


if __name__ == '__main__':
    main()
