#!/usr/bin/env python3
"""Cache release-pinned IMG/VR metadata using JGI's grouped ZIP download API."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import time
import zipfile

import requests

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.manage_img_restoration import authenticate
from scripts.deepclust.common.nucleotide_common import now, write_json


ENDPOINT = source_setting(__file__, 'ENDPOINT')
NAMES = {'README.txt', 'IMGVR_all_Sequence_information.tsv', 'IMGVR_all_Host_information.tsv'}


def report(root, **values):
    status = dict(updated=now(), **values)
    write_json(root/'status.json', status)
    print(json.dumps(status), flush=True)


def import_member(cache, project, file, archive):
    """Read a single expected member; ZIP paths are never extracted to disk."""
    target = cache.root/'partial'/(file['_id']+'.unpacked')
    with zipfile.ZipFile(archive) as source:
        members = [m for m in source.infolist()
                   if not m.is_dir() and Path(m.filename).name == file['file_name']]
        if len(members) != 1 or members[0].file_size != file['file_size']:
            raise ValueError('ZIP member missing, ambiguous, or unexpected size')
        with source.open(members[0]) as inp, target.open('wb') as out:
            shutil.copyfileobj(inp, out, 8*2**20)
            out.flush()
            os.fsync(out.fileno())
    result = cache.fetch(project, file['_id'], target.as_uri(), file['file_name'],
                         'metadata', file['file_size'], file['md5sum'])
    cache.db.execute('UPDATE files SET source_url=? WHERE version_key=?',
                     (ENDPOINT, result[0]))
    cache.db.commit()
    target.unlink()
    return result


def prepare(args):
    cache = ProjectCache(args.cache)
    inventory = json.loads(args.inventory.read_text())
    choices = [(organism, file) for organism in inventory['organisms']
               for file in organism['files']
               if args.release in file.get('metadata', {}).get('portal', {}).get('display_location', [])
               and file['file_name'] in NAMES]
    if len(choices) != len(NAMES) or {f['file_name'] for _, f in choices} != NAMES:
        raise ValueError('Release does not contain exactly the three expected metadata files')
    choices.sort(key=lambda item: item[1]['file_size'])
    plan = dict(release=args.release, endpoint=ENDPOINT,
                uncompressed_bytes=sum(f['file_size'] for _, f in choices),
                files=[dict(organism_id=o['id'], top_hit=o['top_hit']['_id'], **f) for o, f in choices])
    plan_path = args.cache/'metadata_download_plan.json'
    if plan_path.exists() and json.loads(plan_path.read_text()) != plan:
        raise ValueError('Existing plan differs; use a separate cache for another selection')
    write_json(plan_path, plan)
    project = cache.project(args.release, metadata=dict(release=args.release, download_endpoint=ENDPOINT))
    receipt = []
    for organism, file in choices:
        version = hashlib.sha256((file['_id']+':'+file['md5sum']+':'+str(file['file_size'])).encode()).hexdigest()
        path = cache.cached(version)
        archive = args.cache/'partial'/(file['_id']+'.zip')
        partial = Path(str(archive)+'.partial')
        if path is None:
            payload = dict(ids={organism['id']: dict(file_ids=[file['_id']], top_hit=organism['top_hit']['_id'])},
                           api_version='2', send_mail=False)
            while not archive.exists():
                try:
                    headers = authenticate(args.token_file)
                    with requests.post(ENDPOINT, json=payload, headers=headers, stream=True,
                                       timeout=(15, 180), allow_redirects=False) as response:
                        response.raise_for_status()
                        if response.status_code != 200:
                            raise ValueError('Unexpected ZIP response status')
                        if 'zip' not in response.headers.get('Content-Type', '').lower():
                            raise ValueError('Expected ZIP download, not a web page or JSON response')
                        count = 0
                        last = 0
                        with partial.open('wb') as out:
                            for chunk in response.iter_content(2**20):
                                if chunk:
                                    out.write(chunk)
                                    count += len(chunk)
                                if time.monotonic()-last >= 60:
                                    report(args.cache, stage='downloading', file=file['file_name'],
                                           zip_bytes=count, source_bytes=file['file_size'])
                                    last = time.monotonic()
                            out.flush()
                            os.fsync(out.fileno())
                    if not zipfile.is_zipfile(partial):
                        raise ValueError('Incomplete or invalid ZIP response')
                    partial.replace(archive)
                except (requests.RequestException, OSError) as error:
                    status = getattr(getattr(error, 'response', None), 'status_code', None)
                    if status is not None and status not in [401, 403, 408, 429] and status < 500:
                        raise
                    if not args.watch:
                        raise
                    report(args.cache, stage='waiting_for_token' if status in [401, 403] else 'waiting_for_network',
                           file=file['file_name'], error=type(error).__name__, retry_seconds=60)
                    time.sleep(60)
            report(args.cache, stage='verifying_and_caching', file=file['file_name'])
            version, path, _ = import_member(cache, project, file, archive)
            archive.unlink()
            time.sleep(30)
        receipt.append(dict(name=file['file_name'], file_id=file['_id'], version=version,
                            md5=file['md5sum'], bytes=file['file_size'], path=str(path)))
        report(args.cache, stage='cached', file=file['file_name'], files_cached=len(receipt))
    write_json(args.cache/'metadata_ready.json', dict(release=args.release, files=receipt, completed=now()))
    report(args.cache, stage='metadata_ready', release=args.release, files_cached=len(receipt))


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--inventory', type=Path,required=True)
    parser.add_argument('--release', required=True)
    parser.add_argument('--token-file', type=Path, required=True)
    parser.add_argument('--watch', action='store_true')
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    with (args.cache/'metadata_download.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        prepare(args)


if __name__ == '__main__':
    main()
