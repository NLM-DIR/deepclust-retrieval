#!/usr/bin/env python3
"""Download an explicit checksum-pinned release manifest with resumable ranges."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
import fcntl
import hashlib
import json
from pathlib import Path
import time

from scripts.deepclust.common.cache_http_ranges import cache as cache_ranges, checksum
from scripts.deepclust.common.nucleotide_common import now, write_json
from scripts.deepclust.common.script_config import ArgumentParser


def acquire(item, settings, folder):
    folder.mkdir(parents=True, exist_ok=True)
    receipt = folder/'download.complete.json'
    if receipt.exists():
        saved = json.loads(receipt.read_text())
        if saved['file'] != item:
            raise ValueError('Pinned release file changed')
        path = Path(saved['path'])
        if path.exists() and path.stat().st_size == item['bytes']:
            return saved
        inspected = folder/'inspection.complete.json'
        if inspected.exists():
            result = json.loads(inspected.read_text())
            if result.get('source_sha256') == saved['sha256'] and (result.get('raw_removed') or result.get('raw_removal_authorized')):
                for record in result['retained']:
                    target = Path(record['path'])
                    if not target.is_file() or target.stat().st_size != record['bytes']:
                        raise ValueError('Retained release metadata missing or changed')
                return saved
        raise ValueError('Completed release file is missing or changed')
    if item.get('reuse_path'):
        path = Path(item['reuse_path'])
        if path.stat().st_size != item['bytes'] or checksum(path, 'md5') != item['md5']:
            raise ValueError('Reusable release object fingerprint differs')
        digest = checksum(path, 'sha256')
        owned = False
    else:
        config = dict(settings, name=item['name'], url=item['url'], bytes=item['bytes'], md5=item['md5'])
        path = cache_ranges(config, folder/'ranges')
        digest = json.loads((folder/'ranges/complete.json').read_text())['sha256']
        owned = True
    result = dict(completed=now(), file=item, path=str(path.resolve()), sha256=digest, owned=owned)
    write_json(receipt, result)
    return result


def run(config, output):
    items = config['files']
    if config['file_workers'] < 1 or not items:
        raise ValueError('Explicit files and positive concurrency required')
    ids = [str(item['id']) for item in items]
    if len(set(ids)) != len(ids) or any(not value.isdigit() for value in ids):
        raise ValueError('Release file IDs must be unique numeric values')
    for item in items:
        if Path(item['name']).name != item['name'] or item['name'] in ('.', '..'):
            raise ValueError('Invalid release filename')
    output.mkdir(parents=True, exist_ok=True)
    with (output/'worker.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        pinned = output/'request.json'
        if pinned.exists() and json.loads(pinned.read_text()) != config:
            raise ValueError('Release request differs; choose another output directory')
        write_json(pinned, config)
        completed = {}; failures = {}; started = time.monotonic()
        def snapshot(pending):
            result = dict(updated=now(), release=config['release'], requested_files=len(items),
                          requested_bytes=sum(item['bytes'] for item in items),
                          downloaded_files=len(completed), downloaded_bytes=sum(x['file']['bytes'] for x in completed.values()),
                          failed_files=len(failures), pending_files=pending,
                          failures=failures, elapsed_seconds=time.monotonic()-started)
            write_json(output/'status.json', result)
            print(json.dumps(result), flush=True)
            return result
        with ThreadPoolExecutor(max_workers=config['file_workers']) as pool:
            pending = {pool.submit(acquire, item, config['ranges'], output/'objects'/str(item['id'])): item
                       for item in sorted(items, key=lambda row: row['bytes'])}
            snapshot(len(pending))
            while pending:
                done, _ = wait(pending, timeout=config['status_seconds'], return_when=FIRST_COMPLETED)
                for future in done:
                    item = pending.pop(future)
                    try:
                        completed[str(item['id'])] = future.result()
                    except Exception as error:
                        failures[str(item['id'])] = dict(name=item['name'], error=repr(error))
                snapshot(len(pending))
        result = snapshot(0)
        result.update(completed=now(), success=not failures, files=list(completed.values()))
        write_json(output/'download.finished.json', result)
        return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not run(json.loads(args.config.read_text()), args.output)['success']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
