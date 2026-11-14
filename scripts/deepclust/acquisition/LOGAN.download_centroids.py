"""Download and checksum all five published DeepClust centroid FASTA parts."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import threading
import time
import urllib.request

BASE = source_setting(__file__, 'BASE')


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--jobs', type=int, default=default_value(__file__, 'jobs'))
    args = parser.parse_args()
    root = args.output_dir
    downloads = root / 'downloads'
    downloads.mkdir(parents=True, exist_ok=True)
    state_path = root / 'download.json'
    checksums = urllib.request.urlopen(BASE + 'centroids.dedup.faa.md5sum', timeout=60).read()
    (root / 'publisher.md5sum').write_bytes(checksums)
    expected = dict((line.split()[1], line.split()[0]) for line in checksums.decode().splitlines())
    (root / 'publisher.readme').write_bytes(urllib.request.urlopen(BASE + 'centroids.dedup.faa.readme', timeout=60).read())
    state = {'status': 'downloading', 'source_base': BASE,
             'started_utc': datetime.now(timezone.utc).isoformat(), 'parts': {},
             'expected_fasta_md5': expected['centroids.dedup.faa']}
    lock = threading.Lock()

    def save():
        temporary = state_path.with_suffix('.tmp')
        temporary.write_text(json.dumps(state, indent=2) + '\n')
        temporary.replace(state_path)

    def one(number):
        name = f'centroids.dedup.faa.zst.{number:02d}'
        target = downloads / name
        partial = downloads / (name + '.part')
        with urllib.request.urlopen(urllib.request.Request(BASE + name, method='HEAD'), timeout=60) as response:
            headers = dict(response.headers.items())
        size = int(headers['content-length'])
        with lock:
            state['parts'][name] = {'status': 'downloading', 'expected_bytes': size,
                                    'md5_expected': expected[name], 'headers': headers}
            save()
        if not target.exists():
            with (root / (name + '.curl.log')).open('ab') as errors:
                subprocess.run(['curl', '--fail', '--location', '--silent', '--show-error',
                                '--retry', '5', '--retry-delay', '3', '--continue-at', '-',
                                '--output', str(partial), BASE + name], stderr=errors, check=True)
            if partial.stat().st_size != size:
                raise ValueError('Incomplete download: ' + name)
            partial.replace(target)
        md5, sha = hashlib.md5(), hashlib.sha256()
        with lock:
            state['parts'][name]['status'] = 'checksumming'
            save()
        with target.open('rb') as source:
            while chunk := source.read(8 << 20):
                md5.update(chunk)
                sha.update(chunk)
        if target.stat().st_size != size or md5.hexdigest() != expected[name]:
            raise ValueError('Published checksum mismatch: ' + name)
        with lock:
            state['parts'][name].update(status='verified', bytes=size,
                                       md5=md5.hexdigest(), sha256=sha.hexdigest())
            save()
        print('Verified', name, size, 'bytes', flush=True)

    with lock:
        save()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(one, i) for i in range(5)]
        while not all(f.done() for f in futures):
            with lock:
                for name, record in state['parts'].items():
                    p = downloads / (name + '.part')
                    if not p.exists():
                        p = downloads / name
                    record['downloaded_bytes'] = p.stat().st_size if p.exists() else 0
                state['updated_utc'] = datetime.now(timezone.utc).isoformat()
                save()
            time.sleep(10)
        for f in futures:
            f.result()
    with lock:
        state.update(status='complete', completed_utc=datetime.now(timezone.utc).isoformat())
        save()
    print('All five parts verified.', flush=True)


if __name__ == '__main__':
    main()
