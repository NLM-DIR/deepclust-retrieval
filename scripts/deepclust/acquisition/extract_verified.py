#!/usr/bin/env python3
"""Extract explicitly selected local tars, verify bytes, then remove each tar."""
import datetime
import fcntl
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import sys
import tarfile
import time


def report(message):
    print(datetime.datetime.now().astimezone().isoformat(), message, flush=True)


def run(root, names):
    output = root / 'extracted'
    output.mkdir(exist_ok=True)
    lock = (output / '.verified-extraction.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    for name in names:
        archive = root / name
        final = output / name.removesuffix('.tar')
        staging = output / ('.' + name + '.extracting')
        receipt = output / (name + '.verified.json')
        if final.exists() or staging.exists() or receipt.exists():
            raise RuntimeError(f'Existing output requires inspection: {name}')
        before = archive.stat()
        with tarfile.open(archive, 'r:') as tar:
            members = tar.getmembers()
            seen = set()
            for member in members:
                path = PurePosixPath(member.name)
                if path.is_absolute() or '..' in path.parts:
                    raise RuntimeError(f'Unsafe path: {member.name}')
                if not (member.isfile() or member.isdir()):
                    raise RuntimeError(f'Unsupported member type: {member.name}')
                if member.isfile() and (not path.parts or str(path) in seen):
                    raise RuntimeError(f'Duplicate or empty file path: {member.name}')
                seen.add(str(path))
            required = sum((m.size + 4095) // 4096 * 4096 for m in members if m.isfile())
            free = shutil.disk_usage(root).free
            if required + 10 * 2**30 > free:
                report(f'SKIP {name}: needs {required / 2**40:.3f} TiB plus reserve; free {free / 2**40:.3f} TiB')
                continue
            staging.mkdir()
            records = []
            report(f'EXTRACT {name}: {required / 2**40:.3f} TiB')
            copied = 0
            last = time.monotonic()
            for member in members:
                target = staging / member.name
                if member.isdir():
                    target.mkdir(parents=True, exist_ok=True)
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                digest = hashlib.sha256()
                size = 0
                with tar.extractfile(member) as source, target.open('xb') as destination:
                    while True:
                        block = source.read(8 * 2**20)
                        if not block:
                            break
                        destination.write(block)
                        digest.update(block)
                        size += len(block)
                        copied += len(block)
                        if time.monotonic() - last >= 60:
                            report(f'EXTRACT {name}: {copied / 2**30:.1f} GiB / {required / 2**30:.1f} GiB')
                            last = time.monotonic()
                    destination.flush()
                    os.fsync(destination.fileno())
                if size != member.size:
                    raise RuntimeError(f'Size mismatch: {member.name}')
                os.chmod(target, member.mode & 0o777)
                os.utime(target, (member.mtime, member.mtime))
                records.append(dict(path=member.name, size=size, sha256=digest.hexdigest()))
        report(f'VERIFY {name}: reading extracted files back')
        checked = 0
        last = time.monotonic()
        for record in records:
            target = staging / record['path']
            if target.stat().st_size != record['size']:
                raise RuntimeError(f'Verification size mismatch: {target}')
            digest = hashlib.sha256()
            with target.open('rb') as source:
                while True:
                    block = source.read(8 * 2**20)
                    if not block:
                        break
                    digest.update(block)
                    checked += len(block)
                    if time.monotonic() - last >= 60:
                        report(f'VERIFY {name}: {checked / 2**30:.1f} GiB / {required / 2**30:.1f} GiB')
                        last = time.monotonic()
            if digest.hexdigest() != record['sha256']:
                raise RuntimeError(f'Checksum mismatch: {target}')
        after = archive.stat()
        if (before.st_ino, before.st_size, before.st_mtime_ns) != (after.st_ino, after.st_size, after.st_mtime_ns):
            raise RuntimeError(f'Archive changed during extraction: {archive}')
        staging.rename(final)
        with receipt.open('x') as handle:
            json.dump(dict(archive=name, archive_size=before.st_size,
                           verified_at=datetime.datetime.now().astimezone().isoformat(),
                           files=records), handle, indent=2)
            handle.write('\n')
            handle.flush()
            os.fsync(handle.fileno())
        archive.unlink()
        report(f'DONE {name}: verified {len(records)} files; deleted tar; free {shutil.disk_usage(root).free / 2**40:.3f} TiB')
    report('COMPLETE')


if __name__ == '__main__':
    try:
        run(Path(sys.argv[1]).resolve(), sys.argv[2:])
    except Exception as error:
        report(f'FAILED: {error}; source tar retained unless already reported DONE')
        raise
