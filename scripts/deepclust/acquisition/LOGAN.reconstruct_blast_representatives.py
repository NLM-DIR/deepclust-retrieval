"""Reconstruct the verified split DeepClust BLAST archive and validate DIAMOND access."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import tarfile
import threading
import time


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--diamond', type=Path, required=True)
    parser.add_argument('--prefix', default=default_value(__file__, 'prefix'))
    parser.add_argument('--wait', action='store_true')
    parser.add_argument('--stream-while-downloading', action='store_true', help='Start from the first verified part, waiting for later verified parts in order')
    parser.add_argument('--discard-archive-parts', action='store_true', help='Remove verified compressed parts after the decompressor consumes them')
    parser.add_argument('--reserve-gib', type=float, default=default_value(__file__, 'reserve_gib'))
    args = parser.parse_args()
    if args.stream_while_downloading and not args.discard_archive_parts:
        parser.error('--stream-while-downloading requires --discard-archive-parts')
    root = args.root.resolve()
    record_path = root / 'reconstruction.json'
    final = root / 'database'
    staging = root / 'database.unpacking'
    state = {'status': 'waiting_for_verified_downloads', 'files': {},
             'started_utc': datetime.now(timezone.utc).isoformat(),
             'diamond': str(args.diamond), 'database_prefix': str(final / args.prefix)}
    if record_path.exists():
        state = json.loads(record_path.read_text())
        if state['status'] == 'complete':
            print('Database already complete:', state['database_prefix'], flush=True)
            return

    save_lock = threading.RLock()

    def save():
        with save_lock:
            write_state()

    def write_state():
        state['updated_utc'] = datetime.now(timezone.utc).isoformat()
        temp = record_path.with_suffix('.tmp')
        temp.write_text(json.dumps(state, indent=2) + '\n')
        temp.replace(record_path)

    save()
    while True:
        download = json.loads((root / 'download.json').read_text())
        first = download.get('parts', {}).get('deepclust_reps_blast.tar.zst.000', {})
        if download['status'] == 'complete' or (args.stream_while_downloading and first.get('status') == 'verified'):
            break
        if download['status'] in ('failed', 'cancelled'):
            raise RuntimeError('Download did not complete: ' + download['status'])
        if not args.wait:
            raise RuntimeError('Downloads are not yet verified; use --wait')
        time.sleep(10)
    parts = []
    names = [f'deepclust_reps_blast.tar.zst.{i:03d}' for i in range(6)]
    for name in names:
        part = root / 'downloads' / name
        item = download.get('parts', {}).get(name, {})
        if args.stream_while_downloading and item.get('status') != 'verified':
            parts.append(part)
            continue
        if item.get('status') != 'verified' or part.stat().st_size != item['bytes']:
            raise RuntimeError('Missing or unverified archive part: ' + name)
        parts.append(part)
    if final.exists():
        raise FileExistsError('Database directory exists; refusing to overwrite')
    staging.mkdir(exist_ok=True)
    state['status'] = 'extracting_verified_archive'
    save()
    print('Reconstructing BLAST database from verified parts', flush=True)
    processes = []
    feeder = None
    feeder_errors = []
    try:
        with (root / 'decompression.log').open('ab') as log:
            cat = None
            if args.discard_archive_parts:
                zstd = subprocess.Popen(['zstd', '-dc'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log)
                processes.append(zstd)

                def feed():
                    try:
                        for part in parts:
                            if args.stream_while_downloading:
                                while True:
                                    current = json.loads((root / 'download.json').read_text())
                                    item = current.get('parts', {}).get(part.name, {})
                                    if item.get('status') == 'verified':
                                        if part.stat().st_size != item['bytes']:
                                            raise ValueError('Verified archive part changed: '+part.name)
                                        break
                                    if current['status'] in ('failed', 'cancelled'):
                                        raise RuntimeError('Download failed while waiting for '+part.name)
                                    time.sleep(5)
                            with part.open('rb') as stream:
                                while chunk := stream.read(8 << 20):
                                    zstd.stdin.write(chunk)
                            zstd.stdin.flush()
                            size = part.stat().st_size
                            part.unlink()
                            with save_lock:
                                state.setdefault('discarded_archive_parts', []).append({'path': str(part), 'bytes': size, 'reason': 'Verified compressed bytes fully consumed by decompressor'})
                                save()
                        zstd.stdin.close()
                    except Exception as exc:
                        feeder_errors.append(str(exc))
                        try:
                            zstd.stdin.close()
                        except (OSError, ValueError):
                            pass

                feeder = threading.Thread(target=feed, daemon=True)
                feeder.start()
            else:
                cat = subprocess.Popen(['cat', *map(str, parts)], stdout=subprocess.PIPE, stderr=log)
                processes.append(cat)
                zstd = subprocess.Popen(['zstd', '-dc'], stdin=cat.stdout, stdout=subprocess.PIPE, stderr=log)
                processes.append(zstd)
                cat.stdout.close()
            last_save = time.monotonic()
            with tarfile.open(fileobj=zstd.stdout, mode='r|') as archive:
                for member in archive:
                    relative = PurePosixPath(member.name)
                    if relative.is_absolute() or '..' in relative.parts:
                        raise ValueError('Archive path escapes database directory: ' + member.name)
                    target = staging.joinpath(*relative.parts)
                    if member.isdir():
                        target.mkdir(parents=True, exist_ok=True)
                        continue
                    if not member.isfile():
                        raise ValueError('Unexpected non-regular BLAST archive entry: ' + member.name)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    previous = state['files'].get(member.name)
                    if target.exists():
                        current = target.stat()
                        if previous and current.st_size == member.size == previous['bytes'] and current.st_mtime_ns == previous['mtime_ns']:
                            continue
                        raise FileExistsError('Unexpected existing database file: ' + str(target))
                    temporary = target.with_name(target.name + '.partial')
                    available = shutil.disk_usage(root).free
                    extra = temporary.stat().st_size if temporary.exists() else 0
                    if member.size > available + extra - int(args.reserve_gib * 2**30):
                        raise RuntimeError(f'Insufficient space for {member.name}: needs {member.size} bytes; available {available}')
                    state.update(current_file=member.name, current_file_expected_bytes=member.size,
                                 current_file_written_bytes=0)
                    save()
                    print('Extracting', member.name, member.size, 'bytes', flush=True)
                    written = 0
                    source = archive.extractfile(member)
                    with temporary.open('wb') as output:
                        while chunk := source.read(8 << 20):
                            output.write(chunk)
                            written += len(chunk)
                            if time.monotonic() - last_save >= 10:
                                state['current_file_written_bytes'] = written
                                save()
                                last_save = time.monotonic()
                    if written != member.size:
                        raise ValueError('Truncated archive member: ' + member.name)
                    temporary.replace(target)
                    stat = target.stat()
                    state['files'][member.name] = {'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns}
                    state['current_file_written_bytes'] = written
                    state['unpacked_bytes'] = sum(r['bytes'] for r in state['files'].values())
                    save()
            # Drain tar padding so the decompressor checks the final zstd checksum.
            while zstd.stdout.read(8 << 20):
                pass
            zstd.stdout.close()
            zstd_status = zstd.wait()
            if feeder is not None:
                feeder.join()
            cat_status = cat.wait() if cat is not None else 0
            if zstd_status != 0 or cat_status != 0 or feeder_errors:
                raise RuntimeError('Archive decompression failed; see decompression.log; '+str(feeder_errors))
        state['zstd_stream_integrity_verified'] = True
        state['status'] = 'validating_BLAST_and_DIAMOND'
        save()
        prefix = staging / args.prefix
        for label, command in [
            ('blastdbcmd_info', ['blastdbcmd', '-db', str(prefix), '-info']),
            ('diamond_dbinfo', [str(args.diamond), 'dbinfo', '--db', str(prefix)]),
        ]:
            result = subprocess.run(command, capture_output=True, text=True)
            (root / (label + '.txt')).write_text(result.stdout + result.stderr)
            if result.returncode:
                raise RuntimeError(label + ' failed; inspect its report')
            state[label] = result.stdout + result.stderr
        state['diamond_version'] = subprocess.check_output([str(args.diamond), 'version'], text=True).strip()
        staging.rename(final)
        (root / 'database_prefix.txt').write_text(str(final / args.prefix) + '\n')
        state.update(status='complete', completed_utc=datetime.now(timezone.utc).isoformat())
        save()
        print('Validated searchable BLAST database:', final / args.prefix, flush=True)
    except Exception as exc:
        state.update(status='failed', error=str(exc))
        save()
        raise
    finally:
        for process in reversed(processes):
            if process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
        if feeder is not None:
            feeder.join(timeout=10)


if __name__ == '__main__':
    main()
