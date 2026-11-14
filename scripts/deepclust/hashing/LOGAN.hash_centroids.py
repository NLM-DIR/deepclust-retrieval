"""Stream split zstd FASTA into NR-compatible sorted unique SHA-256 gzip lists."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import scripts.deepclust.hashing.protein_alphabets as protein_alphabets
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[3]
SPEC = {'translation_table': protein_alphabets.translation_table, 'alphabet_spec': protein_alphabets.alphabet_spec}


def fingerprint(path):
    stat = path.stat()
    return {'path': str(path.resolve()), 'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def main(argv=None):
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--input', type=Path, nargs='+', required=True,
                        help='One zstd file or ALL split parts, supplied in numeric order')
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--scratch-dir', type=Path, required=True)
    parser.add_argument('--alphabet', type=int, choices=(10, 15, 20), nargs='+', default=default_value(__file__, 'alphabet'))
    parser.add_argument('--threads', type=int, default=default_value(__file__, 'threads'))
    parser.add_argument('--sort-memory', default=default_value(__file__, 'sort_memory'), help='GNU sort memory per alphabet')
    parser.add_argument('--compress-sort-temp', action='store_true',
                        help='Compress sort spill files with zstd to reduce scratch usage')
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error('--threads must be positive')
    paths = [p.resolve(strict=True) for p in args.input]
    if len(paths) != len(set(paths)):
        parser.error('Duplicate input parts')
    # Split-stream suffixes must be complete and ordered, starting at zero.
    if len(paths) > 1:
        stems = {str(p).rsplit('.', 1)[0] for p in paths}
        suffixes = [p.suffix[1:] for p in paths]
        if len(stems) != 1 or not all(s.isdigit() for s in suffixes) or list(map(int, suffixes)) != list(range(len(paths))):
            parser.error('Split parts must share a prefix and be consecutive from zero in numeric order')
    alphabets = list(dict.fromkeys(args.alphabet))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.scratch_dir.mkdir(parents=True, exist_ok=True)
    outputs = [args.output_dir / f'centroids.A{a}.sha256.sorted.gz' for a in alphabets]
    for output in outputs:
        for path in (output, output.with_suffix('.json'), output.with_suffix('.log')):
            if path.exists():
                raise FileExistsError(path)
    sources = [fingerprint(p) for p in paths]
    with tempfile.TemporaryDirectory(prefix='centroid-hashes.', dir=args.scratch_dir) as tmp:
        scratch = Path(tmp)
        sort_options = []
        if args.compress_sort_temp:
            wrapper = scratch / 'sort-zstd'
            wrapper.write_text('#!/bin/sh\nexec zstd -q -1 "$@"\n')
            wrapper.chmod(0o700)
            sort_options = ['--compress-program=' + str(wrapper.resolve())]
        helper = scratch / 'fasta_sha256'
        cpp = ROOT / 'src/deepclust/fasta_sha256.cpp'
        subprocess.run(['g++', '-O3', '-std=c++17', str(cpp), '-lcrypto', '-o', str(helper)], check=True)
        for alphabet, output in zip(alphabets, outputs):
            table = SPEC['translation_table'](alphabet) or bytes(range(256))
            spec = SPEC['alphabet_spec'](alphabet)
            counts = scratch / 'counts.json'
            partial = output.with_suffix('.gz.partial')
            receipt = output.with_suffix('.json')
            state = {'status': 'running', 'started_utc': datetime.now(timezone.utc).isoformat(),
                     'alphabet': alphabet, 'hash_encoding': spec, 'sources': sources,
                     'sort_memory': args.sort_memory, 'compressed_sort_temporary_files': args.compress_sort_temp,
                     'output': str(output.resolve()), 'format': 'lowercase SHA-256 hex; one per line; LC_ALL=C sorted unique; gzip',
                     'helper_sha256': hashlib.sha256(cpp.read_bytes()).hexdigest()}
            receipt.write_text(json.dumps(state, indent=2) + '\n')
            procs = []
            try:
                print(f'A{alphabet}: streaming FASTA, hashing and sorting', flush=True)
                with output.with_suffix('.log').open('wb') as log, partial.open('xb') as sink:
                    def launch(command, **kwargs):
                        p = subprocess.Popen(command, stderr=log, **kwargs)
                        procs.append(p)
                        return p
                    cat = launch(['cat', '--', *map(str, paths)], stdout=subprocess.PIPE)
                    decode = launch(['zstd', '-dc'], stdin=cat.stdout, stdout=subprocess.PIPE)
                    cat.stdout.close()
                    hasher = launch([str(helper), table.hex(), str(counts)], stdin=decode.stdout, stdout=subprocess.PIPE)
                    decode.stdout.close()
                    sort = launch(['sort', '-u', '-S', args.sort_memory, f'--parallel={args.threads}', '-T', str(scratch), *sort_options],
                                  stdin=hasher.stdout, stdout=subprocess.PIPE, env=dict(os.environ, LC_ALL='C'))
                    hasher.stdout.close()
                    compressor = ['pigz', '-6', '-p', str(args.threads)] if shutil.which('pigz') else ['gzip', '-6']
                    gzip = launch(compressor, stdin=subprocess.PIPE, stdout=sink)
                    digest = hashlib.sha256()
                    unique = 0
                    while chunk := sort.stdout.read(4 << 20):
                        digest.update(chunk)
                        unique += chunk.count(b'\n')
                        gzip.stdin.write(chunk)
                    sort.stdout.close()
                    gzip.stdin.close()
                    codes = [p.wait() for p in reversed(procs)]
                    if any(codes):
                        raise RuntimeError(f'Pipeline failed {codes}; inspect {output.with_suffix(".log")}')
                if sources != [fingerprint(p) for p in paths]:
                    raise RuntimeError('Input parts changed during processing')
                sequence_count = json.loads(counts.read_text())['sequences']
                if not 0 < unique <= sequence_count:
                    raise ValueError('Invalid unique hash count')
                # Exclusive publication protects existing reference lists.
                os.link(partial, output)
                state.update(status='complete', sequences=sequence_count, unique_hashes=unique,
                             text_sha256=digest.hexdigest(), output_bytes=output.stat().st_size,
                             completed_utc=datetime.now(timezone.utc).isoformat())
                receipt.write_text(json.dumps(state, indent=2) + '\n')
                print(f'A{alphabet}: {sequence_count:,} proteins; {unique:,} unique hashes; {output}', flush=True)
            except Exception as error:
                state.update(status='failed', error=str(error))
                receipt.write_text(json.dumps(state, indent=2) + '\n')
                raise
            finally:
                for process in reversed(procs):
                    if process.poll() is None:
                        process.kill()
                    process.wait()
                partial.unlink(missing_ok=True)


if __name__ == '__main__':
    main()
