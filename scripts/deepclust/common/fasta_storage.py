"""BGZF sequence objects. Project indexes keep logical (uncompressed) offsets."""
from contextlib import contextmanager
import gzip
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile


def open_source(path, mode='rb'):
    path = Path(path)
    with path.open('rb') as handle:
        compressed = handle.read(2) == b'\x1f\x8b'
    return gzip.open(path, mode) if compressed else path.open(mode)


@contextmanager
def bgzip_writer(path, index=None):
    command = ['bgzip', '-c']
    if index is not None:
        command.extend(['-i', '-I', str(index)])
    with Path(path).open('wb') as output:
        with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=output) as proc:
            with proc.stdin:
                yield proc.stdin
            if proc.wait():
                raise RuntimeError(f'bgzip exited with status {proc.returncode}')


def bgzip_file(source, target):
    """Publish BGZF with a matching .gzi. A file with a new name becomes visible last."""
    target = Path(target)
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as output:
        tmp = Path(output.name)
    idx = Path(str(tmp) + '.gzi')
    try:
        with open_source(source) as inp, bgzip_writer(tmp, idx) as out:
            shutil.copyfileobj(inp, out, 1024 * 1024)
        os.chmod(tmp, Path(source).stat().st_mode & 0o777)
        os.replace(idx, str(target) + '.gzi')
        os.replace(tmp, target)
    finally:
        tmp.unlink(missing_ok=True)
        idx.unlink(missing_ok=True)


def logical_record(path, offset, size):
    """Translate the record's logical offset through the standard BGZF block index."""
    path = Path(path)
    index = Path(str(path) + '.gzi')
    if index.is_file():
        with index.open('rb') as handle:
            count, = struct.unpack('<Q', handle.read(8))
            lo, hi = 0, count
            block = start = 0
            while lo < hi:
                mid = (lo + hi) // 2
                handle.seek(8 + mid * 16)
                compressed, logical = struct.unpack('<QQ', handle.read(16))
                if logical <= offset:
                    block, start = compressed, logical
                    lo = mid + 1
                else:
                    hi = mid
        return block_record(path, block, offset - start, size)
    with open_source(path) as handle:
        handle.seek(offset)
        return handle.read(size)


def block_record(path, block, skip, size):
    """Read from a gzip member boundary, including across subsequent BGZF blocks."""
    with Path(path).open('rb') as raw:
        raw.seek(block)
        with gzip.GzipFile(fileobj=raw) as reader:
            reader.seek(skip)
            return reader.read(size)


def write_record(path, data):
    with bgzip_writer(path) as out:
        out.write(data)
