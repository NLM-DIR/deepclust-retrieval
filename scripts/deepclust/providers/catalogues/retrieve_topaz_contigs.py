#!/usr/bin/env python3
"""Retrieve full topaz nucleotide records for the source-specific hit list."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import fcntl
import hashlib
import json
from pathlib import Path

from scripts.deepclust.common.fasta_storage import bgzip_file
from scripts.deepclust.common.nucleotide_common import main


def assembly_entry(path):
    path = Path(path)
    if path.parent.name != 'assemblies' or not path.name.endswith('.fna.gz'):
        raise FileNotFoundError(path)
    name = path.name.removesuffix('.fna.gz')
    catalogue = path.parent.parent / 'catalogue'
    local = catalogue / (name + '.json')
    if local.is_file():
        records = json.loads(local.read_text())['data']
    else:
        records = json.loads((catalogue/'osf_mag_files.json').read_text())[name]['files']
    matches = [r for r in records if r['attributes']['name'] == path.name]
    if len(matches) != 1:
        raise ValueError('Expected one exact assembly in OSF inventory: ' + path.name)
    return matches[0]


def restore_assembly(path, client):
    path = Path(path)
    entry = assembly_entry(path)
    with Path(str(path) + '.download.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if path.is_file():
            return path
        partial = Path(str(path) + '.download.partial')
        try:
            with client.request(entry['links']['download'], stream=True) as response, partial.open('wb') as out:
                for block in response.iter_content(1024 * 1024):
                    out.write(block)
            with partial.open('rb') as handle:
                digest = hashlib.file_digest(handle, 'sha256').hexdigest()
            attr = entry['attributes']
            if partial.stat().st_size != attr['size'] or digest != attr['extra']['hashes']['sha256']:
                raise ValueError('TOPAZ download differs from OSF inventory')
            bgzip_file(partial, path)
        finally:
            partial.unlink(missing_ok=True)
    return path


if __name__ == '__main__':
    main('topaz')
