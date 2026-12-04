#!/usr/bin/env python3
"""Read-only DeepClust/NR preflight and existing A20-helper smoke test."""
import argparse
import gzip
import json
import re
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('project-dir', 'deepclust-hashes', 'hash-receipt', 'nr-db',
                 'blastdbcmd', 'a20-helper', 'sample-count-receipt'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--sample-accession', required=True)
    args = parser.parse_args()
    project = args.project_dir.resolve(strict=True)
    output = args.sample_count_receipt.resolve()
    if not output.is_relative_to(project) or output.exists():
        parser.error('Sample receipt must be a new file in the separate project directory')
    if not output.parent.is_dir():
        parser.error('Sample receipt parent directory must already exist')
    hashes = args.deepclust_hashes.resolve(strict=True)
    receipt = json.loads(args.hash_receipt.read_text())
    if receipt.get('status') != 'complete' or receipt['input']['alphabet'] != 20:
        raise ValueError('Input hash receipt is not a completed A20 result')
    if Path(receipt['output']['path']).resolve() != hashes:
        raise ValueError('Hash path does not match the receipt')
    stat = hashes.stat()
    if stat.st_size != receipt['output']['bytes'] or stat.st_mtime_ns != receipt['output']['mtime_ns']:
        raise ValueError('Hash file size or mtime differs from the receipt')
    with gzip.open(hashes, 'rt', encoding='ascii') as stream:
        sample = [next(stream).rstrip('\n') for _ in range(3)]
    if any(not re.fullmatch('[0-9a-f]{64}', x) for x in sample) or sample != sorted(set(sample)):
        raise ValueError('First three hashes are not strictly sorted lowercase SHA-256')
    info = subprocess.run([str(args.blastdbcmd), '-db', str(args.nr_db),
                           '-dbtype', 'prot', '-info'], check=True, capture_output=True, text=True)
    print('Existing DeepClust hashes: receipt and file metadata match')
    print('DeepClust unique A20 digests:', receipt['unique_hashes'])
    print('Compressed hash bytes:', stat.st_size)
    print('First three sorted hashes: format and order valid')
    print('NR database information:')
    print('\n'.join(info.stdout.splitlines()[:7]))
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*\.\d+', args.sample_accession):
        parser.error('Sample accession must be a versioned protein accession')
    fetch = subprocess.run([str(args.blastdbcmd), '-db', str(args.nr_db), '-dbtype', 'prot',
                            '-entry', args.sample_accession, '-target_only', '-outfmt', '%f'],
                           check=True, capture_output=True)
    if not fetch.stdout.startswith(('>'+args.sample_accession).encode()+b' '):
        raise ValueError('Returned FASTA header does not match the requested accession')
    # The existing native helper supplies all sequence normalization and hashing.
    identity_table = bytes(range(256)).hex()
    result = subprocess.run([str(args.a20_helper), identity_table, str(output)],
                            input=fetch.stdout, capture_output=True, check=True)
    digest = result.stdout.decode('ascii').strip()
    if not re.fullmatch('[0-9a-f]{64}', digest):
        raise ValueError('A20 helper did not return exactly one SHA-256 digest')
    counts = json.loads(output.read_text())
    if counts.get('sequences') != 1:
        raise ValueError('A20 helper did not process exactly one sequence')
    print('Sample accession:', args.sample_accession)
    print('Sample A20 SHA-256:', digest)
    print('Sample count receipt:', output)
    print('No full hash comparison or cluster assignment was performed.')


if __name__ == '__main__':
    main()
