#!/usr/bin/env python3
"""Retrieve ordered NCBI proteins and align them with MAFFT."""
import argparse
import os
import subprocess
import urllib.parse
import urllib.request
from pathlib import Path


def read_fasta(text):
    records = {}
    name = None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError('Duplicate FASTA accession: ' + name)
            records[name] = []
        elif name is None:
            raise ValueError('Sequence before FASTA header')
        else:
            records[name].append(line)
    return {name: ''.join(lines) for name, lines in records.items()}


def write_fasta(path, accessions, records):
    with path.open('x') as out:
        for accession in accessions:
            seq = records[accession]
            out.write('>' + accession + '\n')
            for pos in range(0, len(seq), 80):
                out.write(seq[pos:pos + 80] + '\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--accessions', type=Path, required=True, help='Text file: one accession per line, in path order')
    p.add_argument('--fasta', type=Path, required=True, help='Output: retrieved protein FASTA')
    p.add_argument('--alignment', type=Path, required=True, help='Output: aligned FASTA in input order')
    p.add_argument('--mafft', type=Path, required=True, help='Path to MAFFT executable')
    p.add_argument('--threads', type=int, required=True)
    p.add_argument('--ncbi-url', required=True, help='NCBI EFetch endpoint')
    p.add_argument('--timeout', type=int, required=True, help='NCBI request timeout in seconds')
    p.add_argument('--work-dir', type=Path, required=True, help='Directory for MAFFT temporary files')
    a = p.parse_args()
    ids = [line.strip() for line in a.accessions.read_text().splitlines() if line.strip()]
    if len(ids) < 2 or len(ids) != len(set(ids)) or any(len(x.split()) != 1 for x in ids):
        raise ValueError('Supply at least two unique accessions, one per line')
    if a.threads < 1:
        raise ValueError('Threads must be positive')
    if a.fasta.exists() or a.alignment.exists():
        raise FileExistsError('Output exists; choose new FASTA and alignment paths')
    if not a.work_dir.is_dir():
        raise ValueError('MAFFT work directory does not exist: ' + str(a.work_dir))
    params = urllib.parse.urlencode({'db': 'protein', 'id': ','.join(ids), 'rettype': 'fasta', 'retmode': 'text', 'tool': 'path_msa'})
    req = urllib.request.Request(a.ncbi_url + '?' + params, headers={'User-Agent': 'path_msa/1.0'})
    with urllib.request.urlopen(req, timeout=a.timeout) as response:
        sequences = read_fasta(response.read().decode('utf-8'))
    missing = [x for x in ids if x not in sequences or not sequences[x]]
    if missing:
        raise ValueError('NCBI did not return these exact accessions: ' + ', '.join(missing))
    write_fasta(a.fasta, ids, sequences)
    env = os.environ.copy()
    env['TMPDIR'] = str(a.work_dir)
    cmd = [str(a.mafft), '--thread', str(a.threads), '--inputorder', str(a.fasta)]
    print('Running:', ' '.join(cmd), flush=True)
    result = subprocess.run(cmd, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if result.returncode:
        raise RuntimeError('MAFFT failed: ' + result.stderr[-4000:])
    aligned = read_fasta(result.stdout)
    if set(aligned) != set(ids) or len({len(x) for x in aligned.values()}) != 1:
        raise ValueError('MAFFT output does not contain exactly the input accessions with equal lengths')
    for accession in ids:
        if aligned[accession].replace('-', '').upper() != sequences[accession].upper():
            raise ValueError('Aligned sequence does not match NCBI input: ' + accession)
    write_fasta(a.alignment, ids, aligned)
    print('Retrieved', len(ids), 'proteins; alignment length', len(aligned[ids[0]]))
    print('Protein FASTA:', a.fasta)
    print('Alignment:', a.alignment)


if __name__ == '__main__':
    main()
