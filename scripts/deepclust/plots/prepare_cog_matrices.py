#!/usr/bin/env python3
"""Build complete score and significance matrices from all-vs-all MMseqs2 output."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from Bio import SeqIO


def create_matrices(nodes, fasta_path, hit_path):
    ids = [n['id'] for n in nodes]
    if len(ids) < 2 or len(set(ids)) != len(ids):
        raise ValueError('At least two unique node IDs are required')
    index = {v: i for i, v in enumerate(ids)}
    fasta_ids = [r.id for r in SeqIO.parse(str(fasta_path), 'fasta')]
    if len(fasta_ids) != len(set(fasta_ids)) or set(fasta_ids) != set(ids):
        raise ValueError('FASTA and metadata must contain the same unique IDs')
    n = len(ids)
    scores = np.full((n, n), 65535, dtype='<u2')
    significance = np.full((n, n), np.nan, dtype='<f4')
    with open(hit_path) as f:
        for line_number, line in enumerate(f, 1):
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 4:
                raise ValueError(f'Expected query,target,evalue,bits on line {line_number}')
            if fields[0] not in index or fields[1] not in index:
                raise ValueError(f'Unexpected accession on line {line_number}')
            i, j = index[fields[0]], index[fields[1]]
            evalue, bits = float(fields[2]), float(fields[3])
            if evalue < 0 or not math.isfinite(evalue) or not math.isfinite(bits) or not bits.is_integer() or not 0 <= bits < 65535:
                raise ValueError(f'Invalid E-value or integer bit score on line {line_number}')
            if scores[i, j] != 65535:
                raise ValueError(f'Duplicate directional match on line {line_number}')
            scores[i, j] = int(bits)
            significance[i, j] = math.inf if evalue == 0 else -math.log10(evalue)
    missing_count = int(np.count_nonzero(scores == 65535))
    if missing_count:
        examples = []
        for i, row in enumerate(scores):
            examples.extend((ids[i], ids[j]) for j in np.flatnonzero(row == 65535)[:5-len(examples)])
            if len(examples) == 5:
                break
        raise ValueError(f'Missing {missing_count} directional pairs; examples: {examples}')
    if np.any(np.diag(scores) == 0):
        raise ValueError('A protein has a zero self-score')
    i, j = np.triu_indices(n, 1)
    pairs = np.minimum(significance[i, j], significance[j, i]).astype('<f4')
    return scores, pairs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('nodes', 'fasta', 'hits', 'scores', 'significance'):
        p.add_argument('--'+name, type=Path, required=True)
    a = p.parse_args()
    for path in (a.scores, a.significance):
        if path.exists():
            raise FileExistsError(path)
    nodes = json.loads(a.nodes.read_text())
    scores, pairs = create_matrices(nodes, a.fasta, a.hits)
    with a.scores.open('xb') as f:
        scores.tofile(f)
    with a.significance.open('xb') as f:
        pairs.tofile(f)
    print(f'{len(nodes)} proteins; {scores.size} directed scores; {len(pairs)} symmetric significance values')


if __name__ == '__main__':
    main()
