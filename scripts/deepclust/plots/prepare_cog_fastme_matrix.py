#!/usr/bin/env python3
"""Prepare the COG score-derived PHYLIP distance matrix used by FastME."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra


def score_distances(scores, minimum, maximum):
    if not np.isfinite(minimum) or not np.isfinite(maximum) or maximum <= minimum:
        raise ValueError('Maximum score must be finite and greater than minimum')
    if scores.ndim != 2 or scores.shape[0] != scores.shape[1] or scores.shape[0] < 2:
        raise ValueError('Score matrix must be square with at least two proteins')
    mean = (scores.astype(np.float64) + scores.T.astype(np.float64)) / 2
    np.fill_diagonal(mean, -np.inf)
    rows, cols = np.nonzero(mean >= minimum)
    weights = 1 - np.log1p(np.minimum(mean[rows, cols], maximum)-minimum) / np.log1p(maximum-minimum)
    graph = csr_matrix((weights, (rows, cols)), shape=mean.shape)
    distances = dijkstra(graph, directed=False)
    if not np.isfinite(distances).all():
        raise ValueError('Score threshold yields a disconnected graph; choose another threshold')
    distances[rows, cols] = weights
    np.fill_diagonal(distances, 0)
    if not np.allclose(distances, distances.T, atol=1e-9):
        raise ValueError('Computed distances are asymmetric')
    return distances


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('nodes','scores','output'):
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--score-min',type=float,required=True)
    p.add_argument('--score-max',type=float,required=True)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    nodes=json.loads(a.nodes.read_text());ids=[n['id'] for n in nodes];n=len(ids)
    if len(set(ids))!=n or any(not x or any(c.isspace() or c in '():,;[]' for c in x) for x in ids):
        raise ValueError('Node IDs must be unique and contain no whitespace or Newick punctuation')
    raw=np.fromfile(a.scores,dtype='<u2')
    if raw.size!=n*n:raise ValueError('Score matrix size does not match node count')
    distances=score_distances(raw.reshape((n,n)),a.score_min,a.score_max)
    with a.output.open('x') as f:
        f.write(str(n)+'\n')
        for name,row in zip(ids,distances):
            f.write(name+' '+' '.join(format(float(x),'.9f') for x in row)+'\n')
    print(f'Wrote {n} × {n} FastME distances to {a.output}')


if __name__ == '__main__':
    main()
