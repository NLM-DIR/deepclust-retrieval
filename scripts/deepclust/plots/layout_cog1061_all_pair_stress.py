#!/usr/bin/env python3
"""Fit a 2-D stress layout using direct and shortest-path score distances."""
import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

p = argparse.ArgumentParser(description=__doc__)
for name in ('scores', 'proteins', 'initial-layout', 'distance-matrix', 'output', 'summary'):
    p.add_argument('--' + name, type=Path, required=True)
p.add_argument('--minimum-score', type=float, required=True)
p.add_argument('--sources-per-batch', type=int, required=True)
a = p.parse_args()
if any(q.exists() for q in (a.distance_matrix, a.output, a.summary)):
    raise FileExistsError('Distance matrix or layout output already exists')
if a.sources_per_batch < 1:
    raise ValueError('Sources per batch must be positive')
nodes = json.loads(a.proteins.read_text())
n = len(nodes)
with a.initial_layout.open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
if [r['protein_id'] for r in rows] != [node['id'] for node in nodes]:
    raise ValueError('Initial layout protein order differs from metadata')
x = np.array([[float(r['x']), float(r['y'])] for r in rows])
m = np.memmap(a.scores, dtype='<u2', mode='r', shape=(n, n))
i, j = np.triu_indices(n, 1)
scores = (m[i, j].astype(np.float64) + m[j, i].astype(np.float64)) / 2
max_score = float(scores.max())
if max_score <= a.minimum_score:
    raise ValueError('Maximum nonself score must exceed minimum score')
retained = scores >= a.minimum_score
si, sj = i[retained], j[retained]
weights = 1 - np.log1p(scores[retained] - a.minimum_score) / np.log1p(max_score - a.minimum_score)
graph = csr_matrix((np.concatenate((weights, weights)), (np.concatenate((si, sj)), np.concatenate((sj, si)))), shape=(n, n))
start = time.monotonic()
print('proteins', n, 'retained_links', len(si), 'max_nonself_score', max_score, flush=True)
distances = np.memmap(a.distance_matrix, dtype='<f4', mode='w+', shape=(n, n))
for first in range(0, n, a.sources_per_batch):
    last = min(n, first + a.sources_per_batch)
    sources = np.arange(first, last)
    paths = dijkstra(graph, directed=False, indices=sources)
    if not np.isfinite(paths).all():
        raise ValueError('Retained graph is disconnected')
    for k, source in enumerate(sources):
        averages = (m[source, :].astype(np.float64) + m[:, source].astype(np.float64)) / 2
        direct = averages >= a.minimum_score
        paths[k, direct] = 1 - np.log1p(averages[direct] - a.minimum_score) / np.log1p(max_score - a.minimum_score)
        paths[k, source] = 0
    distances[first:last] = paths
    print('distance rows', last, '/', n, 'seconds', round(time.monotonic() - start, 1), flush=True)
distances.flush()
target = distances[i, j].astype(np.float64)
r = np.sqrt(np.sum((x[i] - x[j]) ** 2, axis=1))
x *= np.dot(r, target) / np.dot(r, r)
x -= x.mean(axis=0)
evals = 0
iterations = 0


def objective(z):
    global evals
    xy = z.reshape(n, 2)
    delta = xy[i] - xy[j]
    distance = np.sqrt(np.einsum('ij,ij->i', delta, delta))
    residual = distance - target
    loss = float(np.mean(residual * residual))
    weight = (2 / len(i)) * residual / np.maximum(distance, 1e-12)
    gx = np.bincount(i, weights=weight * delta[:, 0], minlength=n) - np.bincount(j, weights=weight * delta[:, 0], minlength=n)
    gy = np.bincount(i, weights=weight * delta[:, 1], minlength=n) - np.bincount(j, weights=weight * delta[:, 1], minlength=n)
    evals += 1
    return loss, np.column_stack((gx, gy)).ravel()


def progress(_):
    global iterations
    iterations += 1
    if iterations % 10 == 0:
        print('layout iterations', iterations, 'evaluations', evals, 'seconds', round(time.monotonic() - start, 1), flush=True)


initial, _ = objective(x.ravel())
print('initial mean squared stress', initial, flush=True)
result = minimize(objective, x.ravel(), method='L-BFGS-B', jac=True, callback=progress)
xy = result.x.reshape(n, 2)
xy -= xy.mean(axis=0)
fitted = np.sqrt(np.sum((xy[i] - xy[j]) ** 2, axis=1))
summary = {'method': 'unweighted all-pair stress, scipy L-BFGS-B', 'proteins': n, 'all_pairs': len(i), 'direct_links': len(si), 'inferred_pairs': len(i) - len(si), 'min_score': a.minimum_score, 'max_observed_nonself_score': max_score, 'distance': 'direct logarithmic score distance for retained links; shortest-path sum on retained links for other pairs', 'initialization': 'provided initial coordinates scaled to minimize stress', 'initial_mean_squared_stress': initial, 'final_mean_squared_stress': float(result.fun), 'pair_distance_pearson': float(np.corrcoef(target, fitted)[0, 1]), 'iterations': int(result.nit), 'evaluations': int(result.nfev), 'converged': bool(result.success), 'termination': str(result.message), 'seconds': round(time.monotonic() - start, 1)}
with a.output.open('x', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['protein_id', 'x', 'y'])
    w.writerows((node['id'], format(float(v[0]), '.9g'), format(float(v[1]), '.9g')) for node, v in zip(nodes, xy))
a.summary.write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2), flush=True)
