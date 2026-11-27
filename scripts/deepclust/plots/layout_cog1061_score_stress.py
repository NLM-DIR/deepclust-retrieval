#!/usr/bin/env python3
"""Fit a two-dimensional unweighted stress layout to protein-pair score distances."""
import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

p = argparse.ArgumentParser(description=__doc__)
for name in ('scores', 'proteins', 'initial-layout', 'output', 'summary'):
    p.add_argument('--' + name, type=Path, required=True)
p.add_argument('--minimum-score', type=float, required=True)
a = p.parse_args()
if a.output.exists() or a.summary.exists():
    raise FileExistsError('Layout or summary output exists')
nodes = json.loads(a.proteins.read_text())
n = len(nodes)
m = np.memmap(a.scores, dtype='<u2', mode='r', shape=(n, n))
i, j = np.triu_indices(n, 1)
scores = (m[i, j].astype(np.float64) + m[j, i].astype(np.float64)) / 2
max_score = float(scores.max())
if max_score <= a.minimum_score:
    raise ValueError('Maximum score must exceed minimum score')
keep = scores >= a.minimum_score
i, j, scores = i[keep], j[keep], scores[keep]
target = 1 - np.log1p(scores - a.minimum_score) / np.log1p(max_score - a.minimum_score)
with a.initial_layout.open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
if [r['protein_id'] for r in rows] != [node['id'] for node in nodes]:
    raise ValueError('Initial layout protein order differs from metadata')
x = np.array([[float(r['x']), float(r['y'])] for r in rows])
v = x[i] - x[j]
r = np.sqrt(np.einsum('ij,ij->i', v, v))
x *= np.dot(r, target) / np.dot(r, r)
x -= x.mean(axis=0)
start = time.monotonic()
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
        print('iterations', iterations, 'evaluations', evals, 'seconds', round(time.monotonic() - start, 1), flush=True)


initial, _ = objective(x.ravel())
result = minimize(objective, x.ravel(), method='L-BFGS-B', jac=True, callback=progress)
xy = result.x.reshape(n, 2)
xy -= xy.mean(axis=0)
d = np.sqrt(np.sum((xy[i] - xy[j]) ** 2, axis=1))
summary = {'method': 'unweighted direct-link stress, scipy L-BFGS-B', 'proteins': n, 'edges': len(i), 'min_score': a.minimum_score, 'max_observed_nonself_score': max_score, 'distance': '1 - log1p(score - minimum) / log1p(maximum - minimum)', 'initialization': 'provided initial coordinates scaled to minimize stress', 'initial_mean_squared_stress': initial, 'final_mean_squared_stress': float(result.fun), 'link_distance_pearson': float(np.corrcoef(target, d)[0, 1]), 'iterations': int(result.nit), 'evaluations': int(result.nfev), 'converged': bool(result.success), 'termination': str(result.message), 'seconds': round(time.monotonic() - start, 1)}
with a.output.open('x', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['protein_id', 'x', 'y'])
    w.writerows((node['id'], format(float(v[0]), '.9g'), format(float(v[1]), '.9g')) for node, v in zip(nodes, xy))
a.summary.write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
