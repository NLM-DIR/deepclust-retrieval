#!/usr/bin/env python3
"""Fit a 2-D layout with extra weight on smaller pair distances."""
import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

p = argparse.ArgumentParser(description=__doc__)
for name in ('distances', 'proteins', 'initial-layout', 'output', 'summary'):
    p.add_argument('--' + name, type=Path, required=True)
p.add_argument('--weight-power', type=float, required=True)
a = p.parse_args()
if a.weight_power <= 0:
    raise ValueError('Weight power must be positive')
if a.output.exists() or a.summary.exists():
    raise FileExistsError('Layout or summary output exists')
nodes = json.loads(a.proteins.read_text())
n = len(nodes)
with a.initial_layout.open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
if [r['protein_id'] for r in rows] != [node['id'] for node in nodes]:
    raise ValueError('Initial layout protein order differs from metadata')
x = np.array([[float(r['x']), float(r['y'])] for r in rows])
i, j = np.triu_indices(n, 1)
mat = np.memmap(a.distances, dtype='<f4', mode='r', shape=(n, n))
target = mat[i, j].astype(np.float64)
if not np.isfinite(target).all() or np.any(target < 0):
    raise ValueError('Distance matrix contains invalid values')
# One target-distance unit is the distance at the 37-bit graph threshold.
weight = 1 / (1 + target) ** a.weight_power
weight_sum = float(weight.sum())
r = np.sqrt(np.sum((x[i] - x[j]) ** 2, axis=1))
x *= np.dot(weight * r, target) / np.dot(weight * r, r)
x -= x.mean(axis=0)
start = time.monotonic()
evals = 0
iterations = 0


def objective(z):
    global evals
    xy = z.reshape(n, 2)
    delta = xy[i] - xy[j]
    dist = np.sqrt(np.einsum('ij,ij->i', delta, delta))
    residual = dist - target
    loss = float(np.dot(weight, residual * residual) / weight_sum)
    scale = (2 / weight_sum) * weight * residual / np.maximum(dist, 1e-12)
    gx = np.bincount(i, weights=scale * delta[:, 0], minlength=n) - np.bincount(j, weights=scale * delta[:, 0], minlength=n)
    gy = np.bincount(i, weights=scale * delta[:, 1], minlength=n) - np.bincount(j, weights=scale * delta[:, 1], minlength=n)
    evals += 1
    return loss, np.column_stack((gx, gy)).ravel()


def progress(_):
    global iterations
    iterations += 1
    if iterations % 10 == 0:
        print('iterations', iterations, 'evaluations', evals, 'seconds', round(time.monotonic() - start, 1), flush=True)


initial, _ = objective(x.ravel())
print('proteins', n, 'pairs', len(i), 'initial weighted stress', initial, flush=True)
result = minimize(objective, x.ravel(), method='L-BFGS-B', jac=True, callback=progress)
xy = result.x.reshape(n, 2)
xy -= xy.mean(axis=0)
fitted = np.sqrt(np.sum((xy[i] - xy[j]) ** 2, axis=1))
strong = target <= 0.2
summary = {'method': 'weighted all-pair stress, scipy L-BFGS-B', 'weight': '1/(1+target_distance)^power', 'weight_power': a.weight_power, 'proteins': n, 'all_pairs': len(i), 'initial_weighted_mean_squared_stress': initial, 'final_weighted_mean_squared_stress': float(result.fun), 'pair_distance_pearson': float(np.corrcoef(target, fitted)[0, 1]), 'all_pair_rmse': float(np.sqrt(np.mean((fitted - target) ** 2))), 'close_pair_rmse': float(np.sqrt(np.mean((fitted[strong] - target[strong]) ** 2))), 'close_pair_target_max': 0.2, 'close_pairs': int(strong.sum()), 'close_pairs_fitted_distance_over_1': int(np.sum(strong & (fitted > 1))), 'iterations': int(result.nit), 'evaluations': int(result.nfev), 'converged': bool(result.success), 'termination': str(result.message), 'seconds': round(time.monotonic() - start, 1)}
with a.output.open('x', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['protein_id', 'x', 'y'])
    w.writerows((node['id'], format(float(v[0]), '.9g'), format(float(v[1]), '.9g')) for node, v in zip(nodes, xy))
a.summary.write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2), flush=True)
