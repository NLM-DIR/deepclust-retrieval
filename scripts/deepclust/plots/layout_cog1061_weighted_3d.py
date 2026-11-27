#!/usr/bin/env python3
"""Fit a three-dimensional weighted stress layout from pair distances."""
import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse.linalg import eigsh

p = argparse.ArgumentParser(description=__doc__)
for name in ('distances', 'proteins', 'initial-layout', 'output', 'summary'):
    p.add_argument('--' + name, type=Path, required=True)
p.add_argument('--weight-power', type=float, required=True)
p.add_argument('--gradient-tolerance', type=float, required=True)
a = p.parse_args()
if a.weight_power < 0:
    raise ValueError('Weight power must be nonnegative')
if a.gradient_tolerance <= 0:
    raise ValueError('Gradient tolerance must be positive')
if a.output.exists() or a.summary.exists():
    raise FileExistsError('Layout or summary output exists')
nodes = json.loads(a.proteins.read_text())
n = len(nodes)
with a.initial_layout.open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
if [r['protein_id'] for r in rows] != [node['id'] for node in nodes]:
    raise ValueError('Initial layout protein order differs from metadata')
xy = np.array([[float(r['x']), float(r['y'])] for r in rows])
has_z = bool(rows and 'z' in rows[0])
mat = np.memmap(a.distances, dtype='<f4', mode='r', shape=(n, n))
if not np.isfinite(mat).all() or np.any(mat < 0):
    raise ValueError('Distance matrix contains invalid values')
start = time.monotonic()
if has_z:
    x = np.column_stack((xy, np.array([float(r['z']) for r in rows])))
    init_description = 'provided 3-D coordinates'
else:
    # A classical-MDS third coordinate breaks planar symmetry without random jitter.
    squared = np.asarray(mat, dtype=np.float64) ** 2
    centered = -.5 * (squared - squared.mean(axis=0)[None, :] - squared.mean(axis=1)[:, None] + squared.mean())
    v0 = np.sin(np.arange(n, dtype=np.float64) + 1)
    values, vectors = eigsh(centered, k=3, which='LA', v0=v0)
    z = vectors[:, 0] * np.sqrt(max(values[0], 0))
    if not np.any(z):
        raise ValueError('No positive third MDS eigenvalue; cannot initialize 3-D layout')
    del squared, centered, vectors
    x = np.column_stack((xy, z))
    init_description = 'provided 2-D layout and deterministic third classical-MDS coordinate'

i, j = np.triu_indices(n, 1)
target = mat[i, j].astype(np.float64)
weight = 1 / (1 + target) ** a.weight_power
weight_sum = float(weight.sum())
r = np.linalg.norm(x[i] - x[j], axis=1)
x *= np.dot(weight * r, target) / np.dot(weight * r, r)
x -= x.mean(axis=0)
evals = 0
iterations = 0

def objective(z):
    global evals
    xyz = z.reshape(n, 3)
    delta = xyz[i] - xyz[j]
    dist = np.sqrt(np.einsum('ij,ij->i', delta, delta))
    residual = dist - target
    loss = float(np.dot(weight, residual * residual) / weight_sum)
    factor = (2 / weight_sum) * weight * residual / np.maximum(dist, 1e-12)
    grad = np.column_stack([np.bincount(i, weights=factor * delta[:, dim], minlength=n) - np.bincount(j, weights=factor * delta[:, dim], minlength=n) for dim in range(3)])
    evals += 1
    return loss, grad.ravel()

def progress(_):
    global iterations
    iterations += 1
    if iterations % 10 == 0:
        print('iterations', iterations, 'evaluations', evals, 'seconds', round(time.monotonic() - start, 1), flush=True)

initial, _ = objective(x.ravel())
print('proteins', n, 'pairs', len(i), 'initial weighted stress', initial, flush=True)
result = minimize(objective, x.ravel(), method='L-BFGS-B', jac=True, callback=progress, options={'gtol': a.gradient_tolerance})
xyz = result.x.reshape(n, 3)
xyz -= xyz.mean(axis=0)
fitted = np.linalg.norm(xyz[i] - xyz[j], axis=1)
close = target <= .2
summary = {'method':('equal-weight 3-D all-pair stress, scipy L-BFGS-B' if a.weight_power == 0 else 'weighted 3-D all-pair stress, scipy L-BFGS-B'),'weight':'1/(1+target_distance)^power','weight_power':a.weight_power,'gradient_tolerance':a.gradient_tolerance,'proteins':n,'all_pairs':len(i),'initialization':init_description,'initial_weighted_mean_squared_stress':initial,'final_weighted_mean_squared_stress':float(result.fun),'pair_distance_pearson':float(np.corrcoef(target,fitted)[0,1]),'all_pair_rmse':float(np.sqrt(np.mean((fitted-target)**2))),'close_pair_rmse':float(np.sqrt(np.mean((fitted[close]-target[close])**2))),'close_pair_target_max':.2,'close_pairs':int(close.sum()),'close_pairs_fitted_distance_over_1':int(np.sum(close&(fitted>1))),'iterations':int(result.nit),'evaluations':int(result.nfev),'converged':bool(result.success),'termination':str(result.message),'seconds':round(time.monotonic()-start,1)}
with a.output.open('x',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['protein_id','x','y','z']);w.writerows((node['id'],*(format(float(v),'.9g') for v in row)) for node,row in zip(nodes,xyz))
a.summary.write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2),flush=True)
