#!/usr/bin/env python3
"""Fit 2-D score distances with weighted weak-pair lower bounds."""
import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

p = argparse.ArgumentParser(description=__doc__)
for name in ('scores', 'distances', 'proteins', 'initial-layout', 'output', 'summary'):
    p.add_argument('--' + name, type=Path, required=True)
p.add_argument('--minimum-score', type=float, required=True)
p.add_argument('--weight-power', type=float, required=True)
p.add_argument('--gradient-tolerance', type=float, required=True)
a = p.parse_args()
if a.weight_power < 0 or a.gradient_tolerance <= 0:
    raise ValueError('Weight power must be nonnegative and gradient tolerance positive')
if a.output.exists() or a.summary.exists():
    raise FileExistsError('Output exists')
nodes = json.loads(a.proteins.read_text())
n = len(nodes)
with a.initial_layout.open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
if [r['protein_id'] for r in rows] != [node['id'] for node in nodes]:
    raise ValueError('Initial layout protein order differs from metadata')
x = np.array([[float(r['x']), float(r['y'])] for r in rows])
x -= x.mean(axis=0)
i, j = np.triu_indices(n, 1)
scores = np.memmap(a.scores, dtype='<u2', mode='r', shape=(n, n))
average = (scores[i, j].astype(np.float32) + scores[j, i].astype(np.float32)) / 2
direct = average >= a.minimum_score
matrix = np.memmap(a.distances, dtype='<f4', mode='r', shape=(n, n))
target = matrix[i, j].astype(np.float64)
if not np.isfinite(target).all() or np.any(target < 0):
    raise ValueError('Invalid target distance')
weight = 1 / (1 + target) ** a.weight_power
weight_sum = float(weight.sum())
start = time.monotonic()
evals = 0
iterations = 0


def objective(z):
    global evals
    xy = z.reshape(n, 2)
    delta = xy[i] - xy[j]
    distance = np.sqrt(np.einsum('ij,ij->i', delta, delta))
    residual = distance - target
    residual[~direct] = np.minimum(residual[~direct], 0)
    loss = float(np.dot(weight, residual * residual) / weight_sum)
    factor = (2 / weight_sum) * weight * residual / np.maximum(distance, 1e-12)
    gradient = np.column_stack([np.bincount(i, weights=factor * delta[:, k], minlength=n) - np.bincount(j, weights=factor * delta[:, k], minlength=n) for k in range(2)])
    evals += 1
    return loss, gradient.ravel()


def progress(_):
    global iterations
    iterations += 1
    if iterations % 10 == 0:
        print('iterations', iterations, 'evaluations', evals, 'seconds', round(time.monotonic() - start, 1), flush=True)


initial, _ = objective(x.ravel())
print('proteins', n, 'direct pairs', int(direct.sum()), 'lower-bound pairs', int((~direct).sum()), 'initial weighted loss', initial, flush=True)
result = minimize(objective, x.ravel(), method='L-BFGS-B', jac=True, callback=progress, options={'gtol':a.gradient_tolerance})
xy = result.x.reshape(n, 2)
xy -= xy.mean(axis=0)
fitted = np.linalg.norm(xy[i] - xy[j], axis=1)
shortfall = np.maximum(target[~direct] - fitted[~direct], 0)
summary = {'method':'weighted 2-D direct-distance and lower-bound stress, scipy L-BFGS-B','weight':'1/(1+target_distance)^power','weight_power':a.weight_power,'proteins':n,'all_pairs':len(i),'direct_pairs':int(direct.sum()),'lower_bound_pairs':int((~direct).sum()),'minimum_score':a.minimum_score,'lower_bound':'shortest-path distance through retained score links','gradient_tolerance':a.gradient_tolerance,'initial_weighted_mean_squared_penalty':initial,'final_weighted_mean_squared_penalty':float(result.fun),'direct_pair_rmse':float(np.sqrt(np.mean((fitted[direct]-target[direct])**2))),'lower_bound_violation_fraction':float(np.mean(shortfall>0)),'lower_bound_violation_rmse':float(np.sqrt(np.mean(shortfall**2))),'ordinary_all_pair_rmse':float(np.sqrt(np.mean((fitted-target)**2))),'pair_distance_pearson':float(np.corrcoef(target,fitted)[0,1]),'iterations':int(result.nit),'evaluations':int(result.nfev),'converged':bool(result.success),'termination':str(result.message),'seconds':round(time.monotonic()-start,1)}
with a.output.open('x',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['protein_id','x','y']);w.writerows((node['id'],*(format(float(v),'.9g') for v in row)) for node,row in zip(nodes,xy))
a.summary.write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2),flush=True)
