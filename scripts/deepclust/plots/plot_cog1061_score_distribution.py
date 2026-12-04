#!/usr/bin/env python3
"""Plot scores averaged across directions for all distinct protein pairs."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--matrix', type=Path, required=True)
p.add_argument('--proteins', type=int, required=True)
p.add_argument('--selected-min', type=float)
p.add_argument('--selected-max', type=float)
p.add_argument('--bin-width', type=float, required=True)
p.add_argument('--entry-label', default='protein')
p.add_argument('--nodes', type=Path, help='Ordered matrix metadata; required with --query-id')
p.add_argument('--query-id', help='Plot scores for one exact entry ID')
p.add_argument('--output', type=Path, required=True)
a = p.parse_args()
m = np.fromfile(a.matrix, dtype='<u2')
if m.size != a.proteins ** 2:
    raise ValueError('Matrix size does not match protein count')
m = m.reshape(a.proteins, a.proteins)
if bool(a.nodes) != bool(a.query_id):
    raise ValueError('--nodes and --query-id must be supplied together')
if a.query_id:
    nodes = json.loads(a.nodes.read_text())
    ids = [node['id'] for node in nodes]
    if len(ids) != a.proteins or ids.count(a.query_id) != 1:
        raise ValueError('Metadata size mismatch or query ID is not unique')
    query_index = ids.index(a.query_id)
    j = np.arange(a.proteins)
    j = j[j != query_index]
    i = np.full(j.shape, query_index)
else:
    i, j = np.triu_indices(a.proteins, 1)
scores = (m[i, j].astype(np.float32) + m[j, i].astype(np.float32)) / 2
if a.bin_width <= 0:
    raise ValueError('Bin width must be positive')
bins = np.arange(0, np.ceil(scores.max() / a.bin_width) * a.bin_width + a.bin_width, a.bin_width)
counts, edges = np.histogram(scores, bins=bins)
retained = int(np.count_nonzero(scores >= a.selected_min)) if a.selected_min is not None else None
fig, ax = plt.subplots(figsize=(13, 7), constrained_layout=True)
ax.stairs(counts, edges, fill=True, color='#3477a5', alpha=.8)
if a.selected_min is not None:
    ax.axvline(a.selected_min, color='#d25622', linewidth=2.3, linestyle='--', label=f'Selected minimum: {a.selected_min:g} bits')
if a.selected_max is not None:
    ax.axvline(a.selected_max, color='#762c91', linewidth=2.3, linestyle='--', label=f'Selected maximum: {a.selected_max:g} bits')
ax.set_yscale('log')
ax.set_xlabel('Mean of the two directional bit scores (bits)')
ax.set_ylabel(f'Number of {a.entry_label} comparisons per bin (log scale)')
plural_label = a.entry_label[:-1] + 'ies' if a.entry_label.endswith('y') else a.entry_label + 's'
ax.set_title(f'COG1061: {a.query_id} vs other {plural_label}' if a.query_id else f'COG1061: pairwise {a.entry_label} score distribution')
ax.grid(axis='y', alpha=.25, which='both')
if a.selected_min is not None or a.selected_max is not None:
    ax.legend(loc='upper right')
note = f'{len(scores):,} comparisons; self-comparisons excluded\nBin width: {a.bin_width:g} bits'
if retained is not None:
    note += f'; {retained:,} pairs at or above {a.selected_min:g} bits'
ax.text(.01, .02, note, transform=ax.transAxes, fontsize=10, va='bottom', bbox={'facecolor':'white','alpha':.88,'edgecolor':'#ddd'})
fig.savefig(a.output, dpi=180)
print(f'Wrote {a.output}; pairs={len(scores)}; score range={scores.min():g}–{scores.max():g}; retained={retained}')
