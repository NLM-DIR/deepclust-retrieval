#!/usr/bin/env python3
"""Plot original search-hit distributions from an explicit external configuration."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def run(cfg):
    source = Path(cfg['input'])
    with source.open() as f:
        rows = list(csv.reader(f, delimiter='\t'))
    columns = cfg['columns']
    scores = np.array([float(r[columns['bitscore']]) for r in rows])
    evalues = np.array([float(r[columns['evalue']]) for r in rows])
    subjects = {r[columns['subject']] for r in rows}
    if not len(rows) or not np.all(np.isfinite(scores)) or not np.all(np.isfinite(evalues)):
        raise ValueError('Empty or nonfinite search-hit data')
    if np.any(evalues <= 0):
        raise ValueError('Logarithmic E-value plotting requires an explicit policy for zero values')
    cutoff = cfg['search_evalue_cutoff']
    if np.any(evalues > cutoff):
        raise ValueError('Input exceeds the configured original-search E-value threshold')
    fig, axes = plt.subplots(1, 2, figsize=tuple(cfg['figure_inches']))
    colors = ('#2374ab', '#a04b76')
    score_counts, score_edges, _ = axes[0].hist(scores, bins=cfg['histogram_bins'], color=colors[0],
                                                edgecolor='white', linewidth=0.5)
    evalue_edges = np.geomspace(10**np.floor(np.log10(evalues.min())), cutoff,
                               cfg['histogram_bins']+1)
    evalue_counts, _, _ = axes[1].hist(evalues, bins=evalue_edges, color=colors[1],
                                      edgecolor='white', linewidth=0.5)
    assert int(score_counts.sum()) == int(evalue_counts.sum()) == len(rows)
    axes[0].set(title='Bit-score distribution', xlabel='Bit score', ylabel='Number of reported alignments')
    axes[1].set(title='E-value distribution', xlabel='E-value (logarithmic scale)',
                ylabel='Number of reported alignments', xscale='log')
    axes[1].set_xticks([10.0**x for x in cfg['evalue_tick_exponents']])
    axes[1].set_xlim(evalue_edges[0], evalue_edges[-1])
    for ax in axes:
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#dfe3e8', linewidth=0.7)
        ax.tick_params(labelsize=10)
    fig.suptitle(cfg['title'], fontsize=15, fontweight='bold', y=0.98)
    fig.text(0.5, 0.885, f'{len(rows):,} local alignments (HSPs) | {len(subjects):,} distinct subjects | '
             f'Original search cutoff: E-value ≤ {cutoff:g}', ha='center', fontsize=10)
    fig.text(0.5, 0.025, 'Original representative-search results; cluster-expanded rows are excluded. '
             'Every reported HSP is counted once.', ha='center', fontsize=9, color='#444444')
    fig.tight_layout(rect=(0, 0.065, 1, 0.86), w_pad=3)
    output = Path(cfg['output_png'])
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=cfg['dpi'], facecolor='white')
    plt.close(fig)
    receipt = dict(input=str(source), input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        output_png=str(output), output_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
        hit_rows=len(rows), distinct_subjects=len(subjects), counting_unit='reported local alignment/HSP',
        bitscore_min=float(scores.min()), bitscore_max=float(scores.max()),
        evalue_min=float(evalues.min()), evalue_max=float(evalues.max()),
        bitscore_histogram_counts=score_counts.astype(int).tolist(), bitscore_histogram_edges=score_edges.tolist(),
        evalue_histogram_counts=evalue_counts.astype(int).tolist(), evalue_histogram_edges=evalue_edges.tolist(),
        matplotlib_version=matplotlib.__version__, numpy_version=np.__version__, config=cfg)
    target = Path(cfg['receipt'])
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({k:receipt[k] for k in ['output_png', 'hit_rows', 'distinct_subjects', 'output_sha256']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    run(json.loads(parser.parse_args().config.read_text()))
