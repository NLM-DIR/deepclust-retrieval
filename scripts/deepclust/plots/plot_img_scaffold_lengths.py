#!/usr/bin/env python3
"""Plot saved official full-scaffold lengths using an explicit configuration."""

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np


def run(cfg):
    source = Path(cfg['input'])
    records = json.loads(source.read_text())
    lengths = {}
    for row in records:
        identity = (str(row['taxon']), row['scaffold'])
        length = row['length']
        if isinstance(length, bool) or not isinstance(length, int) or length <= 0:
            raise ValueError('Scaffold lengths must be positive integer nucleotide counts')
        if identity in lengths and lengths[identity] != length:
            raise ValueError('Conflicting lengths for the same taxon/scaffold')
        lengths[identity] = length
    if not lengths:
        raise ValueError('No mapped scaffold lengths')
    values = np.asarray(list(lengths.values()), dtype=np.int64)
    bins = cfg['histogram_bins']
    if not isinstance(bins, int) or bins < 1:
        raise ValueError('histogram_bins must be a positive integer')
    lower, upper = int(values.min()), int(values.max())
    if cfg['length_scale'] not in ('linear', 'log') or cfg['count_scale'] not in ('linear', 'log'):
        raise ValueError('Axis scales must be linear or log')
    make_edges = np.geomspace if cfg['length_scale']=='log' else np.linspace
    edges = make_edges(lower, upper if upper > lower else lower + 1, bins + 1)
    edges[0], edges[-1] = lower, upper if upper > lower else lower + 1
    counts, edges = np.histogram(values, bins=edges)
    if int(counts.sum()) != len(values):
        raise ValueError('Histogram does not account for every unique scaffold')
    stats = dict(unique_scaffolds=len(values), input_rows=len(records),
        total_nucleotides=int(values.sum()), minimum_bp=lower, maximum_bp=upper,
        mean_bp=float(values.mean()),
        percentiles_bp={str(q):float(np.percentile(values, q)) for q in cfg['percentiles']})
    fig, ax = plt.subplots(figsize=cfg['figure_inches'])
    ax.bar(edges[:-1], counts, width=np.diff(edges), align='edge',
           color=cfg['color'], edgecolor='white', linewidth=.35)
    ax.set(xscale=cfg['length_scale'], yscale=cfg['count_scale'], xlim=(edges[0], edges[-1]),
        xlabel='Full scaffold length (bp)' + ('; logarithmic scale' if cfg['length_scale']=='log' else ''),
        ylabel='Distinct scaffolds per length bin' + (' (log scale)' if cfg['count_scale']=='log' else ''))
    if cfg['count_scale']=='log':
        ax.set_ylim(bottom=.8)
    if cfg['length_scale']=='log':
        ax.xaxis.set_major_locator(LogLocator(base=10))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos:f'{x:,.0f}'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos:f'{x:,.0f}'))
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#e0e5eb', linewidth=.7)
    median = float(np.median(values))
    p99 = float(np.percentile(values, 99))
    fig.suptitle(cfg['title'], fontsize=15, fontweight='bold', y=.97)
    fig.text(.5, .91, f'{len(values):,} distinct scaffolds  |  Median: {median:,.0f} bp  |  '
             f'99th percentile: {p99:,.0f} bp', ha='center', fontsize=10)
    bin_unit = 'log(length)' if cfg['length_scale']=='log' else 'length (bp)'
    fig.text(.5, .028, f'Official IMG mapping lengths; one count per taxon/scaffold pair. '
             f'{bins} equal-width bins in {bin_unit}.\n'
             'Includes cached and pending scaffolds; lengths do not imply completed DNA retrieval.',
             ha='center', fontsize=9, color='#444444')
    fig.tight_layout(rect=(0, .09, 1, .88))
    output = Path(cfg['output_png']); output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=cfg['dpi'], facecolor='white'); plt.close(fig)
    receipt = dict(input=str(source), input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        counting_unit='Distinct (taxon, scaffold) pair, deduplicated; full official nucleotide length',
        stats=stats, histogram_counts=counts.tolist(), histogram_edges_bp=edges.tolist(),
        output_png=str(output), output_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
        config=cfg, matplotlib_version=matplotlib.__version__, numpy_version=np.__version__)
    path = Path(cfg['receipt']); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(stats, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    args = parser.parse_args()
    run(json.loads(args.config.read_text()))
