#!/usr/bin/env python3
"""Fit the requested declining histogram tails from saved counts; no DB queries."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np


def run(config):
    results = []
    for source in config['receipts']:
        path = Path(source)
        raw = path.read_bytes()
        receipt = json.loads(raw)
        assert receipt['stage'] == 'complete'
        cfg = receipt['config']
        counts = np.asarray(receipt['histogram_counts'], dtype=np.int64)
        edges = np.asarray(receipt['histogram_edges_bp'], dtype=float)
        assert len(edges) == len(counts) + 1 and np.all(np.diff(edges) > 0)
        assert np.all(counts >= 0) and int(counts.sum()) == receipt['plotted_links']
        centers = np.sqrt(edges[:-1] * edges[1:])
        peak = int(np.argmax(counts))
        selected = (np.arange(len(counts)) >= peak) & (counts > 0)
        x, y = np.log10(centers[selected]), np.log10(counts[selected])
        assert len(x) >= 3
        slope, intercept = np.polyfit(x, y, 1)
        prediction = intercept + slope * x
        residual_ss = float(np.sum((y - prediction) ** 2))
        total_ss = float(np.sum((y - np.mean(y)) ** 2))
        assert total_ss > 0
        r_squared = 1 - residual_ss / total_ss
        fit = dict(model=cfg['model'], slope=float(slope), intercept=float(intercept),
                   r_squared=float(r_squared), fitted_bins=int(selected.sum()),
                   excluded_zero_bins=int(((np.arange(len(counts)) >= peak) & (counts == 0)).sum()),
                   peak_bin_1_based=peak + 1, peak_bin_interval_bp=edges[peak:peak + 2].tolist(),
                   geometric_center_range_bp=[float(centers[selected][0]), float(centers[selected][-1])],
                   method='Unweighted ordinary least squares: log10(link count per bin) = intercept + slope * log10(scaffold length in bp); geometric bin centers; all nonempty bins from first maximum-count bin onward',
                   scope='Descriptive regression of logarithmic-bin counts, not a fitted probability density or a power-law goodness-of-fit test',
                   source_receipt=str(path), source_receipt_sha256=hashlib.sha256(raw).hexdigest())
        fig, ax = plt.subplots(figsize=cfg['figure_inches'])
        ax.bar(edges[:-1], counts, width=np.diff(edges), align='edge',
               color=cfg['color'], edgecolor='white', linewidth=.35)
        ax.plot(centers[selected], 10 ** prediction, color=config['line_color'],
                linewidth=config['line_width'], label='Declining-tail regression')
        ax.set(xscale='log', yscale='log', xlim=(edges[0], edges[-1]),
               ylim=(.8, max(float(counts.max()), float(np.max(10 ** prediction))) * 1.5),
               xlabel='Full scaffold length (bp; log scale)',
               ylabel='Protein–scaffold links per length bin (log scale)')
        ax.xaxis.set_major_locator(LogLocator(base=10))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, pos: f'{v:,.0f}'))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, pos: f'{v:,.0f}'))
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#e0e5eb', linewidth=.7)
        annotation = (f'log₁₀(N) = {intercept:.3f} {slope:+.3f} log₁₀(L)\n'
                      f'R² = {r_squared:.4f}  |  {int(selected.sum())} fitted bins\n'
                      f'L: {centers[selected][0]:,.0f}–{centers[selected][-1]:,.0f} bp')
        ax.text(.98, .97, annotation, transform=ax.transAxes, ha='right', va='top',
                fontsize=10, linespacing=1.5,
                bbox=dict(boxstyle='round,pad=.6', facecolor='white', edgecolor='#d3dbe4', alpha=.96))
        ax.legend(loc='lower left', framealpha=.95, fontsize=9)
        fig.suptitle(cfg['title'], fontsize=15, fontweight='bold', y=.97)
        fig.text(.5, .91,
                 f"{receipt['proteins_with_valid_lengths']:,} of {receipt['selected_proteins']:,} selected proteins mapped  |  "
                 f"{receipt['plotted_links']:,} protein–scaffold links", ha='center', fontsize=11)
        pct = receipt['stats']['percentiles_bp']
        fig.text(.5, .87, f"Median: {pct['50']:,.1f} bp  |  99th percentile: {pct['99']:,.0f} bp",
                 ha='center', fontsize=10, color='#444444')
        fig.text(.5, .026,
                 f"MGnify {cfg['metadata_release']}; {len(counts)} logarithmic length bins; one count per protein–scaffold link.\n"
                 'Fit: unweighted OLS on nonempty bins from the peak onward. N = links per bin; L = length (bp).\n'
                 'Full-scaffold metadata lengths; neither DNA-download completion nor a formal power-law test.',
                 ha='center', fontsize=9, color='#444444')
        fig.tight_layout(rect=(0, .12, 1, .84))
        output = Path(cfg['output_png'])
        fig.savefig(output, dpi=cfg['dpi'], facecolor='white')
        plt.close(fig)
        fit.update(output_png=str(output), png_sha256=hashlib.sha256(output.read_bytes()).hexdigest())
        results.append(fit)
    result = dict(config=config, regressions=results, database_queries=0)
    Path(config['output_receipt']).write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    run(json.loads(parser.parse_args().config.read_text()))
