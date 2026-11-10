#!/usr/bin/env python3
"""Plot score-sorted and E-value-sorted local alignments on a query protein."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
import numpy as np


def run(cfg):
    source = Path(cfg['input'])
    with source.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t', fieldnames=cfg['columns']))
    query = Path(cfg['query_fasta']).read_text().splitlines()
    if sum(line.startswith('>') for line in query) != 1:
        raise ValueError('Pileup requires one query sequence')
    query_id = query[0][1:].split()[0]
    query_length = len(''.join(line.strip() for line in query if not line.startswith('>')))
    for r in rows:
        r['qstart'], r['qend'] = int(r['qstart']), int(r['qend'])
        r['bitscore'], r['evalue'] = float(r['bitscore']), float(r['evalue'])
        if r['qseqid'] != query_id or not 1 <= r['qstart'] <= r['qend'] <= query_length:
            raise ValueError('Query identity/coordinates do not match FASTA')
        if not np.isfinite(r['bitscore']) or not np.isfinite(r['evalue']) or r['evalue'] <= 0:
            raise ValueError('Nonfinite values or zero E-values require an explicit plotting policy')
    if not rows:
        raise ValueError('No alignment records')
    receipts = []
    for metric in ('bitscore', 'evalue'):
        values = np.array([r[metric] for r in rows])
        color_values = values if metric == 'bitscore' else -np.log10(values)
        norm = Normalize(vmin=color_values.min(), vmax=color_values.max())
        cmap = cfg['score_colormap'] if metric == 'bitscore' else cfg['evalue_colormap']
        color_count = matplotlib.colormaps[cmap].N
        # Match the existing colormap's actual lookup-table index. Within the
        # same displayed color, order by location rather than tiny score changes.
        colored = [dict(r, color_band=min(color_count-1, int(float(norm(value))*color_count)))
                   for r, value in zip(rows, color_values)]
        ordered = sorted(colored, key=lambda r: (-r['color_band'], r['qstart'], r['qend'], r['sseqid']))
        assert [(-r['color_band'], r['qstart'], r['qend'], r['sseqid']) for r in ordered] == sorted(
            (-r['color_band'], r['qstart'], r['qend'], r['sseqid']) for r in colored)
        values = np.array([r[metric] for r in ordered])
        color_values = values if metric == 'bitscore' else -np.log10(values)
        fig, ax = plt.subplots(figsize=tuple(cfg['figure_inches']))
        fig.subplots_adjust(left=0.095, right=0.88, bottom=0.075, top=0.88)
        segments = [[(r['qstart']-0.5, i), (r['qend']+0.5, i)]
                    for i, r in enumerate(ordered, 1)]
        # One alignment per row, with separate colors even when coordinates overlap.
        collection = LineCollection(segments, cmap=cmap, norm=norm,
                                    linewidths=cfg['row_linewidth_points'], antialiased=False)
        collection.set_capstyle('butt')
        collection.set_array(color_values)
        ax.add_collection(collection)
        ax.set(xlim=(0.5, query_length+0.5), ylim=(len(rows)+0.5, 0.5),
               xlabel=f'Query position (amino acids; {query_length} aa total)',
               ylabel='Alignment rank — color first, then query start')
        interior = [i for i in range(cfg['query_tick_interval'], query_length, cfg['query_tick_interval'])
                    if query_length-i >= cfg['query_tick_interval']/3]
        ax.set_xticks([1]+interior+[query_length])
        ax.set_yticks([1]+list(range(cfg['rank_tick_interval'], len(rows), cfg['rank_tick_interval']))+[len(rows)])
        ax.tick_params(labelsize=10)
        ax.set_axisbelow(True)
        ax.grid(axis='x', color='#e5e7eb', linewidth=0.6)
        ax.spines[['top', 'right']].set_visible(False)
        label = 'bit score' if metric == 'bitscore' else 'E-value'
        fig.suptitle(f'{cfg["query_label"]}: {label} color, then query start',
                     fontsize=15, fontweight='bold', y=0.97)
        fig.text(0.5, 0.925, f'{len(rows):,} reported alignments | '
                 f'{len({r["sseqid"] for r in rows}):,} distinct representative subjects | '
                 'Yellow = strongest; purple = weakest', ha='center', fontsize=10)
        cax = fig.add_axes([0.905, 0.20, 0.018, 0.58])
        bar = fig.colorbar(collection, cax=cax)
        if metric == 'bitscore':
            bar.set_label('Bit score (larger = stronger)', fontsize=10)
        else:
            ticks = [10.0**v for v in cfg['evalue_tick_exponents']
                     if values.min() <= 10.0**v <= values.max()]
            ticks = [values.max()]+ticks+[values.min()]
            bar.set_ticks([-np.log10(v) for v in ticks])
            bar.set_ticklabels([f'{v:.2g}' for v in ticks])
            bar.set_label('E-value (log scale; smaller = stronger)', fontsize=10)
        fig.text(0.5, 0.022, 'Each row is one original DIAMOND HSP; horizontal extent is its query interval. '
                 'Cluster-expanded copies are excluded.', ha='center', fontsize=9, color='#444444')
        output = Path(cfg['outputs'][metric])
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, dpi=cfg['dpi'], facecolor='white')
        plt.close(fig)
        table = Path(cfg['row_tables'][metric])
        table.parent.mkdir(parents=True, exist_ok=True)
        with table.open('w') as f:
            writer = csv.DictWriter(f, fieldnames=['rank', 'color_band']+cfg['columns'], delimiter='\t')
            writer.writeheader()
            for i, r in enumerate(ordered, 1): writer.writerow(dict(rank=i, **r))
        receipts.append(dict(metric=metric, path=str(output), sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
            row_table=str(table), minimum=float(values.min()), maximum=float(values.max()),
            sorting='strongest displayed color first, then ascending query start, query end, subject ID',
            colormap_colors=color_count, displayed_color_groups=len({r['color_band'] for r in ordered})))
    receipt = dict(config=cfg, input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        query_sha256=hashlib.sha256(Path(cfg['query_fasta']).read_bytes()).hexdigest(),
        query_id=query_id, query_length=query_length, hsp_rows=len(rows),
        distinct_subjects=len({r['sseqid'] for r in rows}), outputs=receipts,
        matplotlib_version=matplotlib.__version__, numpy_version=np.__version__)
    Path(cfg['receipt']).write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({k:receipt[k] for k in ['query_id','query_length','hsp_rows','distinct_subjects','outputs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    run(json.loads(parser.parse_args().config.read_text()))
