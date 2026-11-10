#!/usr/bin/env python3
"""Stack per-position hit counts by bit-score or E-value color."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import numpy as np


def run(cfg):
    source = Path(cfg['input'])
    with source.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t', fieldnames=cfg['columns']))
    lines = Path(cfg['query_fasta']).read_text().splitlines()
    if sum(line.startswith('>') for line in lines) != 1:
        raise ValueError('Exactly one query is required')
    query_id = lines[0][1:].split()[0]
    length = len(''.join(line.strip() for line in lines if not line.startswith('>')))
    intervals = {}
    direct = np.zeros(length, dtype=int)
    for row in rows:
        row['qstart'], row['qend'] = int(row['qstart']), int(row['qend'])
        row['bitscore'], row['evalue'] = float(row['bitscore']), float(row['evalue'])
        if row['qseqid'] != query_id or not 1 <= row['qstart'] <= row['qend'] <= length:
            raise ValueError('Query identity/coordinates disagree with input FASTA')
        if not np.isfinite(row['bitscore']) or not np.isfinite(row['evalue']) or row['evalue'] <= 0:
            raise ValueError('Invalid score/E-value, or zero E-value without an explicit policy')
        direct[row['qstart']-1:row['qend']] += 1
        intervals.setdefault(row['sseqid'], []).append((row['qstart'], row['qend']))
    if not rows:
        raise ValueError('No hits')
    nonoverlapping = all(all(a[1] < b[0] for a, b in zip(sorted(v), sorted(v)[1:]))
                         for v in intervals.values())
    receipts = []
    for metric in ('bitscore', 'evalue'):
        values = np.array([row[metric] for row in rows])
        strength = values if metric == 'bitscore' else -np.log10(values)
        norm = Normalize(vmin=strength.min(), vmax=strength.max())
        cmap = matplotlib.colormaps[cfg[metric+'_colormap']]
        differences = np.zeros((cmap.N, length+1), dtype=int)
        for row, value in zip(rows, strength):
            band = min(cmap.N-1, int(float(norm(value))*cmap.N))
            differences[band, row['qstart']-1] += 1
            differences[band, row['qend']] -= 1
        counts = np.cumsum(differences, axis=1)[:, :length]
        assert np.all(counts >= 0) and np.array_equal(counts.sum(axis=0), direct)
        assert int(counts.sum()) == sum(r['qend']-r['qstart']+1 for r in rows)
        bottoms = np.zeros(length, dtype=int)
        polygons, colors = [], []
        table = Path(cfg['count_tables'][metric])
        table.parent.mkdir(parents=True, exist_ok=True)
        with table.open('w') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerow(['query_position', 'color_band', 'hit_count'])
            for band in range(cmap.N):
                for i in np.flatnonzero(counts[band]):
                    lo, hi = int(bottoms[i]), int(bottoms[i]+counts[band, i])
                    polygons.append([(i+0.5, lo), (i+1.5, lo), (i+1.5, hi), (i+0.5, hi)])
                    colors.append(cmap(band))
                    writer.writerow([i+1, band, counts[band, i]])
                bottoms += counts[band]
        assert np.array_equal(bottoms, direct)
        fig, ax = plt.subplots(figsize=tuple(cfg['figure_inches']))
        fig.subplots_adjust(left=0.075, right=0.865, bottom=0.14, top=0.81)
        ax.add_collection(PolyCollection(polygons, facecolors=colors, edgecolors='none', antialiased=False))
        ax.set(xlim=(0.5, length+0.5), ylim=(0, int(direct.max())*1.06),
               xlabel=f'Query position (amino acids; {length} aa)', ylabel='Number of hits covering position')
        interior = [i for i in range(cfg['query_tick_interval'], length, cfg['query_tick_interval'])
                    if length-i >= cfg['query_tick_interval']/3]
        ax.set_xticks([1]+interior+[length])
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#e5e7eb', linewidth=0.7)
        label = 'bit score' if metric == 'bitscore' else 'E-value'
        fig.suptitle(f'{cfg["query_label"]}: hit coverage colored by {label}',
                     fontsize=15, fontweight='bold', y=0.975)
        fig.text(0.5, 0.875, f'{len(rows):,} alignments | {len(intervals):,} distinct subjects | '
                 'Column height = overlapping hit count | Yellow = strongest', ha='center', fontsize=10)
        cax = fig.add_axes([0.89, 0.20, 0.017, 0.55])
        bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
        if metric == 'bitscore':
            bar.set_label('Bit score', fontsize=10)
        else:
            ticks = [values.max()]+[10.0**v for v in cfg['evalue_tick_exponents']
                if values.min() < 10.0**v < values.max()]+[values.min()]
            bar.set_ticks([-np.log10(v) for v in ticks])
            bar.set_ticklabels([f'{v:.2g}' for v in ticks])
            bar.set_label('E-value (logarithmic color scale)', fontsize=10)
        fig.text(0.5, 0.035, 'Each colored segment counts hits in that strength band; '
                 'stronger bands stack above weaker bands. Query intervals are inclusive.',
                 ha='center', fontsize=9, color='#444444')
        output = Path(cfg['outputs'][metric]);output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, dpi=cfg['dpi'], facecolor='white');plt.close(fig)
        receipts.append(dict(metric=metric, path=str(output), sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
            count_table=str(table), colormap_colors=cmap.N, minimum=float(values.min()), maximum=float(values.max())))
    receipt = dict(config=cfg, input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        query_sha256=hashlib.sha256(Path(cfg['query_fasta']).read_bytes()).hexdigest(), query_id=query_id,
        query_length=length, hsp_rows=len(rows), distinct_subjects=len(intervals),
        same_subject_HSPs_nonoverlapping=nonoverlapping, maximum_coverage=int(direct.max()),
        coverage_per_position=direct.tolist(), outputs=receipts,
        validation='Every stacked column exactly equals independent inclusive-interval coverage; total counts equal summed HSP interval lengths.')
    Path(cfg['receipt']).write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({k:receipt[k] for k in ['hsp_rows','distinct_subjects','maximum_coverage','same_subject_HSPs_nonoverlapping','outputs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    run(json.loads(parser.parse_args().config.read_text()))
