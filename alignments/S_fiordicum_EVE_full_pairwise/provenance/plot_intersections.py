"""Plot the completed query's four source sets; exclusive counts verified from IDs."""
import argparse
import collections
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--membership', type=Path, required=True)
    parser.add_argument('--summary', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with args.membership.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert len({row['protein_id'] for row in rows}) == len(rows), 'Duplicate IDs'
    counts = collections.Counter(''.join(row[k] for k in 'RDCN') for row in rows)
    assert all(set(bits) <= {'0', '1'} and bits != '0000' for bits in counts)
    sizes = {key: sum(row[key] == '1' for row in rows) for key in 'RDCN'}
    summary = json.loads(args.summary.read_text())
    assert dict(counts) == summary['membership_histogram_RDCN']
    assert sizes == summary['set_sizes'] and len(rows) == summary['union_proteins']
    assert all(row['D'] == '1' for row in rows if row['R'] == '1'), 'R must be a subset of D'
    # Schematic Euler/Venn layout, not an area-proportional fit.
    shapes = {'R': (-.8, .3, 1.3), 'D': (-1., 0., 2.3),
              'C': (.7, 1.6, 1.15), 'N': (1., 0., 2.3)}
    colors = {'R': '#009E73', 'D': '#0072B2', 'C': '#E69F00', 'N': '#CC79A7'}
    names = {'R': 'Representative-derived DeepClust', 'D': 'Full DeepClust',
             'C': 'ClusteredNR', 'N': 'Full NR'}
    # Place every count well within its exact membership region. The geometry
    # is checked against the data so it cannot hide an observed intersection.
    x, y = np.meshgrid(np.linspace(-3.5, 3.5, 1001), np.linspace(-2.5, 3., 801))
    distance = np.stack([r - np.hypot(x-cx, y-cy) for cx, cy, r in shapes.values()])
    mask = np.sum((distance > 0) * np.array([8, 4, 2, 1])[:, None, None], axis=0)
    margin = np.min(np.abs(distance), axis=0)
    positions = {}
    for value in sorted(set(mask.ravel()) - {0}):
        index = np.unravel_index(np.argmax(np.where(mask == value, margin, -1)), mask.shape)
        positions[f'{value:04b}'] = (float(x[index]), float(y[index]))
    assert set(counts) <= positions.keys(), 'Layout omits an observed intersection'
    for bits, (px, py) in positions.items():
        observed = ''.join('1' if np.hypot(px-cx, py-cy) < r else '0' for cx, cy, r in shapes.values())
        assert observed == bits
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12})
    fig = plt.figure(figsize=(16, 7.2), facecolor='white')
    ax = fig.add_axes([.025, .13, .64, .76]); ax.set_aspect('equal')
    for key in ['D', 'N', 'C', 'R']:
        cx, cy, radius = shapes[key]
        ax.add_patch(Circle((cx, cy), radius, facecolor=colors[key], alpha=.13, edgecolor='none'))
        ax.add_patch(Circle((cx, cy), radius, facecolor='none', edgecolor=colors[key], linewidth=2.5))
    for bits, (px, py) in positions.items():
        value = counts.get(bits, 0)
        ax.text(px, py, f'{value:,}', ha='center', va='center', fontsize=20 if value else 13,
                weight='bold', color='#172C3C' if value else '#6C7881',
                bbox={'boxstyle': 'round,pad=0.15', 'facecolor': 'white', 'alpha': .9, 'edgecolor': 'none'})
    ax.set_xlim(-3.45, 3.45); ax.set_ylim(-2.45, 2.95); ax.axis('off')
    fig.text(.045, .957, 'S. fiordicum EVE — search-hit intersections', fontsize=23, weight='bold', color='#172C3C')
    fig.text(.045, .912, f'{len(rows):,} distinct protein identifiers across four searches; query excluded', fontsize=13, color='#53616C')
    fig.text(.705, .81, 'SETS AND TOTALS', fontsize=12, weight='bold', color='#53616C')
    for j, key in enumerate('RDCN'):
        yy = .73-j*.12
        fig.text(.705, yy, key, fontsize=24, weight='bold', color=colors[key])
        fig.text(.745, yy+.012, names[key], fontsize=12, color='#243440')
        fig.text(.745, yy-.025, f'{sizes[key]:,} proteins', fontsize=17, weight='bold', color=colors[key])
    fig.text(.705, .225, 'R is entirely inside D', fontsize=16, weight='bold', color=colors['R'])
    fig.text(.705, .19, f"All {sizes['R']:,} representative-derived hits\nwere recovered by the full search.", fontsize=11, color='#53616C', linespacing=1.5, va='top')
    fig.text(.045, .066, f'Numbers are exclusive region counts: count each protein once. Region counts sum to {len(rows):,}.', fontsize=12, color='#243440')
    fig.text(.045, .028, 'Schematic Venn/Euler diagram; areas are not proportional. Exact accession/version matching, with the DeepClust NR_ prefix removed.', fontsize=10, color='#53616C')
    fig.savefig(args.output, dpi=200, facecolor='white'); plt.close(fig)
    print(json.dumps({'unique_ids': len(rows), 'set_sizes': sizes, 'exclusive_region_counts': dict(sorted(counts.items())),
                      'all_observed_regions_drawn': True, 'label_memberships_verified': True}, indent=2))

if __name__ == '__main__':
    main()
