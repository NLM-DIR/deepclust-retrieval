#!/usr/bin/env python3
"""Plot distributions of RPS-BLAST domain alignments from a merged TSV."""
import argparse
import collections
import csv
import gzip
import json
import math
import os
import datetime
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path)
    parser.add_argument('--summary', type=Path)
    parser.add_argument('--partial-dir', type=Path)
    parser.add_argument('--config', type=Path)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--matplotlib-cache', type=Path, required=True)
    parser.add_argument('--length-bins', type=int, required=True)
    parser.add_argument('--score-bin-width', type=float, required=True)
    parser.add_argument('--plot-evalue-cutoff', type=float, required=True, help='Keep alignments with E-value strictly below this value')
    parser.add_argument('--output-name', default='rps_alignment_distributions.png')
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    if args.length_bins < 1 or args.score_bin_width <= 0 or args.plot_evalue_cutoff <= 0:
        parser.error('bin settings must be positive')
    if args.partial_dir:
        if not args.config or args.input or args.summary:
            parser.error('partial mode requires --partial-dir and --config only')
        config = json.loads(args.config.read_text())
        models = {str(x['pssm_id']): x['accession'] for x in config['models']}
        by_shard = {p.name[:8]: p for p in args.partial_dir.glob('shard_*.partial.tsv.gz')}
        by_shard.update({p.name[:8]: p for p in args.partial_dir.glob('shard_[0-9][0-9].tsv.gz')})
        sources = sorted(by_shard.values())
        if not sources:
            raise FileNotFoundError('no shard output files')
        summary = None
    else:
        if not args.input or not args.summary or args.config:
            parser.error('completed mode requires --input and --summary only')
        summary = json.loads(args.summary.read_text())
        models = {str(v['pssm_id']): k for k, v in summary['models'].items()}
        sources = [args.input]
    counts = {m: {x: collections.Counter() for x in ('protein_length', 'alignment_length', 'bitscore', 'evalue')} for m in models}
    total = collections.Counter()
    unfiltered_total = collections.Counter()
    zeros = collections.Counter()
    def rows():
        for path in sources:
            try:
                with gzip.open(path, 'rt', newline='') as source:
                    if summary is not None:
                        yield from csv.DictReader(source, delimiter='\t')
                    else:
                        names = 'qseqid sseqid evalue bitscore pident length mismatch gapopen qstart qend sstart send qlen slen qcovhsp'.split()
                        for line in source:
                            fields = line.rstrip('\n').split('\t')
                            if len(fields) == len(names):
                                yield dict(zip(names, fields))
            except EOFError:
                if summary is not None or not path.name.endswith('.partial.tsv.gz'):
                    raise
            print('Read', path.name, flush=True)
    for row in rows():
            mid = row['sseqid'].split('|')[-1]
            if mid not in models:
                raise ValueError('unexpected model ID: ' + mid)
            qlen = int(row['qlen'])
            # Protein residues spanned by the alignment, excluding query gaps.
            alen = abs(int(row['qend']) - int(row['qstart'])) + 1
            score = float(row['bitscore'])
            evalue = float(row['evalue'])
            if qlen <= 0 or alen <= 0 or not math.isfinite(score) or score < 0:
                raise ValueError('invalid alignment values')
            if not math.isfinite(evalue) or evalue < 0:
                raise ValueError('invalid E-value')
            unfiltered_total[mid] += 1
            if evalue >= args.plot_evalue_cutoff:
                continue
            counts[mid]['protein_length'][qlen] += 1
            counts[mid]['alignment_length'][alen] += 1
            counts[mid]['bitscore'][math.floor(score / args.score_bin_width)] += 1
            if evalue == 0:
                zeros[mid] += 1
            elif evalue > 0 and math.isfinite(evalue):
                counts[mid]['evalue'][math.floor(-math.log10(evalue))] += 1
            else:
                raise ValueError('invalid E-value')
            total[mid] += 1
    for mid, name in models.items():
        if summary is not None and unfiltered_total[mid] != summary['models'][name]['domain_alignments']:
            raise ValueError('alignment count differs from completed merge: ' + name)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.matplotlib_cache.mkdir(parents=True, exist_ok=True)
    os.environ['MPLCONFIGDIR'] = str(args.matplotlib_cache)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    metrics = [('protein_length', 'Protein length (aa)'),
               ('alignment_length', 'Aligned protein span (aa)'),
               ('bitscore', 'Bit score'), ('evalue', '−log10(E-value)')]
    path = args.output_dir / args.output_name
    if path.exists() and not args.overwrite:
        raise FileExistsError(path)
    fig, axes = plt.subplots(len(models), len(metrics), figsize=(20, 4.5 * len(models)), squeeze=False, constrained_layout=True)
    for row_index, (mid, name) in enumerate(models.items()):
        for col_index, (metric, xlabel) in enumerate(metrics):
            ax = axes[row_index, col_index]
            c = counts[mid][metric]
            if metric == 'bitscore':
                xs = sorted(c)
                ax.bar([x * args.score_bin_width for x in xs], [c[x] for x in xs], width=args.score_bin_width, align='edge')
            elif metric == 'evalue':
                xs = sorted(c)
                ax.bar(xs, [c[x] for x in xs], width=.95)
            elif c:
                max_value = max(c)
                edges = np.geomspace(1, max(2, max_value + 1), args.length_bins + 1)
                ax.hist(list(c), bins=edges, weights=list(c.values()), color='#246b9c')
                ax.set_xscale('log')
            suffix = f'; E=0: {zeros[mid]:,}' if metric == 'evalue' else ''
            ax.set_title(f'{name}: {total[mid]:,} alignments{suffix}')
            ax.set_xlabel(xlabel)
            ax.set_ylabel('Domain alignments')
            ax.set_yscale('log')
            ax.grid(axis='y', alpha=.25)
    label = 'Partial snapshot ' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC') if summary is None else 'Completed scan'
    fig.suptitle(f'{label}: RPS-BLAST hits; E-value < {args.plot_evalue_cutoff:g}; each alignment counted')
    fig.savefig(path, dpi=180)
    plt.close(fig)
    print('Wrote', path, flush=True)


if __name__ == '__main__':
    main()
