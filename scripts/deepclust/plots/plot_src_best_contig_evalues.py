#!/usr/bin/env python3
"""Plot best-HSP E-values with query-coverage stacks and a separate zero category."""

import argparse
import collections
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(cfg):
    source = Path(cfg['input'])
    completion = json.loads(Path(cfg['completion_receipt']).read_text())
    if completion['status'] != 'complete_with_per_protein_outcomes':
        raise ValueError('Input job is not complete')
    if sha(source) != completion['output_sha256']['proteins.tsv']:
        raise ValueError('Protein table checksum differs from completion receipt')
    with source.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if len({r['protein_id'] for r in rows}) != len(rows):
        raise ValueError('Duplicate proteins would inflate the histogram')
    states = dict(collections.Counter(r['status'] for r in rows))
    if states != completion['proteins']:
        raise ValueError('Protein outcome counts differ from completion receipt')
    selected, values = [], []
    for row in rows:
        hit = json.loads(row['best_hit']) if row['best_hit'] else None
        if row['status'] != 'candidate_found':
            if hit:
                raise ValueError('A non-candidate unexpectedly has a best hit')
            continue
        if not hit or hit['qseqid'] != row['protein_id']:
            raise ValueError('Best-hit protein identity is inconsistent')
        value = Decimal(hit['evalue'])
        if not value.is_finite() or value < 0 or value > Decimal(str(cfg['search_evalue'])):
            raise ValueError('Invalid or out-of-cutoff E-value')
        values.append(value)
        selected.append(dict(protein_id=row['protein_id'],sra_accession=row['sra_accession'],
                             best_contig=hit['sseqid'],evalue=hit['evalue'],bitscore=hit['bitscore'],
                             pident=hit['pident'],qcovhsp=hit['qcovhsp'],qlen=hit['qlen'],slen=hit['slen']))
    if not selected:
        raise ValueError('No best hits to plot')
    positive = [float(-v.log10()) for v in values if v > 0]
    zeros = sum(v == 0 for v in values)
    edges = np.asarray(cfg['minus_log10_bin_edges'], dtype=float)
    if len(edges) < 2 or not np.all(np.isfinite(edges)) or not np.all(np.diff(edges) > 0):
        raise ValueError('Invalid histogram bins')
    counts, edges = np.histogram(positive, bins=edges)
    if int(counts.sum()) + zeros != len(selected):
        raise ValueError('Histogram bins exclude positive E-values')
    coverage = np.asarray([float(row['qcovhsp']) for row in selected])
    band_edges = np.asarray(cfg['coverage_band_edges'], dtype=float)
    colors, labels = cfg['coverage_colors'], cfg['coverage_labels']
    if (not np.all(np.isfinite(coverage)) or np.any(coverage < 0) or np.any(coverage > 100)
            or len(band_edges) != len(colors)+1 or len(colors) != len(labels)
            or not np.all(np.isfinite(band_edges)) or not np.all(np.diff(band_edges)>0)
            or band_edges[0] != 0 or band_edges[-1] <= 100):
        raise ValueError('Invalid coverage values or coverage-band configuration')
    band_ids = np.searchsorted(band_edges, coverage, side='right')-1
    by_band = np.asarray([np.histogram([float(-v.log10()) for v,b in zip(values,band_ids)
                                       if v>0 and b==i],bins=edges)[0]
                          for i in range(len(colors))])
    zero_by_band = np.asarray([sum(v==0 and b==i for v,b in zip(values,band_ids))
                               for i in range(len(colors))])
    if not np.array_equal(by_band.sum(axis=0),counts) or int(zero_by_band.sum()) != zeros:
        raise ValueError('Coverage stacks do not preserve all histogram counts')
    fig, axes = plt.subplots(1,2,figsize=cfg['figure_inches'],
                            gridspec_kw={'width_ratios':[6,1.2]},sharey=True)
    ax, zero_ax = axes
    bottom = np.zeros(len(counts),dtype=int)
    zero_bottom = 0
    for band_counts,zero_count,color,label in zip(by_band,zero_by_band,colors,labels):
        ax.bar(edges[:-1],band_counts,width=np.diff(edges),align='edge',bottom=bottom,
               color=color,label=label,edgecolor='white',linewidth=.6)
        zero_ax.bar([0],[zero_count],width=.65,bottom=zero_bottom,color=color,
                    edgecolor='white',linewidth=.6)
        bottom += band_counts
        zero_bottom += int(zero_count)
    for left,right,count in zip(edges[:-1],edges[1:],counts):
        if count:
            ax.text((left+right)/2,count+.8,str(int(count)),ha='center',va='bottom',fontsize=9)
    ax.set_xlim(edges[0],edges[-1])
    ax.set_xlabel('−log₁₀(E-value)   → stronger statistical significance',labelpad=10)
    ax.set_ylabel('Number of proteins')
    ax.set_title(f'Positive E-values: {len(positive):,} proteins',loc='left',fontsize=12,pad=12)
    ax.set_xticks(cfg['minus_log10_ticks'])
    cutoff = -float(Decimal(str(cfg['search_evalue'])).log10())
    ax.axvline(cutoff,color='#a94b33',linestyle='--',linewidth=1.2)
    ax.text(cutoff+.8, .98,'Search cutoff',transform=ax.get_xaxis_transform(),
            rotation=90,va='top',ha='left',fontsize=8,color='#a94b33')
    zero_ax.set_xlim(-.7,.7)
    zero_ax.set_xticks([0],['E = 0'])
    zero_ax.text(0,zeros+.8,str(zeros),ha='center',va='bottom',fontsize=11)
    zero_ax.set_title('Reported zero',fontsize=12,pad=12)
    zero_ax.set_xlabel('Separate category',labelpad=10,fontsize=9)
    ceiling=max(max(counts,default=0),zeros)
    ax.set_ylim(0,max(ceiling*1.22,1))
    for panel in axes:
        panel.spines[['top','right']].set_visible(False)
        panel.yaxis.set_major_locator(MaxNLocator(integer=True))
        panel.set_axisbelow(True)
        panel.grid(axis='y',color='#e2e8ef',linewidth=.7)
    fig.suptitle(cfg['title'],fontsize=18,fontweight='bold',x=.08,ha='left',y=.97)
    fig.text(.08,.905,f'{len(selected):,} proteins with hits / {len(rows):,} selected proteins  •  one saved best HSP per protein',fontsize=11,color='#41546a')
    fig.legend(*ax.get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.075,.87),
               ncol=len(labels),frameon=False,title='Query coverage of the selected HSP (%)',
               fontsize=10,title_fontsize=10)
    fig.text(.08,.045,
             f"Excluded from bars: {states.get('no_hit',0)} searched without hits; {states.get('unavailable',0)} without LOGAN contig assemblies.\n"
             'Colored segment heights count proteins in each query-coverage band; bar totals and hit selection are unchanged.\n'
             'Best HSP: highest bit score, then lowest E-value, then highest query coverage. No additional coverage/identity filter.\n'
             'Zero E-values are kept separate. Each protein was searched against its own SRA-run assembly; search-space sizes differ.',
             fontsize=9,color='#41546a',linespacing=1.6)
    fig.subplots_adjust(left=.08,right=.97,top=.73,bottom=.27,wspace=.09)
    output=Path(cfg['output_png']);output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,dpi=cfg['dpi'],facecolor='white');plt.close(fig)
    table=Path(cfg['output_tsv']);table.parent.mkdir(parents=True,exist_ok=True)
    with table.open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(selected[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader();writer.writerows(selected)
    result=dict(input=str(source),input_sha256=sha(source),completion_receipt=str(cfg['completion_receipt']),
                completion_receipt_sha256=sha(cfg['completion_receipt']),protein_outcomes=states,
                plotted_proteins=len(selected),positive_evalues=len(positive),reported_zero_evalues=zeros,
                minimum_positive_evalue=str(min(v for v in values if v>0)) if positive else None,
                maximum_evalue=str(max(values)),histogram_edges_minus_log10=edges.tolist(),histogram_counts=counts.tolist(),
                coverage_field='TBLASTN qcovhsp of the selected best HSP; not union coverage across HSPs',
                coverage_band_edges=band_edges.tolist(),coverage_band_labels=labels,
                coverage_histogram_counts=by_band.tolist(),coverage_zero_counts=zero_by_band.tolist(),
                coverage_band_totals=(by_band.sum(axis=1)+zero_by_band).tolist(),
                counting_unit='One saved best TBLASTN HSP per protein; ties ranked by bit score, E-value, query coverage',
                search_evalue=cfg['search_evalue'],output_png=str(output),png_sha256=sha(output),
                output_tsv=str(table),tsv_sha256=sha(table),configuration=cfg,
                script_sha256=sha(__file__),python=sys.executable,matplotlib_version=matplotlib.__version__,numpy_version=np.__version__)
    Path(cfg['receipt']).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ['output_png','plotted_proteins','positive_evalues','reported_zero_evalues','histogram_counts']},indent=2))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();run(json.loads(args.config.read_text()))
