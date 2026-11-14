#!/usr/bin/env python3
"""Plot all HSP query-coverage percentages from a verified DIAMOND result."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def run(cfg):
    source=Path(cfg['input']);raw=source.read_bytes();digest=hashlib.sha256(raw).hexdigest()
    summary=json.loads(Path(cfg['completion_receipt']).read_text())
    if summary['status']!='complete' or summary['sha256']!=digest:
        raise ValueError('DIAMOND completion receipt does not verify this input')
    manifest=json.loads(Path(cfg['manifest']).read_text());columns=manifest['columns']
    for field in ['qseqid','sseqid','qlen','qcovhsp','qstart','qend','evalue']:
        if field not in columns:raise ValueError('Required declared coverage field absent: '+field)
    rows=[]
    with source.open() as f:
        for fields in csv.reader(f,delimiter='\t'):
            if len(fields)!=len(columns):raise ValueError('Input row does not match declared schema')
            rows.append(dict(zip(columns,fields)))
    if not rows or len(rows)!=summary['alignment_rows']:raise ValueError('Empty or mismatched alignment count')
    if {r['qseqid'] for r in rows}!={cfg['query_id']}:raise ValueError('Input contains a different query; no hits were silently removed')
    lengths={int(r['qlen']) for r in rows}
    if len(lengths)!=1 or min(lengths)<1:raise ValueError('Inconsistent full query lengths')
    coverage=np.array([float(r['qcovhsp']) for r in rows])
    if not np.all(np.isfinite(coverage)) or np.any(coverage<0) or np.any(coverage>100):raise ValueError('Invalid query coverage percentage')
    edges=np.asarray(cfg['bins_percent'],dtype=float)
    if edges[0]!=0 or edges[-1]!=100 or not np.all(np.diff(edges)>0):raise ValueError('Bins must cover the complete 0–100 percent range')
    counts,edges=np.histogram(coverage,bins=edges)
    if int(counts.sum())!=len(rows):raise ValueError('Histogram does not account for all HSPs')
    evalues=np.asarray([float(r['evalue']) for r in rows])
    bands=np.asarray(cfg['evalue_band_edges'],dtype=float)
    colors=cfg['evalue_band_colors'];labels=cfg['evalue_band_labels']
    if len(bands)!=len(colors) or len(bands)!=len(labels) or not np.all(np.isfinite(bands)) or not np.all(bands>0) or not np.all(np.diff(bands)>0):
        raise ValueError('E-value band edges, colors and labels must agree')
    if not np.all(np.isfinite(evalues)) or np.any(evalues<0) or np.any(evalues>bands[-1]):
        raise ValueError('E-values are invalid or outside the declared color bands; none were omitted')
    band_ids=np.searchsorted(bands,evalues,side='left')
    by_band=np.asarray([np.histogram(coverage[band_ids==i],bins=edges)[0] for i in range(len(bands))])
    if not np.array_equal(by_band.sum(axis=0),counts):raise ValueError('Colored segments do not preserve histogram counts')
    median=float(np.median(coverage));subjects=len({r['sseqid'] for r in rows})
    full=sum(min(int(r['qstart']),int(r['qend']))==1 and max(int(r['qstart']),int(r['qend']))==int(r['qlen']) for r in rows)
    fig,ax=plt.subplots(figsize=cfg['figure_inches'])
    bottom=np.zeros(len(counts),dtype=int)
    for color,label,band_counts in zip(colors,labels,by_band):
        ax.bar(edges[:-1],band_counts,width=np.diff(edges),bottom=bottom,align='edge',color=color,label=label,edgecolor='white',linewidth=.4)
        bottom+=band_counts
    ax.axvline(median,color=cfg['median_color'],linestyle='--',linewidth=1.6)
    ax.text(median+1,.98,f'Median: {median:g}%',transform=ax.get_xaxis_transform(),va='top',color=cfg['median_color'],fontsize=10)
    ax.set(xlim=(0,100),xlabel='Full query covered by each alignment (%)',ylabel='Number of reported alignments (HSPs)')
    ax.set_xticks(cfg['ticks_percent']);ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.spines[['top','right']].set_visible(False);ax.set_axisbelow(True);ax.grid(axis='y',color='#dfe4ea',linewidth=.7);ax.legend(frameon=False,title='E-value',loc='upper right',fontsize=9)
    fig.suptitle(cfg['title'],fontsize=15,fontweight='bold',y=.97)
    fig.text(.5,.91,f"{cfg['query_id']} | {next(iter(lengths)):,} aa | {len(rows):,} HSPs | {subjects:,} subjects | {full:,} full-query spans",ha='center',fontsize=10)
    fig.text(.5,.025,'Native DIAMOND qcovhsp; one count per HSP. Stacked colors count hits in each E-value band.\nAll coverage levels retained; separate HSPs are not combined into a union.',ha='center',fontsize=9,color='#444444')
    fig.tight_layout(rect=(0,.08,1,.87));output=Path(cfg['output_png']);output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(output,dpi=cfg['dpi'],facecolor='white');plt.close(fig)
    result=dict(input=str(source),input_sha256=digest,output_png=str(output),output_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),query_id=cfg['query_id'],query_length=next(iter(lengths)),alignment_rows=len(rows),distinct_subjects=subjects,full_query_coordinate_spans=full,query_coverage_percent=dict(minimum=float(coverage.min()),median=median,maximum=float(coverage.max()),mean=float(coverage.mean())),histogram_counts=counts.tolist(),histogram_edges_percent=edges.tolist(),evalue_band_edges=bands.tolist(),evalue_band_labels=labels,evalue_band_colors=colors,histogram_counts_by_evalue_band=by_band.tolist(),evalue_band_totals=by_band.sum(axis=1).tolist(),counting_unit='Reported representative-search HSP; no coverage filtering',config=cfg,matplotlib_version=matplotlib.__version__,numpy_version=np.__version__)
    receipt=Path(cfg['receipt']);receipt.parent.mkdir(parents=True,exist_ok=True);receipt.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:result[k] for k in ['output_png','alignment_rows','query_coverage_percent']},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True);args=parser.parse_args();run(json.loads(args.config.read_text()))
