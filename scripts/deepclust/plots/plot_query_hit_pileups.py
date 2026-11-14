#!/usr/bin/env python3
"""Compare hit coverage cutoffs and query-span significance using saved hits."""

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
from matplotlib.patches import Patch
import numpy as np


def coverage(rows, length):
    result = np.zeros(length, dtype=int)
    for row in rows:
        result[row['qstart']-1:row['qend']] += 1
    return result


def band_counts(rows, length, bands, n):
    differences = np.zeros((n, length+1), dtype=int)
    for row, band in zip(rows, bands):
        differences[band, row['qstart']-1] += 1
        differences[band, row['qend']] -= 1
    result = np.cumsum(differences, axis=1)[:, :length]
    assert np.all(result >= 0)
    assert np.array_equal(result.sum(axis=0), coverage(rows, length))
    return result


def draw_stack(ax, counts, colors, order):
    bottom = np.zeros(counts.shape[1], dtype=int)
    polygons, faces = [], []
    for band in order:
        for i in np.flatnonzero(counts[band]):
            lo, hi = int(bottom[i]), int(bottom[i]+counts[band, i])
            polygons.append([(i+0.5, lo), (i+1.5, lo), (i+1.5, hi), (i+0.5, hi)])
            faces.append(colors[band])
        bottom += counts[band]
    assert np.array_equal(bottom, counts.sum(axis=0))
    ax.add_collection(PolyCollection(polygons, facecolors=faces, edgecolors='none', antialiased=False))


def style_coverage(ax, cfg, length, maximum):
    ax.set(xlim=(0.5, length+0.5), ylim=(0, maximum*1.06), ylabel='Overlapping hit count')
    ticks = [i for i in range(cfg['query_tick_interval'], length, cfg['query_tick_interval'])
             if length-i >= cfg['query_tick_interval']/3]
    ax.set_xticks([1]+ticks+[length])
    ax.spines[['top','right']].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#e5e7eb', linewidth=0.7)


def write_counts(path, matrices):
    path = Path(path);path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['evalue_cutoff','query_position','color_band','hit_count'])
        for cutoff, counts in matrices:
            for band, row in enumerate(counts):
                for i in np.flatnonzero(row): writer.writerow([cutoff,i+1,band,row[i]])


def run(cfg):
    source = Path(cfg['input'])
    with source.open() as f: rows = list(csv.DictReader(f, delimiter='\t', fieldnames=cfg['columns']))
    lines = Path(cfg['query_fasta']).read_text().splitlines()
    if sum(line.startswith('>') for line in lines) != 1: raise ValueError('Exactly one query is required')
    query_id = lines[0][1:].split()[0]
    length = len(''.join(line.strip() for line in lines if not line.startswith('>')))
    for r in rows:
        r['qstart'],r['qend']=int(r['qstart']),int(r['qend'])
        r['bitscore'],r['evalue']=float(r['bitscore']),float(r['evalue'])
        if r['qseqid']!=query_id or not 1<=r['qstart']<=r['qend']<=length: raise ValueError('Invalid query identity/coordinates')
        if not np.isfinite(r['bitscore']) or not np.isfinite(r['evalue']) or r['evalue']<=0: raise ValueError('Invalid score/E-value')
    if not rows: raise ValueError('No hits')
    original_coverage=coverage(rows,length)
    cutoff_counts=[]
    edges=np.array(cfg['evalue_band_edges'])
    if np.any(np.diff(edges)<=0) or max(r['evalue'] for r in rows)>edges[-1]: raise ValueError('Invalid E-value bands')
    if len(cfg['evalue_band_colors'])!=len(edges): raise ValueError('One color required per E-value band')
    matrices=[]
    for cutoff in cfg['comparison_cutoffs']:
        selected=[r for r in rows if r['evalue']<=cutoff]
        bands=np.searchsorted(edges,[r['evalue'] for r in selected],side='left')
        counts=band_counts(selected,length,bands,len(edges));matrices.append((cutoff,counts))
        cutoff_counts.append(dict(cutoff=cutoff,hsp_rows=len(selected),distinct_subjects=len({r['sseqid'] for r in selected}),
                                 maximum_coverage=int(counts.sum(axis=0).max()),coverage_per_position=counts.sum(axis=0).tolist()))
    fig,axes=plt.subplots(len(matrices),1,figsize=tuple(cfg['comparison_figure_inches']),sharex=True,sharey=True,squeeze=False)
    fig.subplots_adjust(left=.08,right=.97,bottom=.09,top=.81,hspace=.30)
    for ax,(cutoff,counts),stats in zip(axes[:,0],matrices,cutoff_counts):
        draw_stack(ax,counts,cfg['evalue_band_colors'],range(len(edges)-1,-1,-1))
        style_coverage(ax,cfg,length,int(original_coverage.max()))
        ax.set_title(f'E-value ≤ {cutoff:g}: {stats["distinct_subjects"]:,} subjects / {stats["hsp_rows"]:,} alignments',loc='left',fontsize=11)
    axes[-1,0].set_xlabel(f'Query position (amino acids; {length} aa)')
    labels=[f'E ≤ {edges[0]:g}']+[f'{a:g} < E ≤ {b:g}' for a,b in zip(edges,edges[1:])]
    fig.legend([Patch(facecolor=c) for c in cfg['evalue_band_colors']],labels,loc='upper center',bbox_to_anchor=(.5,.935),ncol=3,frameon=False,fontsize=10)
    fig.suptitle(f'{cfg["query_label"]}: E-value cutoff comparison',fontsize=15,fontweight='bold',y=.975)
    fig.text(.5,.035,'All panels use the same count scale. Colored segments count hits in each E-value band. Stored search results are unchanged.',ha='center',fontsize=9)
    eoutput=Path(cfg['outputs']['evalue']);fig.savefig(eoutput,dpi=cfg['dpi'],facecolor='white');plt.close(fig)
    write_counts(cfg['count_tables']['evalue'],matrices)

    scores=np.array([r['bitscore'] for r in rows]);norm=Normalize(scores.min(),scores.max())
    cmap=matplotlib.colormaps[cfg['bitscore_colormap']]
    bands=[min(cmap.N-1,int(float(norm(v))*cmap.N)) for v in scores]
    counts=band_counts(rows,length,bands,cmap.N)
    fig,axes=plt.subplots(2,1,figsize=tuple(cfg['figure_inches']))
    fig.subplots_adjust(left=.09,right=.86,bottom=.09,top=.87,hspace=.42)
    draw_stack(axes[0],counts,[cmap(i) for i in range(cmap.N)],range(cmap.N))
    style_coverage(axes[0],cfg,length,int(original_coverage.max()))
    axes[0].set(xlabel='Query position (amino acids)',title='Original hit coverage, colored by bit score')
    span=np.array([100*(r['qend']-r['qstart']+1)/length for r in rows])
    significance=np.array([-np.log10(r['evalue']) for r in rows])
    axes[1].scatter(span,significance,c=scores,cmap=cmap,norm=norm,s=cfg['scatter_size'],alpha=cfg['scatter_alpha'],edgecolors='none')
    axes[1].set(xlim=(0,105),ylim=(0,significance.max()*1.08),xlabel='Query span covered by one alignment (%)',ylabel='−log10(E-value)',title='Alignment extent versus statistical significance')
    for cutoff,style in zip(cfg['comparison_cutoffs'],[':', '--', '-.']):
        axes[1].axhline(-np.log10(cutoff),color='#777777',linestyle=style,linewidth=.8,label=f'E = {cutoff:g}')
    highlighted=[(i,r) for i,r in enumerate(rows) if r['sseqid']==cfg['highlight_subject']]
    if len(highlighted)!=1: raise ValueError('Expected one explicitly configured highlighted HSP')
    i,highlight=highlighted[0]
    axes[1].scatter([span[i]],[significance[i]],s=95,facecolors='none',edgecolors='#d73027',linewidths=1.7,zorder=5)
    axes[1].annotate(f'{cfg["highlight_subject"].removeprefix("Mgnify_")}\n{highlight["qend"]-highlight["qstart"]+1} aa; {span[i]:.1f}% of query\nE = {highlight["evalue"]:g}',
        xy=(span[i],significance[i]),xytext=tuple(cfg['highlight_label_position']),fontsize=9,color='#b2182b',
        arrowprops=dict(arrowstyle='->',color='#b2182b',linewidth=1),bbox=dict(boxstyle='round,pad=.3',facecolor='white',edgecolor='#b2182b',alpha=.9))
    axes[1].legend(loc='upper left',frameon=False,fontsize=9)
    axes[1].spines[['top','right']].set_visible(False)
    axes[1].grid(color='#e5e7eb',linewidth=.5);axes[1].set_axisbelow(True)
    cax=fig.add_axes([.89,.19,.018,.60]);fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax).set_label('Bit score')
    fig.suptitle(f'{cfg["query_label"]}: coverage and cutoff diagnostics',fontsize=15,fontweight='bold',y=.975)
    fig.text(.5,.925,f'{len(rows):,} local alignments | {len({r["sseqid"] for r in rows}):,} distinct subjects | Yellow = strongest',ha='center',fontsize=10)
    fig.text(.5,.025,'Query coverage is the span of a reported local alignment; it does not by itself establish protein function.',ha='center',fontsize=9)
    boutput=Path(cfg['outputs']['bitscore']);fig.savefig(boutput,dpi=cfg['dpi'],facecolor='white');plt.close(fig)
    write_counts(cfg['count_tables']['bitscore'],[(max(cfg['comparison_cutoffs']),counts)])
    receipt=dict(config=cfg,input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),query_sha256=hashlib.sha256(Path(cfg['query_fasta']).read_bytes()).hexdigest(),
        query_id=query_id,query_length=length,hsp_rows=len(rows),distinct_subjects=len({r['sseqid'] for r in rows}),cutoff_comparisons=cutoff_counts,
        evalue_band_labels=labels,highlighted_alignment=dict(subject=highlight['sseqid'],query_span_percent=float(span[i]),evalue=highlight['evalue'],bitscore=highlight['bitscore']),
        outputs=[dict(metric=m,path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for m,p in [('bitscore',boutput),('evalue',eoutput)]],
        validation='All stacked columns equal independently accumulated inclusive query-interval counts; shared vertical scale across cutoff panels; original search is unchanged.')
    Path(cfg['receipt']).write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(dict(outputs=receipt['outputs'],cutoffs=[{k:s[k] for k in ['cutoff','hsp_rows','distinct_subjects']} for s in cutoff_counts])))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
