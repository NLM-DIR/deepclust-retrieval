#!/usr/bin/env python3
"""Fit declining histogram tails from saved counts; no database queries."""
import argparse
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np


METHOD = ('Unweighted ordinary least squares: log10(link count per bin) = intercept + slope * '
          'log10(scaffold length in bp); geometric bin centers; all nonempty bins from first maximum-count bin onward')
SCOPE = 'Descriptive regression of logarithmic-bin counts, not a fitted probability density or a power-law goodness-of-fit test'


def fit_histogram(counts, edges):
    counts, edges = np.asarray(counts, dtype=np.int64), np.asarray(edges, dtype=float)
    if not len(counts):
        assert not len(edges)
        return dict(status='no_valid_lengths', fitted_bins=0, method=METHOD, scope=SCOPE)
    assert len(edges)==len(counts)+1 and np.all(np.diff(edges)>0) and np.all(edges>0)
    assert np.all(counts>=0) and counts.sum()>0
    centers=np.sqrt(edges[:-1]*edges[1:]);peak=int(np.argmax(counts))
    selected=(np.arange(len(counts))>=peak)&(counts>0)
    x,y=np.log10(centers[selected]),np.log10(counts[selected])
    result=dict(fitted_bins=int(selected.sum()),
                excluded_zero_bins=int(((np.arange(len(counts))>=peak)&(counts==0)).sum()),
                peak_bin_1_based=peak+1,peak_bin_interval_bp=edges[peak:peak+2].tolist(),
                geometric_center_range_bp=[float(centers[selected][0]),float(centers[selected][-1])],
                method=METHOD,scope=SCOPE)
    if len(x)<3:
        return dict(result,status='insufficient_populated_tail_bins')
    total_ss=float(np.sum((y-np.mean(y))**2))
    if total_ss==0:
        return dict(result,status='constant_tail_bin_counts')
    slope,intercept=np.polyfit(x,y,1);prediction=intercept+slope*x
    return dict(result,status='fitted',slope=float(slope),intercept=float(intercept),
                r_squared=1-float(np.sum((y-prediction)**2))/total_ss)


def run_combined(config):
    """Render saved distributions into one image without writing per-model PNGs."""
    layout = config['combined_figure']
    entries = []
    groups = [(config['receipts'], layout['primary_scope'])]
    groups += [([item['receipt']], item['scope']) for item in config.get('additional_receipts', [])]
    seen = set()
    for paths, scope in groups:
        group = []
        for source in paths:
            path = Path(source); raw = path.read_bytes(); receipt = json.loads(raw)
            if receipt['stage'] != 'complete':
                raise ValueError('Incomplete histogram receipt: ' + str(path))
            key = (scope, receipt['config']['model'])
            if key in seen:
                raise ValueError('Duplicate model within figure scope: ' + repr(key))
            seen.add(key)
            counts = np.asarray(receipt['histogram_counts'], dtype=np.int64)
            edges = np.asarray(receipt['histogram_edges_bp'], dtype=float)
            if int(counts.sum()) != receipt['plotted_links']:
                raise ValueError('Histogram does not reconcile to protein-scaffold links')
            fit = fit_histogram(counts, edges)
            fit.update(model=key[1], selection_scope=scope, source_receipt=str(path),
                       source_receipt_sha256=hashlib.sha256(raw).hexdigest())
            group.append((receipt, counts, edges, fit))
        entries.extend(sorted(group, key=lambda item: (-item[0]['selected_proteins'], item[3]['model'])))
    if not entries:
        raise ValueError('No model receipts supplied')
    columns = layout['columns']; rows = (len(entries) + columns - 1) // columns
    width, height = layout['panel_inches']
    fig = plt.figure(figsize=(columns * width, rows * height + layout['header_inches']))
    grid = fig.add_gridspec(rows, columns, left=.04, right=.99, bottom=.008,
                           top=1-layout['header_inches']/(rows*height+layout['header_inches']),
                           wspace=.26, hspace=.16)
    figure_height = rows * height + layout['header_inches']
    fig.suptitle(layout['title'], y=1-.08/figure_height, fontsize=layout['title_fontsize'], fontweight='bold')
    fig.text(.5, 1-.45/figure_height, layout['subtitle'], ha='center', va='top', fontsize=layout['font_size'])
    fits = []
    for number, (receipt, counts, edges, fit) in enumerate(entries, 1):
        panel = grid[(number-1)//columns, (number-1)%columns].subgridspec(3, 1, height_ratios=[.20,.60,.20], hspace=.15)
        heading = fig.add_subplot(panel[0]); heading.axis('off')
        heading.text(0, .95, f"{number}. {fit['model']} · {fit['selection_scope']}",
                     va='top', fontsize=layout['font_size']+1, fontweight='bold')
        heading.text(0, .48, f"Mapped {receipt['proteins_with_valid_lengths']:,} / {receipt['selected_proteins']:,} proteins\n"
                     f"{receipt['plotted_links']:,} protein–scaffold links", va='top', fontsize=layout['font_size'])
        ax = fig.add_subplot(panel[1]); footer = fig.add_subplot(panel[2]); footer.axis('off')
        if len(counts):
            ax.bar(edges[:-1], counts, width=np.diff(edges), align='edge', color=receipt['config']['color'])
            ymax=float(counts.max())
            if fit['status']=='fitted':
                centers=np.sqrt(edges[:-1]*edges[1:]); peak=fit['peak_bin_1_based']-1
                selected=(np.arange(len(counts))>=peak)&(counts>0)
                prediction=10**(fit['intercept']+fit['slope']*np.log10(centers[selected]))
                ax.plot(centers[selected],prediction,color=config['line_color'],linewidth=config['line_width'])
                ymax=max(ymax,float(prediction.max()))
                detail=(f"log₁₀N = {fit['intercept']:.3f} {fit['slope']:+.3f} log₁₀L; R² = {fit['r_squared']:.3f}\n"
                        f"{fit['fitted_bins']} tail bins; L = {fit['geometric_center_range_bp'][0]:,.0f}–{fit['geometric_center_range_bp'][1]:,.0f} bp")
            else:
                detail='No tail fit: ' + fit['status'].replace('_',' ')
            pct=receipt['stats']['percentiles_bp']
            detail+=f"\nMedian {pct['50']:,.0f} bp; P99 {pct['99']:,.0f} bp"
            ax.set(xscale='log',yscale='log',xlim=(edges[0],edges[-1]),ylim=(.8,ymax*1.5),
                   xlabel='Scaffold length (bp)',ylabel='Links per bin')
            ax.xaxis.set_major_locator(LogLocator(base=10,numticks=5))
            ax.yaxis.set_major_locator(LogLocator(base=10,numticks=5))
            ax.tick_params(labelsize=layout['font_size'])
            ax.xaxis.label.set_size(layout['font_size']);ax.yaxis.label.set_size(layout['font_size'])
            ax.spines[['top','right']].set_visible(False);ax.set_axisbelow(True)
            ax.grid(axis='y',color='#e0e5eb',linewidth=.5)
        else:
            ax.axis('off');ax.text(.5,.5,'No valid scaffold lengths',ha='center',transform=ax.transAxes)
            detail='No length distribution or regression available.'
        footer.text(0,.45,detail,va='top',fontsize=layout['font_size'],linespacing=1.45)
        fit['panel']=number; fits.append(fit)
    output=Path(layout['output_png']);output.parent.mkdir(parents=True,exist_ok=True)
    temporary=output.with_suffix('.partial.png')
    try:
        fig.savefig(temporary,dpi=layout['dpi'],facecolor='white');temporary.replace(output)
    finally:
        plt.close(fig);temporary.unlink(missing_ok=True)
    result=dict(config=config,regressions=fits,database_queries=0,output_png=str(output),
                png_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),panels=len(fits))
    Path(config['output_receipt']).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(panels=len(fits),output_png=str(output),database_queries=0)),flush=True)
    return result


def run(config):
    if 'combined_figure' in config:
        return run_combined(config)
    results=[]
    for source in config['receipts']:
        path=Path(source);raw=path.read_bytes();receipt=json.loads(raw)
        assert receipt['stage']=='complete'
        cfg=receipt['config'];counts=np.asarray(receipt['histogram_counts'],dtype=np.int64)
        edges=np.asarray(receipt['histogram_edges_bp'],dtype=float)
        assert int(counts.sum())==receipt['plotted_links']
        fit=fit_histogram(counts,edges)
        fit.update(model=cfg['model'],source_receipt=str(path),source_receipt_sha256=hashlib.sha256(raw).hexdigest())
        fig,ax=plt.subplots(figsize=cfg['figure_inches'])
        if len(counts):
            ax.bar(edges[:-1],counts,width=np.diff(edges),align='edge',color=cfg['color'],edgecolor='white',linewidth=.35)
            ymax=float(counts.max())
            if fit['status']=='fitted':
                centers=np.sqrt(edges[:-1]*edges[1:]);peak=fit['peak_bin_1_based']-1
                selected=(np.arange(len(counts))>=peak)&(counts>0)
                prediction=10**(fit['intercept']+fit['slope']*np.log10(centers[selected]))
                ax.plot(centers[selected],prediction,color=config['line_color'],linewidth=config['line_width'],label='Declining-tail regression')
                ymax=max(ymax,float(prediction.max()))
                annotation=(f"log₁₀(N) = {fit['intercept']:.3f} {fit['slope']:+.3f} log₁₀(L)\n"
                            f"R² = {fit['r_squared']:.4f}  |  {fit['fitted_bins']} fitted bins\n"
                            f"L: {fit['geometric_center_range_bp'][0]:,.0f}–{fit['geometric_center_range_bp'][1]:,.0f} bp")
                ax.legend(loc='lower left',framealpha=.95,fontsize=9)
            elif fit['status']=='constant_tail_bin_counts':
                annotation='No regression: populated tail bins have equal counts.'
            else:
                annotation='No regression: fewer than three populated tail bins.'
            ax.set(xscale='log',yscale='log',xlim=(edges[0],edges[-1]),ylim=(.8,ymax*1.5),
                   xlabel='Full scaffold length (bp; log scale)',ylabel='Protein–scaffold links per length bin (log scale)')
            ax.xaxis.set_major_locator(LogLocator(base=10))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:,.0f}'))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:,.0f}'))
            ax.spines[['top','right']].set_visible(False);ax.set_axisbelow(True);ax.grid(axis='y',color='#e0e5eb',linewidth=.7)
            ax.text(.98,.97,annotation,transform=ax.transAxes,ha='right',va='top',fontsize=10,linespacing=1.5,
                    bbox=dict(boxstyle='round,pad=.6',facecolor='white',edgecolor='#d3dbe4',alpha=.96))
            pct=receipt['stats']['percentiles_bp']
            subtitle=f"Median: {pct['50']:,.1f} bp  |  99th percentile: {pct['99']:,.0f} bp"
        else:
            ax.axis('off');ax.text(.5,.5,'No valid scaffold lengths recovered',transform=ax.transAxes,ha='center',fontsize=15)
            subtitle='No length distribution can be estimated from this selection.'
        fig.suptitle(cfg['title'],fontsize=15,fontweight='bold',y=.97)
        fig.text(.5,.91,f"{receipt['proteins_with_valid_lengths']:,} of {receipt['selected_proteins']:,} selected proteins mapped  |  "
                 f"{receipt['plotted_links']:,} protein–scaffold links",ha='center',fontsize=11)
        fig.text(.5,.87,subtitle,ha='center',fontsize=10,color='#444444')
        source_label=cfg.get('source_label') or f"MGnify {cfg['metadata_release']}"
        fig.text(.5,.026,f"{source_label}; {len(counts)} logarithmic length bins; one count per protein–scaffold link.\n"
                 'Fit: unweighted OLS on nonempty bins from the peak onward. N = links per bin; L = length (bp).\n'
                 'Full-scaffold metadata lengths; neither DNA-download completion nor a formal power-law test.',
                 ha='center',fontsize=9,color='#444444')
        fig.tight_layout(rect=(0,.12,1,.84));output=Path(cfg['output_png'])
        fig.savefig(output,dpi=cfg['dpi'],facecolor='white');plt.close(fig)
        fit.update(output_png=str(output),png_sha256=hashlib.sha256(output.read_bytes()).hexdigest());results.append(fit)
        print(json.dumps({'model':cfg['model'],'status':fit['status'],'output':str(output)}),flush=True)
    result=dict(config=config,regressions=results,database_queries=0)
    Path(config['output_receipt']).write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
