#!/usr/bin/env python3
"""Plot complete project counts from IMG's native scaffold-length statistics."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter,LogLocator


def validate(project):
    bins=project['bins']
    if not bins or sum(b['count'] for b in bins)!=project['scaffolds']:
        raise ValueError('Provider bins do not cover the full scaffold count')
    for i,b in enumerate(bins):
        if b['low']<=0 or b['high']<b['low'] or b['count']<0:
            raise ValueError('Invalid length interval/count')
        if i and b['low']!=bins[i-1]['high']+1:
            raise ValueError('Overlapping or incomplete length intervals')
    if not bins[0]['low']<=project['bases']/project['scaffolds']<=bins[-1]['high']:
        raise ValueError('Mean outside reported length range')


def run(cfg):
    data=json.loads(Path(cfg['statistics']).read_text());by_id={p['taxon']:p for p in data['projects']}
    projects=[by_id[t] for t in cfg['taxon_order']]
    assert len(projects)==4 and len(set(cfg['taxon_order']))==4
    for p in projects:validate(p)
    fig,axes=plt.subplots(2,2,figsize=cfg['figure_inches'],sharex=True,sharey=True)
    xmin=min(p['bins'][0]['low'] for p in projects);xmax=max(p['bins'][-1]['high'] for p in projects)+1
    ymax=max(b['count'] for p in projects for b in p['bins'])
    for ax,p in zip(axes.flat,projects):
        bins=p['bins'];color=cfg['colors'][p['project_type']]
        ax.bar([b['low'] for b in bins],[b['count'] for b in bins],
               width=[b['high']-b['low']+1 for b in bins],align='edge',color=color,edgecolor='white',linewidth=.6)
        mean=p['bases']/p['scaffolds'];ax.axvline(mean,color='#222222',ls='--',lw=1.3)
        ax.set(xscale='log',yscale='log',xlim=(xmin,xmax),ylim=(.8,ymax*2),
               title=f"{p['name']} — {p['project_type'].replace(' Analysis','')}\n"
                     f"{p['scaffolds']:,} scaffolds · mean {mean:,.0f} nt · upper bound {bins[-1]['high']:,} nt")
        ax.title.set_fontsize(10);ax.spines[['top','right']].set_visible(False)
        ax.set_axisbelow(True);ax.grid(axis='y',color='#e0e5eb',linewidth=.7)
        ax.xaxis.set_major_locator(LogLocator(base=10));ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:,.0f}'))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:,.0f}'))
    for ax in axes[-1]:ax.set_xlabel('Scaffold length (nt; log scale)')
    for ax in axes[:,0]:ax.set_ylabel('Scaffolds per IMG bin (log scale)')
    fig.suptitle(cfg['title'],fontsize=15,fontweight='bold',y=.98)
    fig.text(.5,.925,cfg['subtitle'],ha='center',fontsize=11)
    fig.text(.5,.025,cfg['footer'],
             ha='center',fontsize=9,color='#444444')
    fig.tight_layout(rect=(0,.10,1,.89));out=Path(cfg['output_png']);out.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(out,dpi=cfg['dpi'],facecolor='white');plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True)
    run(json.loads(p.parse_args().config.read_text()))
