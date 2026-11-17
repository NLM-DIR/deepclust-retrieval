#!/usr/bin/env python3
"""Plot the exact-two-model groups already counted in consolidated evidence."""
import argparse
from collections import Counter
import hashlib
import html
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, to_hex
from matplotlib.path import Path as PlotPath
from matplotlib.patches import PathPatch
import numpy as np


def prepare(evidence, key, model_path):
    record = json.loads(evidence.read_text())['records'][key]
    if hashlib.sha256(model_path.read_bytes()).hexdigest() != record['model']['sha256']:
        raise ValueError('Model library differs from counted run')
    names = [line.split()[1] for line in model_path.read_text().splitlines() if line.startswith('NAME ')]
    pairs = record['exact_two_model_pairs']['counts']
    partners, proteins = Counter(), Counter()
    seen = set()
    for row in pairs:
        a, b, n = row['model_a'], row['model_b'], row['unique_proteins']
        pair = frozenset((a, b))
        if len(pair) != 2 or pair in seen or a not in names or b not in names or n <= 0:
            raise ValueError('Invalid exact model pair')
        seen.add(pair)
        for name in pair:
            partners[name] += 1
            proteins[name] += n
    expected = next(x['unique_proteins'] for x in record['multiplicity'] if x['distinct_models'] == 2)
    if sum(r['unique_proteins'] for r in pairs) != expected or sum(partners.values()) != 2 * len(pairs) or sum(proteins.values()) != 2 * expected:
        raise ValueError('Pair totals do not reconcile')
    nodes = [dict(model=n, partners=partners[n], proteins=proteins[n]) for n in names]
    return nodes, pairs, expected


def draw(nodes, pairs, total, png, web, title='HMM links from proteins matching exactly two models', scope_note=None):
    size = len(nodes)
    positions = {r['model']: np.array([math.cos(t), math.sin(t)]) for r, t in
                 zip(nodes, np.linspace(math.pi / 2, math.pi / 2 - 2 * math.pi, size, endpoint=False))}
    norm = LogNorm(vmin=1, vmax=max(r['unique_proteins'] for r in pairs))
    cmap = matplotlib.colormaps['viridis']
    fig, ax = plt.subplots(figsize=(18, 18))
    fig.subplots_adjust(left=.07, right=.93, bottom=.10, top=.90)
    for row in sorted(pairs, key=lambda r: r['unique_proteins']):
        a, b = positions[row['model_a']], positions[row['model_b']]
        v = float(norm(row['unique_proteins']))
        path = PlotPath([a, a * .35, b * .35, b], [PlotPath.MOVETO, PlotPath.CURVE4, PlotPath.CURVE4, PlotPath.CURVE4])
        # Opacity must remain 1: alpha blending changes the displayed color and
        # invalidates the opaque colorbar, particularly where edges cross.
        ax.add_patch(PathPatch(path, facecolor='none', edgecolor=cmap(v), lw=.6 + 2.85 * v**2, alpha=1, zorder=1))
    for node in nodes:
        xy = positions[node['model']]
        angle = math.degrees(math.atan2(xy[1], xy[0]))
        right = xy[0] >= 0
        ax.scatter(*xy, s=18 + 2 * node['partners'], color='#234b70' if node['partners'] else '#b5b5b5', edgecolor='white', linewidth=.5, zorder=3)
        ax.text(*(xy * 1.035), f"{node['model']} ({node['partners']})", rotation=angle if right else angle + 180,
                ha='left' if right else 'right', va='center', rotation_mode='anchor', fontsize=9.5, color='#162d40')
    ax.set(xlim=(-1.39, 1.39), ylim=(-1.39, 1.39), aspect='equal')
    ax.axis('off')
    fig.suptitle(title, fontsize=23, y=.965, fontweight='bold')
    fig.text(.5, .938, f'{size} models · {len(pairs):,} nonzero pairs · {total:,} unique proteins', ha='center', fontsize=14)
    fig.text(.5, .918, 'Node label: model (number of distinct partners) · all nonzero links shown', ha='center', fontsize=12)
    cax = fig.add_axes([.24, .065, .52, .016])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal')
    ticks = [10**i for i in range(int(math.log10(norm.vmax)) + 1)]
    if ticks[-1] != norm.vmax: ticks.append(int(norm.vmax))
    cb.set_ticks(ticks)
    cb.set_ticklabels([f'{n:,}' for n in ticks])
    cb.set_label('Proteins in the exact pair (logarithmic color scale; thicker lines mean more proteins)', fontsize=11)
    footnote=scope_note or 'GA-filtered full-cluster hits. Proteins matching ≥3 models are excluded. Counts use unchanged protein accessions.'
    fig.text(.5, .025, footnote, ha='center', fontsize=10)
    fig.savefig(png, dpi=200, facecolor='white')
    plt.close(fig)

    # Standalone HTML: no remote libraries, services or external assets.
    svg = []
    for row in sorted(pairs, key=lambda r: r['unique_proteins']):
        a, b = positions[row['model_a']], positions[row['model_b']]
        xy = lambda p: (700 + p[0] * 470, 700 - p[1] * 470)
        x1,y1=xy(a); x2,y2=xy(b); c1x,c1y=xy(a*.35); c2x,c2y=xy(b*.35)
        v=float(norm(row['unique_proteins'])); color=to_hex(cmap(v)); width=1.2+5.4*v*v
        title=f"{row['model_a']} ↔ {row['model_b']}: {row['unique_proteins']:,} proteins"
        svg.append(f'<path class="edge" data-a="{html.escape(row["model_a"])}" data-b="{html.escape(row["model_b"])}" data-count="{row["unique_proteins"]}" d="M{x1},{y1} C{c1x},{c1y} {c2x},{c2y} {x2},{y2}" stroke="{color}" stroke-width="{width}" opacity="1"><title>{html.escape(title)}</title></path>')
    for node in nodes:
        x,y=positions[node['model']]; angle=math.degrees(math.atan2(y,x)); right=x>=0
        px,py=700+x*470,700-y*470; lx,ly=700+x*490,700-y*490
        rotation=-angle if right else 180-angle
        title=f"{node['model']}: {node['partners']} distinct partners; {node['proteins']:,} proteins in exact pairs"
        svg.append(f'<g class="node" data-model="{html.escape(node["model"])}"><title>{html.escape(title)}</title><circle cx="{px}" cy="{py}" r="{4+node["partners"]*.08}"/><text x="{lx}" y="{ly}" transform="rotate({rotation} {lx} {ly})" text-anchor="{"start" if right else "end"}" dominant-baseline="middle">{html.escape(node["model"])} ({node["partners"]})</text></g>')
    payload=json.dumps(dict(nodes=nodes,pairs=pairs,total=total)).replace('</','<\\/')
    stops=''.join(f'<stop offset="{i}%" stop-color="{to_hex(cmap(i/100))}"/>' for i in range(101))
    legend=f'<svg viewBox="0 0 1000 95" aria-label="Logarithmic edge color legend"><defs><linearGradient id="counts">{stops}</linearGradient></defs><rect x="25" y="8" width="950" height="22" fill="url(#counts)"/>'
    for n in ticks:
        x=25+950*float(norm(n));anchor='start' if n==ticks[0] else ('end' if n==ticks[-1] else 'middle')
        legend+=f'<text x="{x}" y="50" text-anchor="{anchor}" font-size="13">{n:,}</text>'
    legend+='<text x="500" y="80" text-anchor="middle" font-size="14">Proteins in exact pair · logarithmic color scale · fully opaque edges</text></svg>'
    template='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title><style>
body{font:15px system-ui,sans-serif;color:#183044;margin:24px;background:#f5f7fa}h1{font-size:25px;margin-bottom:8px}p{max-width:1100px;line-height:1.5}.layout{display:grid;grid-template-columns:minmax(600px,2fr) minmax(350px,1fr);gap:20px}svg{width:100%;background:white;border-radius:10px}.edge{fill:none;pointer-events:stroke}.edge:hover{stroke-width:7}.node{cursor:pointer;fill:#234b70}.node text{font-size:13px;fill:#162d40}.node:hover text{fill:#c7431d;font-weight:bold}select,button{font:inherit;padding:8px;margin:0 6px 10px 0}table{border-collapse:collapse;width:100%;background:white}th,td{padding:6px 10px;border-bottom:1px solid #ddd;text-align:left}td.num,th.num{text-align:right;font-variant-numeric:tabular-nums}thead{position:sticky;top:0;background:#e9eef3}tbody tr{cursor:pointer}tbody tr:hover{background:#e8f3fc}.scroll{max-height:70vh;overflow:auto}#details{font-weight:600;margin:8px 0 12px}@media(max-width:1000px){.layout{display:block}.scroll{max-height:55vh}}
</style><h1>__TITLE__</h1><p>__SCOPE__</p>
<p>All __N__ models and __E__ nonzero pairs are shown. Edges count unique protein accessions matching <b>exactly the two linked models</b>; proteins with three or more model hits are excluded. Edge color uses the logarithmic scale below, without transparency. Thicker edges indicate more proteins. Node labels show the number of distinct partners.</p>
<label for="model">Select a model: </label><select id="model"><option value="">All models</option></select><button id="reset">Reset</button>
<p>Click a model or its table row to inspect all its pair counts. Hover over an edge for the exact protein count. All results use the original GA cutoffs.</p>
<div class="layout"><div><svg viewBox="0 0 1400 1400" role="img" aria-label="Graph of exact two-model protein matches">__SVG__</svg>__LEGEND__</div><section><div id="details"></div><div class="scroll"><table><thead id="head"></thead><tbody id="body"></tbody></table></div></section></div>
<script>const data=__DATA__;const fmt=n=>n.toLocaleString('en-US');const select=document.getElementById('model');
data.nodes.slice().sort((a,b)=>a.model.localeCompare(b.model)).forEach(n=>{let o=document.createElement('option');o.value=n.model;o.textContent=n.model;select.append(o)});
function render(){const name=select.value;document.querySelectorAll('.edge').forEach(e=>{const hit=!name||e.dataset.a===name||e.dataset.b===name;e.style.display=hit?'':'none'});
let rows;if(name){const n=data.nodes.find(n=>n.model===name);document.getElementById('details').textContent=`${name}: ${n.partners} distinct partners; ${fmt(n.proteins)} proteins in exact pairs`;
document.getElementById('head').innerHTML='<tr><th>Partner model</th><th class="num">Proteins in exact pair</th></tr>';
rows=data.pairs.filter(r=>r.model_a===name||r.model_b===name).sort((a,b)=>b.unique_proteins-a.unique_proteins).map(r=>[r.model_a===name?r.model_b:r.model_a,r.unique_proteins]);
}else{document.getElementById('details').textContent=`${fmt(data.total)} proteins; ${data.pairs.length} nonzero pairs. Model counts sorted by distinct partners.`;
document.getElementById('head').innerHTML='<tr><th>Model</th><th class="num">Partners</th><th class="num">Proteins in exact pairs</th></tr>';
rows=data.nodes.slice().sort((a,b)=>b.partners-a.partners||b.proteins-a.proteins).map(n=>[n.model,n.partners,n.proteins]);}
const body=document.getElementById('body');body.replaceChildren();rows.forEach(values=>{const tr=document.createElement('tr');values.forEach((value,i)=>{const td=document.createElement('td');td.textContent=i?fmt(value):value;if(i)td.className='num';tr.append(td)});tr.onclick=()=>{select.value=values[0];render()};body.append(tr)});}
select.onchange=render;document.getElementById('reset').onclick=()=>{select.value='';render()};document.querySelectorAll('.node').forEach(n=>n.onclick=()=>{select.value=n.dataset.model;render()});render();</script></html>'''
    web.write_text(template.replace('__SVG__','\n'.join(svg)).replace('__DATA__',payload).replace('__LEGEND__',legend).replace('__N__',str(size)).replace('__E__',str(len(pairs))).replace('__TITLE__',html.escape(title)).replace('__SCOPE__',html.escape(footnote)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ['evidence','model','png','html','receipt']:p.add_argument('--'+flag,type=Path,required=True)
    p.add_argument('--evidence-key',required=True)
    args=p.parse_args()
    nodes,pairs,total=prepare(args.evidence,args.evidence_key,args.model)
    draw(nodes,pairs,total,args.png,args.html)
    args.receipt.write_text(json.dumps(dict(models=nodes,nonzero_pairs=len(pairs),exact_two_model_proteins=total,
        node_partner_sum=sum(r['partners'] for r in nodes),node_protein_sum=sum(r['proteins'] for r in nodes),
        png=str(args.png),html=str(args.html),all_nonzero_pairs_drawn=True,edge_scale='viridis(LogNorm(count, 1, maximum pair count)); opacity 1; width increases quadratically with log-normalized count'),indent=2)+'\n')

if __name__=='__main__':main()
