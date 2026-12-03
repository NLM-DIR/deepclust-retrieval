#!/usr/bin/env python3
"""Build and plot a domain-colored maximum-score spanning tree of a protein set."""
import argparse
import csv
import json
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['svg.fonttype'] = 'none'
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
for name in ('scores','proteins','output','edges'):
    p.add_argument('--'+name,type=Path,required=True)
p.add_argument('--cog-id',required=True)
p.add_argument('--graphviz',help='Graphviz layout executable when no SVG coordinates are supplied')
p.add_argument('--layout-seed',type=int,help='Graphviz layout seed when no SVG coordinates are supplied')
p.add_argument('--coordinates-svg',type=Path,help='Reuse ordered node positions from an existing generated SVG')
p.add_argument('--node-kind',choices=['proteins','domain entries'],default='proteins')
p.add_argument('--reuse-edges',action='store_true')
p.add_argument('--overwrite',action='store_true')
a=p.parse_args()
if (a.output.exists() and not a.overwrite) or (a.edges.exists() and not a.reuse_edges):raise FileExistsError('Output exists')
if a.reuse_edges and not a.edges.is_file():raise FileNotFoundError('Requested existing edge table is missing')
if a.coordinates_svg is None and (a.graphviz is None or a.layout_seed is None):raise ValueError('Supply coordinates SVG or both Graphviz and layout seed')
nodes=json.loads(a.proteins.read_text());ids=[x['id'] for x in nodes];n=len(ids);index={v:i for i,v in enumerate(ids)}
if len(index)!=n:raise ValueError('Duplicate accessions')
m=np.memmap(a.scores,dtype='<u2',mode='r',shape=(n,n))
if a.reuse_edges:
    with a.edges.open() as f:previous=list(csv.DictReader(f,delimiter='\t'))
    selected=[]
    for row in previous:
        x=index[row['protein_a']];y=index[row['protein_b']];xy=int(row['a_to_b_bits']);yx=int(row['b_to_a_bits'])
        if xy!=int(m[x,y]) or yx!=int(m[y,x]):raise ValueError('Existing edge score differs from input matrix')
        selected.append((x,y,xy,yx))
else:
    # Stable lexical ordering makes equal-score edge choices reproducible.
    order=np.array(sorted(range(n),key=lambda k:ids[k]),dtype=np.int32);i,j=np.triu_indices(n,1);u=order[i];v=order[j]
    sums=m[u,v].astype(np.int32)+m[v,u].astype(np.int32);ranking=np.argsort(-sums,kind='stable');parent=np.arange(n,dtype=np.int32);size=np.ones(n,dtype=np.int32)
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=int(parent[x])
        return x
    selected=[]
    for k in ranking:
        x=int(u[k]);y=int(v[k]);a0=find(x);b0=find(y)
        if a0==b0:continue
        if size[a0]<size[b0]:a0,b0=b0,a0
        parent[b0]=a0;size[a0]+=size[b0];selected.append((x,y,int(m[x,y]),int(m[y,x])))
        if len(selected)==n-1:break
if len(selected)!=n-1:raise ValueError('Expected n−1 edges')
G=nx.Graph();G.add_nodes_from(range(n));G.add_edges_from((x,y) for x,y,_,_ in selected)
if not nx.is_tree(G):raise ValueError('Result is not a connected tree')
if not a.reuse_edges:
    with a.edges.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['protein_a','protein_b','a_to_b_bits','b_to_a_bits','mean_bits'])
        for x,y,xy,yx in selected:w.writerow([ids[x],ids[y],xy,yx,(xy+yx)/2])
print('proteins',n,'links',len(selected),'components',nx.number_connected_components(G),'mean-score sum',sum((x+y)/2 for _,_,x,y in selected),flush=True)
if a.coordinates_svg is not None:
    root=ET.parse(a.coordinates_svg).getroot();ns={'s':'http://www.w3.org/2000/svg'}
    group=next((v for v in root.iter() if v.get('id')=='PathCollection_1'),None)
    if group is None:raise ValueError('Node collection missing from coordinate SVG')
    uses=group.findall('.//s:use',ns)
    if len(uses)!=n:raise ValueError('Coordinate SVG node count differs from protein count')
    points=np.array([(float(v.get('x')),-float(v.get('y'))) for v in uses])
    print('Reusing ordered node positions from',a.coordinates_svg,flush=True)
else:
    dot=['graph G {','graph [start="'+str(a.layout_seed)+'"];','node [shape=point];']
    dot.extend(f'n{k};' for k in range(n));dot.extend(f'n{x} -- n{y};' for x,y,_,_ in selected);dot.append('}')
    proc=subprocess.run([a.graphviz,'-Tplain'],input='\n'.join(dot),text=True,capture_output=True)
    if proc.returncode:raise RuntimeError('Graph layout failed: '+proc.stderr.strip())
    coords={}
    for line in proc.stdout.splitlines():
        c=line.split()
        if c and c[0]=='node':coords[int(c[1][1:])]=(float(c[2]),float(c[3]))
    if len(coords)!=n:raise ValueError('Graphviz did not return every coordinate')
    points=np.array([coords[k] for k in range(n)])
segments=np.array([[points[x],points[y]] for x,y,_,_ in selected])
colors={'Archaea':'#914bb4','Bacteria':'#16867e','Other or unassigned':'#8b9599'}
def domain(node):
    return next((t['name'] for t in node['lineage'] if t.get('rank') in ('domain','superkingdom') and t['name'] in ('Archaea','Bacteria')),'Other or unassigned')
domains=[domain(v) for v in nodes]
fig,ax=plt.subplots(figsize=(17,12),facecolor='white');ax.set_aspect('equal');ax.axis('off')
ax.add_collection(LineCollection(segments,colors='#a5b4ba',linewidths=.42,alpha=.65,zorder=1));ax.scatter(points[:,0],points[:,1],s=4,c=[colors[d] for d in domains],alpha=.9,linewidths=0,zorder=2)
ax.autoscale_view();ax.margins(.07);fig.suptitle(a.cog_id+': maximum-score single-linkage tree',fontsize=17,fontweight='bold',x=.04,ha='left');fig.text(.04,.925,f'{n:,} {a.node_kind} · {n-1:,} undirected links · one connected component',fontsize=10);fig.text(.04,.90,'Edge score = mean of the two directional bit scores. Links are added in descending score order only when they join separate groups.',fontsize=9,color='#445d68')
legend=[Line2D([0],[0],marker='o',color='w',markerfacecolor=colors[d],markersize=7,label=d+' ('+str(domains.count(d))+')') for d in colors if domains.count(d)]
legend.append(Line2D([0],[0],color='#a5b4ba',lw=1,label='Tree link'));fig.legend(handles=legend,loc='lower center',ncol=len(legend),frameon=False,fontsize=9);fig.text(.04,.035,'Node positions are a graph layout, not sequence distances; tree edges are selected from this protein set.',fontsize=8,color='#526c77');fig.savefig(a.output,dpi=180,facecolor='white',bbox_inches='tight')
if a.output.suffix.lower()=='.svg':
    svg=a.output.read_text();a.output.write_text('\n'.join(line.rstrip() for line in svg.split('\n')))
print('domain counts:',{d:domains.count(d) for d in colors},flush=True);print('wrote',a.output,flush=True)
