#!/usr/bin/env python3
"""Plot a directed COG graph with exactly one best non-self hit per protein."""
import argparse
import csv
import json
import math
from decimal import Decimal
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle

p=argparse.ArgumentParser(description=__doc__)
for name in ('scores','hits','proteins','output','edges','source','target'):
    p.add_argument('--'+name,type=Path if name not in ('source','target') else str,required=True)
p.add_argument('--layout-seed',type=int,required=True)
p.add_argument('--layout-iterations',type=int,required=True)
p.add_argument('--overwrite',action='store_true')
a=p.parse_args()
if (a.output.exists() or a.edges.exists()) and not a.overwrite:raise FileExistsError('Output exists')
nodes=json.loads(a.proteins.read_text());ids=[v['id'] for v in nodes];n=len(ids);ix={v:i for i,v in enumerate(ids)}
if len(ix)!=n or a.source not in ix or a.target not in ix:raise ValueError('Duplicate or missing protein IDs')
m=np.memmap(a.scores,dtype='<u2',mode='r',shape=(n,n));top=[];candidates=[]
for i in range(n):
    row=m[i].copy();row[i]=0;score=int(row.max());hits=set(map(int,np.flatnonzero(row==score)));hits.discard(i)
    if not hits:raise ValueError('No non-self hit for '+ids[i])
    top.append(score);candidates.append(hits)
choices=[[] for _ in range(n)]
with a.hits.open() as f:
    for line in f:
        c=line.rstrip('\n').split('\t');i=ix[c[0]];j=ix[c[1]]
        if j in candidates[i]:
            # Bit scores are already the query maximum; remaining tie breakers
            # are E-value, longer alignment, higher identity, then accession.
            choices[i].append((Decimal(c[2]),-int(c[5]),-Decimal(c[4]),ids[j],j,c))
G=nx.DiGraph();G.add_nodes_from(sorted(ids));chosen={}
for i in sorted(range(n),key=lambda i:ids[i]):
    if len(choices[i])!=len(candidates[i]):raise ValueError('Missing candidate for '+ids[i])
    _,_,_,_,j,columns=min(choices[i]);G.add_edge(ids[i],ids[j]);chosen[ids[i]]=columns
if G.number_of_edges()!=n or any(G.out_degree(v)!=1 for v in G):raise ValueError('Expected exactly one outgoing edge per protein')
components=sorted((sorted(c) for c in nx.weakly_connected_components(G)),key=lambda c:c[0]);membership={v:k for k,c in enumerate(components) for v in c};src_i=membership[a.source];dst_i=membership[a.target];same=src_i==dst_i
with a.edges.open('w' if a.overwrite else 'x',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['query','best_hit','bitscore','evalue','alignment_length','percent_identity','weak_component'])
    for v in sorted(ids):
        c=chosen[v];w.writerow([v,c[1],c[3],c[2],c[5],c[4],membership[v]+1])
print('proteins',n,'directed links',G.number_of_edges(),'weak components',len(components),'largest',max(map(len,components)),'source size',len(components[src_i]),'target size',len(components[dst_i]),'same component',same,'source reaches target',nx.has_path(G,a.source,a.target),'target reaches source',nx.has_path(G,a.target,a.source),flush=True)
# Each weak component has its own cell; spacing between cells has no meaning.
cols=math.ceil(math.sqrt(len(components)));rows=math.ceil(len(components)/cols)
fig=plt.figure(figsize=(19,13),facecolor='white');ax=fig.add_axes([.02,.07,.64,.84]);ax.set_xlim(0,cols);ax.set_ylim(rows,0);ax.set_aspect('equal');ax.axis('off')
positions={};seg=[];points=[];group_colors=[]
for k,comp in enumerate(components):
    col=k%cols;row=k//cols;sub=G.subgraph(comp);layout=nx.spring_layout(sub.to_undirected(),seed=a.layout_seed,iterations=a.layout_iterations,scale=.37)
    if k in (src_i,dst_i):ax.add_patch(Rectangle((col+.025,row+.025),.95,.95,facecolor='#ffe3dd' if k==src_i else '#dcecff',edgecolor='#b6432d' if k==src_i else '#2667a5',linewidth=.9,zorder=0))
    for node in comp:
        q=layout[node];positions[node]=(col+.5+q[0],row+.5+q[1]);points.append(positions[node]);group_colors.append('#b33225' if k==src_i else '#195fad' if k==dst_i else '#485d69')
    for u,v in sub.edges():seg.append((positions[u],positions[v]))
ax.add_collection(LineCollection(seg,colors='#718693',linewidths=.27,alpha=.7,zorder=1));pts=np.asarray(points);ax.scatter(pts[:,0],pts[:,1],s=2,c=group_colors,zorder=2,rasterized=True)
# Small arrowheads show the direction of every link in the overview.
segs=np.asarray(seg);delta=segs[:,1]-segs[:,0];norm=np.hypot(delta[:,0],delta[:,1]);valid=norm>0
starts=segs[valid,0]+delta[valid]*.58;arrows=delta[valid]/norm[valid,None]*.10
ax.quiver(starts[:,0],starts[:,1],arrows[:,0],arrows[:,1],angles='xy',scale_units='xy',scale=1,width=.002,headwidth=3,headlength=4,color='#607681',alpha=.7,zorder=1)

def draw_component(box,component_index,focus,color,title):
    panel=fig.add_axes(box);panel.set_title(title,loc='left',fontsize=11,fontweight='bold');panel.axis('off');comp=components[component_index];sub=G.subgraph(comp);pos=nx.spring_layout(sub.to_undirected(),seed=a.layout_seed,iterations=a.layout_iterations,scale=1)
    nx.draw_networkx_edges(sub,pos,ax=panel,arrows=True,arrowstyle='-|>',arrowsize=10,node_size=105,edge_color='#7a8c96',width=.8,connectionstyle='arc3,rad=0.12')
    nx.draw_networkx_nodes(sub,pos,ax=panel,nodelist=[v for v in comp if v!=focus],node_size=70,node_color='#c2ced3',edgecolors='#66808a',linewidths=.5)
    nx.draw_networkx_nodes(sub,pos,ax=panel,nodelist=[focus],node_size=190,node_color=color,edgecolors='white',linewidths=1.3)
    nx.draw_networkx_labels(sub,pos,ax=panel,labels={focus:focus},font_size=8,font_weight='bold',bbox={'facecolor':'white','edgecolor':'none','alpha':.85,'pad':1})
    panel.margins(x=.45,y=.28)
    panel.text(.02,.02,f'{len(comp)} proteins · {sub.number_of_edges()} directed links',transform=panel.transAxes,fontsize=8,color='#536b75')

draw_component([.69,.53,.28,.25],src_i,a.source,'#b33225','Source component')
draw_component([.69,.16,.28,.25],dst_i,a.target,'#195fad','Target component')
fig.suptitle('COG1061: one directed best hit per protein',fontsize=17,fontweight='bold',x=.04,ha='left')
fig.text(.035,.94,f'{n:,} proteins · {G.number_of_edges():,} directed links · {len(components):,} weakly connected components · largest {max(map(len,components))}',fontsize=11)
fig.text(.035,.915,'Each cell is a separate component; cells are ordered by their first accession. Arrows run from query to its highest-scoring non-self hit.',fontsize=9,color='#445d68')
fig.text(.69,.90,'CONNECTED' if same else 'NOT CONNECTED',color='#1c6f46' if same else '#a22922',fontsize=15,fontweight='bold')
fig.text(.69,.875,f'{a.source} → {a.target}: '+('reachable' if nx.has_path(G,a.source,a.target) else 'not reachable'),fontsize=8)
fig.text(.69,.855,f'{a.target} → {a.source}: '+('reachable' if nx.has_path(G,a.target,a.source) else 'not reachable'),fontsize=8)
fig.text(.035,.025,'No score or E-value cutoff. Ties: lowest E-value, longest alignment, highest identity, then first accession alphabetically. Links are not original COG edges.',fontsize=8,color='#526c77')
fig.savefig(a.output,dpi=200,facecolor='white');print('wrote PNG',a.output,'and edge table',a.edges,flush=True)
