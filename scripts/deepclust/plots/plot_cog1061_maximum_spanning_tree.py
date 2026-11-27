#!/usr/bin/env python3
"""Build and plot a maximum-score undirected spanning tree of a COG."""
import argparse
import csv
import json
import subprocess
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
for name in ('source','target','graphviz'):
    p.add_argument('--'+name,required=True)
p.add_argument('--layout-seed',type=int,required=True)
p.add_argument('--reuse-edges',action='store_true')
a=p.parse_args()
if a.output.exists() or (a.edges.exists() and not a.reuse_edges):raise FileExistsError('Output exists')
if a.reuse_edges and not a.edges.is_file():raise FileNotFoundError('Requested existing edge table is missing')
nodes=json.loads(a.proteins.read_text());ids=[x['id'] for x in nodes];n=len(ids);index={v:i for i,v in enumerate(ids)}
if len(index)!=n or a.source not in index or a.target not in index:raise ValueError('Duplicate or missing accessions')
m=np.memmap(a.scores,dtype='<u2',mode='r',shape=(n,n))
if a.reuse_edges:
    with a.edges.open() as f:
        previous=list(csv.DictReader(f,delimiter='\t'))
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
if len(selected)!=n-1:raise RuntimeError('No spanning tree')
G=nx.Graph();G.add_nodes_from(range(n));G.add_edges_from((x,y) for x,y,_,_ in selected)
if not nx.is_tree(G):raise ValueError('Result is not a connected tree')
path=nx.shortest_path(G,index[a.source],index[a.target]);path_pairs={tuple(sorted((x,y))) for x,y in zip(path,path[1:])}
print('proteins',n,'links',len(selected),'components',nx.number_connected_components(G),'mean-score sum',sum((x+y)/2 for _,_,x,y in selected),'min selected score',min((x+y)/2 for _,_,x,y in selected),'path links',len(path)-1,flush=True)
if not a.reuse_edges:
    with a.edges.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['protein_a','protein_b','a_to_b_bits','b_to_a_bits','mean_bits','on_selected_path'])
        for x,y,xy,yx in selected:w.writerow([ids[x],ids[y],xy,yx,(xy+yx)/2,int(tuple(sorted((x,y))) in path_pairs)])
else:
    if any(bool(int(row['on_selected_path'])) != (tuple(sorted((index[row['protein_a']],index[row['protein_b']]))) in path_pairs) for row in previous):raise ValueError('Existing path markers differ from requested endpoints')
# Graphviz reads and returns layout via pipes: no per-node temporary files.
dot=['graph G {','graph [start="'+str(a.layout_seed)+'"];','node [shape=point];']
dot.extend(f'n{k};' for k in range(n));dot.extend(f'n{x} -- n{y};' for x,y,_,_ in selected);dot.append('}')
print('Calculating graph layout with',a.graphviz,flush=True)
proc=subprocess.run([a.graphviz,'-Tplain'],input='\n'.join(dot),text=True,capture_output=True)
if proc.returncode:raise RuntimeError('Graph layout failed: '+proc.stderr.strip())
coords={}
for line in proc.stdout.splitlines():
    c=line.split()
    if c and c[0]=='node':coords[int(c[1][1:])]=(float(c[2]),float(c[3]))
if len(coords)!=n:raise ValueError('Graphviz did not return every coordinate')
points=np.array([coords[k] for k in range(n)]);segments=np.array([[points[x],points[y]] for x,y,_,_ in selected]);active=np.array([tuple(sorted((x,y))) in path_pairs for x,y,_,_ in selected])
fig,ax=plt.subplots(figsize=(17,12),facecolor='white');ax.set_aspect('equal');ax.axis('off');ax.add_collection(LineCollection(segments[~active],colors='#a5b4ba',linewidths=.42,alpha=.65,zorder=1));ax.add_collection(LineCollection(segments[active],colors='#ed851d',linewidths=2.0,alpha=.95,zorder=2));ax.scatter(points[:,0],points[:,1],s=4,c='#536b77',alpha=.85,linewidths=0,zorder=3);ax.scatter(points[path,0],points[path,1],s=13,c='#e88923',edgecolors='white',linewidths=.2,zorder=4)
for acc,color,va in [(a.source,'#b52c25','bottom'),(a.target,'#1c67aa','top')]:
    k=index[acc];ax.scatter([points[k,0]],[points[k,1]],s=110,c=color,edgecolors='white',linewidths=1.2,zorder=5);ax.annotate(acc,points[k],xytext=(7,7 if va=='bottom' else -9),textcoords='offset points',fontsize=9,fontweight='bold',color=color,ha='left',va=va,bbox={'facecolor':'white','edgecolor':'none','alpha':.85,'pad':1},zorder=6)
ax.autoscale_view();ax.margins(.07);fig.suptitle('COG1061: maximum-score single-linkage tree',fontsize=17,fontweight='bold',x=.04,ha='left');fig.text(.04,.925,f'{n:,} proteins · {n-1:,} links · one connected component · path between highlighted proteins: {len(path)-1} links',fontsize=10);fig.text(.04,.90,'Edge score = mean of the two directional bit scores. Links are added in descending score order only when they join separate groups.',fontsize=9,color='#445d68');fig.legend(handles=[Line2D([0],[0],color='#a5b4ba',lw=1,label='Tree link'),Line2D([0],[0],color='#ed851d',lw=2,label='Path between selected proteins'),Line2D([0],[0],marker='o',color='w',markerfacecolor='#b52c25',markersize=8,label=a.source),Line2D([0],[0],marker='o',color='w',markerfacecolor='#1c67aa',markersize=8,label=a.target)],loc='lower center',ncol=4,frameon=False,fontsize=9);fig.text(.04,.035,'Node positions are a graph layout, not sequence distances; tree edges are selected from this COG, not original COG construction links.',fontsize=8,color='#526c77');fig.savefig(a.output,dpi=180,facecolor='white',bbox_inches='tight');print('path accessions:', ' → '.join(ids[k] for k in path),flush=True);print('wrote',a.output,'and',a.edges,flush=True)
