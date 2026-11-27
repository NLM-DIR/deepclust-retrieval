#!/usr/bin/env python3
"""Close triangles once for directly selected spanning-tree links and plot them."""
import argparse
import csv
import itertools
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
for k in ('scores','proteins','tree-edges','coordinates','output','edges'):
    p.add_argument('--'+k,type=Path,required=True)
for k in ('source','target'):
    p.add_argument('--'+k,required=True)
a=p.parse_args()
if a.output.exists() or a.edges.exists():raise FileExistsError('Output exists')
nodes=json.loads(a.proteins.read_text());ids=[v['id'] for v in nodes];n=len(ids);ix={v:i for i,v in enumerate(ids)}
if len(ix)!=n or a.source not in ix or a.target not in ix:raise ValueError('Duplicate or missing protein IDs')
m=np.memmap(a.scores,dtype='<u2',mode='r',shape=(n,n))
with a.tree_edges.open() as f:base_rows=list(csv.DictReader(f,delimiter='\t'))
base=nx.Graph();base.add_nodes_from(ids)
for row in base_rows:
    u,v=row['protein_a'],row['protein_b'];i,j=ix[u],ix[v]
    if int(row['a_to_b_bits'])!=int(m[i,j]) or int(row['b_to_a_bits'])!=int(m[j,i]):raise ValueError('Base edge score mismatch')
    base.add_edge(u,v)
if len(base_rows)!=n-1 or not nx.is_tree(base):raise ValueError('Base links do not form a spanning tree')
added=set()
for center in sorted(base.nodes):
    for u,v in itertools.combinations(sorted(base.neighbors(center)),2):
        if not base.has_edge(u,v):added.add((u,v))
# Do not recursively close wedges introduced by the added links.
graph=base.copy();graph.add_edges_from(sorted(added));path=nx.shortest_path(graph,a.source,a.target);path_edges={tuple(sorted((u,v))) for u,v in zip(path,path[1:])}
with a.coordinates.open() as f:cr=list(csv.DictReader(f,delimiter='\t'))
if [v['protein_id'] for v in cr]!=ids:raise ValueError('Coordinate protein order mismatch')
xy={r['protein_id']:(float(r['x']),float(r['y'])) for r in cr}
base_pairs=[tuple(sorted((u,v))) for u,v in base.edges()];all_pairs=sorted(set(base_pairs)|added);count_below=0;total=0
with a.edges.open('x',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['protein_a','protein_b','a_to_b_bits','b_to_a_bits','mean_bits','link_type','on_selected_path'])
    for u,v in all_pairs:
        i,j=ix[u],ix[v];uv=int(m[i,j]);vu=int(m[j,i]);mean=(uv+vu)/2;total+=mean
        if mean<37:count_below+=1
        w.writerow([u,v,uv,vu,mean,'triangle_completion' if (u,v) in added else 'tree',int((u,v) in path_edges)])
segments_base=np.array([[xy[u],xy[v]] for u,v in base_pairs]);segments_added=np.array([[xy[u],xy[v]] for u,v in sorted(added)]);segments_path=np.array([[xy[u],xy[v]] for u,v in zip(path,path[1:])]);points=np.array([xy[v] for v in ids]);fig,ax=plt.subplots(figsize=(16,11),facecolor='white');ax.set_aspect('equal');ax.axis('off');ax.add_collection(LineCollection(segments_added,colors='#3886ab',linewidths=.35,alpha=.22,zorder=1));ax.add_collection(LineCollection(segments_base,colors='#687d87',linewidths=.45,alpha=.55,zorder=2));ax.add_collection(LineCollection(segments_path,colors='#ec811a',linewidths=2,alpha=.95,zorder=3));ax.scatter(points[:,0],points[:,1],s=4,c='#415b67',linewidths=0,zorder=4);ax.scatter([xy[v][0] for v in path],[xy[v][1] for v in path],s=14,c='#ec811a',edgecolors='white',linewidths=.2,zorder=5)
for v,color,va in [(a.source,'#b52c25','bottom'),(a.target,'#1c67aa','top')]:
    x,y=xy[v];ax.scatter([x],[y],s=100,c=color,edgecolors='white',linewidths=1,zorder=6);ax.annotate(v,(x,y),xytext=(7,7 if va=='bottom' else -9),textcoords='offset points',fontsize=9,fontweight='bold',color=color,ha='left',va=va,bbox={'facecolor':'white','edgecolor':'none','alpha':.85,'pad':1},zorder=7)
ax.autoscale_view();ax.margins(.07);fig.suptitle('COG1061: strongest-first links and one-pass triangles',fontsize=16,fontweight='bold',x=.04,ha='left');fig.text(.04,.925,f'{n:,} proteins · {len(all_pairs):,} undirected links · one connected component · highlighted path: {len(path)-1} links',fontsize=10);fig.text(.04,.90,f'{base.number_of_edges():,} strongest-first tree links + {len(added):,} triangle-completion links; completion is applied only to directly selected tree links.',fontsize=9,color='#445d68');fig.legend(handles=[Line2D([0],[0],color='#687d87',lw=1,label='Strongest-first tree'),Line2D([0],[0],color='#3886ab',lw=1,label='Triangle completion'),Line2D([0],[0],color='#ec811a',lw=2,label='Selected protein path'),Line2D([0],[0],marker='o',color='w',markerfacecolor='#b52c25',markersize=8,label=a.source),Line2D([0],[0],marker='o',color='w',markerfacecolor='#1c67aa',markersize=8,label=a.target)],loc='lower center',ncol=5,frameon=False,fontsize=8);fig.text(.04,.035,'Triangle completion uses original tree links only, not longer paths or added links. Positions come from the existing 2-D score layout.',fontsize=8,color='#526c77');fig.savefig(a.output,dpi=180,facecolor='white',bbox_inches='tight');print('proteins',n,'tree links',base.number_of_edges(),'added direct-triangle links',len(added),'total',len(all_pairs),'components',nx.number_connected_components(graph),'mean-score sum',total,'links below 37',count_below,'source-target path links',len(path)-1,flush=True);print('path:', ' → '.join(path),flush=True);print('wrote',a.output,'and',a.edges,flush=True)
