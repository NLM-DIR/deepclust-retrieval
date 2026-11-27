#!/usr/bin/env python3
"""Lay out an observed sequence-similarity graph with Fruchterman-Reingold."""
import argparse,csv,json,time
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.sparse import coo_matrix
from networkx.drawing.layout import _sparse_fruchterman_reingold
p=argparse.ArgumentParser(description=__doc__)
for k in ('significance','proteins','output','summary'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--max-evalue',type=float,required=True);p.add_argument('--iterations',type=int,required=True);p.add_argument('--seed',type=int,required=True)
a=p.parse_args();start=time.monotonic();nodes=json.loads(a.proteins.read_text());n=len(nodes)
if a.output.exists() or a.summary.exists():raise FileExistsError('Output exists')
s=np.fromfile(a.significance,dtype='<f4');i,j=np.triu_indices(n,1)
if len(s)!=len(i):raise ValueError('Incorrect pair matrix size')
cutoff=-np.log10(a.max_evalue);mask=s>=cutoff;i=i[mask];j=j[mask];v=s[mask];finite=v[np.isfinite(v)]
if not len(finite):raise ValueError('No finite retained significance')
# MMseqs reported E=0 underflows; treat as the strongest finite value for layout.
strongest=float(finite.max());v=np.where(np.isinf(v),strongest,v);v=(v/strongest).astype(np.float32)
g=coo_matrix((np.concatenate([v,v]),(np.concatenate([i,j]),np.concatenate([j,i]))),shape=(n,n)).tocsr()
print('Laying out',n,'proteins and',len(v),'observed links; up to',a.iterations,'iterations',flush=True)
xy=_sparse_fruchterman_reingold(g,iterations=a.iterations,seed=a.seed);xy=nx.drawing.layout.rescale_layout(xy,scale=1)
if not np.isfinite(xy).all():raise ValueError('Nonfinite layout coordinates')
with a.output.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['protein_id','x','y']);w.writerows((r['id'],format(float(v[0]),'.9g'),format(float(v[1]),'.9g')) for r,v in zip(nodes,xy))
summary={'method':'NetworkX sparse Fruchterman-Reingold','networkx_version':nx.__version__,'proteins':n,'layout_edges':len(v),'layout_max_evalue_both_directions':a.max_evalue,'maximum_iterations':a.iterations,'seed':a.seed,'edge_attraction':'minimum directional -log10(E), divided by maximum finite retained value; E=0 assigned that maximum for layout only','seconds':round(time.monotonic()-start,2)}
a.summary.write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True)
