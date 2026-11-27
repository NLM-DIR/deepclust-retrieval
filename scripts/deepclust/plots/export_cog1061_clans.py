#!/usr/bin/env python3
"""Export bidirectionally filtered MMseqs2 E-values for CLANS_2."""
import argparse,json,time
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser(description=__doc__)
for x in ('hits','proteins','output','summary'):p.add_argument('--'+x,type=Path,required=True)
p.add_argument('--max-evalue',type=float,required=True)
a=p.parse_args();t=time.monotonic();nodes=json.loads(a.proteins.read_text());n=len(nodes);idx={p['id']:i for i,p in enumerate(nodes)}
if a.output.exists() or a.summary.exists():raise FileExistsError('Output already exists')
d=np.full((n,n),np.nan,dtype=np.float64);count=0
with a.hits.open() as f:
 for line in f:
  q,z,v,*_=line.split('\t',3);i=idx[q];j=idx[z]
  if not np.isnan(d[i,j]):raise ValueError('Duplicate directional pair')
  d[i,j]=float(v);count+=1
if count!=n*n or np.isnan(d).any():raise ValueError('Incomplete directional matrix')
count_pairs=0
with a.output.open('x') as out:
 # CLANS_2 registers IDs before discarding self-edges, preserving singletons.
 for x in nodes:out.write(f"{x['id']}\t{x['id']}\t1.0\n")
 for i in range(n):
  for j in np.flatnonzero((d[i,i+1:]<=a.max_evalue)&(d[i+1:,i]<=a.max_evalue))+i+1:
   v=max(d[i,j],d[j,i]);out.write(f"{nodes[i]['id']}\t{nodes[j]['id']}\t{v:.12g}\n");count_pairs+=1
summary={'proteins':n,'self_rows_for_singletons':n,'undirected_edges':count_pairs,'maximum_evalue_both_directions':a.max_evalue,'score':'worse directional E-value','seconds':round(time.monotonic()-t,2),'note':'CLANS_2 current TSV reader internally converts reported E=0 to 1e-180'}
a.summary.write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True)
