#!/usr/bin/env python3
"""Build compact symmetric MMseqs2 significance values for distinct protein pairs."""
import argparse,json,math,time
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser(description=__doc__)
for k in ('hits','proteins','output','summary'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();start=time.monotonic();nodes=json.loads(a.proteins.read_text());n=len(nodes);idx={x['id']:i for i,x in enumerate(nodes)}
if len(idx)!=n:raise ValueError('Duplicate node identifier')
if a.output.exists() or a.summary.exists():raise FileExistsError('Output exists')
directed=np.full((n,n),np.nan,dtype=np.float32);count=0
with a.hits.open() as f:
 for line in f:
  fields=line.split('\t',4);i=idx[fields[0]];j=idx[fields[1]];e=float(fields[2])
  if e<0 or not math.isfinite(e):raise ValueError('Invalid E-value')
  if not np.isnan(directed[i,j]):raise ValueError('Duplicate directional pair')
  directed[i,j]=float('inf') if e==0 else -math.log10(e);count+=1
  if count%2000000==0:print('Read',count,'directional matches',flush=True)
if count!=n*n or np.isnan(directed).any():raise ValueError('Incomplete directional matrix')
# The worse E-value must pass in both directions: min of the two -log10(E) values.
symmetric=np.minimum(directed,directed.T);i,j=np.triu_indices(n,1);pair=symmetric[i,j].astype('<f4');pair.tofile(a.output)
summary={'proteins':n,'directional_matches':count,'unordered_pairs':len(pair),'pair_score':'min(-log10(E(A->B)), -log10(E(B->A)))','zero_evalue':'positive infinity; reported as E=0','storage':'float32, row-major upper triangle without diagonal','seconds':round(time.monotonic()-start,2)}
a.summary.write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True)
