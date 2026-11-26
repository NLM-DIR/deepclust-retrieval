#!/usr/bin/env python3
"""Calculate reproducible UMAP coordinates from a directed bit-score matrix."""
import argparse,csv,json,time
from pathlib import Path
import numpy as np
import umap
from scipy.spatial.distance import pdist, squareform
from scipy.stats import spearmanr
p=argparse.ArgumentParser(description=__doc__)
for name in ('matrix','proteins','output','quality'):p.add_argument('--'+name,type=Path,required=True)
p.add_argument('--neighbors',type=int,required=True);p.add_argument('--min-dist',type=float,required=True);p.add_argument('--seed',type=int,required=True)
a=p.parse_args();start=time.monotonic(); nodes=json.loads(a.proteins.read_text());n=len(nodes)
if a.output.exists() or a.quality.exists():raise FileExistsError('Output exists')
raw=np.fromfile(a.matrix,dtype='<u2')
if raw.size!=n*n:raise ValueError('Incorrect matrix size')
raw=raw.reshape(n,n);diag=np.diag(raw).astype(np.float32)
if np.any(diag==0):raise ValueError('Zero self score')
s=raw.astype(np.float32)/diag[:,None];d=1-(s+s.T)/2;np.fill_diagonal(d,0)
if np.min(d)<0 or not np.isfinite(d).all():raise ValueError('Invalid distance')
print('Computing UMAP on',n,'proteins',flush=True)
model=umap.UMAP(n_neighbors=a.neighbors,min_dist=a.min_dist,n_components=2,metric='precomputed',random_state=a.seed,n_jobs=1)
x=model.fit_transform(d); print('Computing distance fidelity',flush=True)
y=squareform(pdist(x));ix=np.triu_indices(n,1);actual=d[ix].astype(np.float64);shown=y[ix];scale=float(actual@shown/(shown@shown));stress=float(np.sqrt(np.sum((actual-scale*shown)**2)/np.sum(actual**2)));pear=float(np.corrcoef(actual,shown)[0,1]);rho=float(spearmanr(actual,shown).statistic)
np.fill_diagonal(d,np.inf);np.fill_diagonal(y,np.inf);near=y.argmin(axis=1);same=np.count_nonzero(d[np.arange(n),near]<=d.min(axis=1)+1e-7)
with a.output.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['protein_id','x','y']);w.writerows((r['id'],format(float(v[0]),'.9g'),format(float(v[1]),'.9g')) for r,v in zip(nodes,x))
q={'method':'UMAP','version':umap.__version__,'n_neighbors':a.neighbors,'min_dist':a.min_dist,'seed':a.seed,'metric':'precomputed','proteins':n,'distance':'1 - average of two directional self-normalized bit scores','scaled_normalized_stress':stress,'pearson':pear,'spearman':rho,'nearest_neighbor_matches':int(same),'elapsed_seconds':round(time.monotonic()-start,2)}
a.quality.write_text(json.dumps(q,indent=2)+'\n');print(json.dumps(q),flush=True)
