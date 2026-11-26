#!/usr/bin/env python3
"""Compute reproducible t-SNE coordinates from a precomputed distance matrix."""
import argparse,csv,json,time
from pathlib import Path
import numpy as np
import sklearn
from sklearn.manifold import TSNE,trustworthiness
from scipy.spatial.distance import pdist,squareform
from scipy.stats import spearmanr
p=argparse.ArgumentParser(description=__doc__)
for name in ('matrix','proteins','output','quality'):p.add_argument('--'+name,type=Path,required=True)
p.add_argument('--perplexity',type=float,required=True);p.add_argument('--seed',type=int,required=True);p.add_argument('--quality-neighbors',type=int,required=True)
a=p.parse_args();start=time.monotonic();nodes=json.loads(a.proteins.read_text());n=len(nodes)
if a.output.exists() or a.quality.exists():raise FileExistsError('Output already exists')
d=np.fromfile(a.matrix,dtype='<f4')
if d.size!=n*n:raise ValueError('Incorrect matrix size')
d=d.reshape(n,n)
if np.min(d)<0 or not np.isfinite(d).all() or not np.allclose(np.diag(d),0):raise ValueError('Invalid distances')
print('Computing t-SNE on',n,'proteins',flush=True)
model=TSNE(n_components=2,metric='precomputed',init='random',perplexity=a.perplexity,random_state=a.seed,verbose=1)
x=model.fit_transform(d.copy());print('Computing distance fidelity',flush=True)
y=squareform(pdist(x));ix=np.triu_indices(n,1);actual=d[ix].astype(np.float64);shown=y[ix];scale=float(actual@shown/(shown@shown));stress=float(np.sqrt(np.sum((actual-scale*shown)**2)/np.sum(actual**2)));pear=float(np.corrcoef(actual,shown)[0,1]);rho=float(spearmanr(actual,shown).statistic)
trust=float(trustworthiness(d,x,n_neighbors=a.quality_neighbors,metric='precomputed'))
np.fill_diagonal(d,np.inf);np.fill_diagonal(y,np.inf);near=y.argmin(axis=1);same=int(np.count_nonzero(d[np.arange(n),near]<=d.min(axis=1)+1e-7))
with a.output.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['protein_id','x','y']);w.writerows((r['id'],format(float(v[0]),'.9g'),format(float(v[1]),'.9g')) for r,v in zip(nodes,x))
q={'method':'t-SNE','scikit_learn_version':sklearn.__version__,'perplexity':a.perplexity,'seed':a.seed,'metric':'precomputed','init':'random','proteins':n,'distance':'retained links: global score min/max; excluded pairs: shortest sums','scaled_normalized_stress':stress,'pearson':pear,'spearman':rho,'nearest_neighbor_matches':same,'trustworthiness_neighbors':a.quality_neighbors,'trustworthiness':trust,'kl_divergence':float(model.kl_divergence_),'elapsed_seconds':round(time.monotonic()-start,2)}
a.quality.write_text(json.dumps(q,indent=2)+'\n');print(json.dumps(q),flush=True)
