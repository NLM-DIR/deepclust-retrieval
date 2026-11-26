#!/usr/bin/env python3
"""Use direct retained-link distances and shortest sums for excluded pairs."""
import argparse,json,time
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--matrix',type=Path,required=True);p.add_argument('--proteins',type=int,required=True)
p.add_argument('--min-score',type=float,required=True);p.add_argument('--max-score',type=float,required=True)
p.add_argument('--output',type=Path,required=True);p.add_argument('--summary',type=Path,required=True)
a=p.parse_args();n=a.proteins;start=time.monotonic()
if a.output.exists() or a.summary.exists():raise FileExistsError('Output already exists')
raw=np.fromfile(a.matrix,dtype='<u2')
if raw.size!=n*n:raise ValueError('Invalid matrix size')
raw=raw.reshape(n,n);s=(raw.astype(np.float64)+raw.T.astype(np.float64))/2;np.fill_diagonal(s,-np.inf)
r,c=np.nonzero(s>=a.min_score)
if a.max_score <= a.min_score:raise ValueError('Maximum must exceed minimum score')
weights=(a.max_score-np.minimum(s[r,c],a.max_score))/(a.max_score-a.min_score)
g=csr_matrix((weights,(r,c)),shape=(n,n));degree=np.diff(g.indptr)
if degree.min()<3:raise ValueError('A protein has fewer than three neighbors')
print('Calculating all shortest paths:',n,'proteins,',g.nnz//2,'retained pairs',flush=True)
d=dijkstra(g,directed=False)
if not np.isfinite(d).all():raise ValueError('Retained graph is not connected')
# Preserve direct distances for retained links; replace only excluded pairs.
d[r,c]=weights;np.fill_diagonal(d,0)
if not np.allclose(d,d.T,atol=1e-6):raise ValueError('Asymmetric output')
# Force exact symmetric float32 values for downstream consumers.
d=(d+d.T)/2;d.astype('<f4').tofile(a.output)
summary={'proteins':n,'score_min':a.min_score,'score_max':a.max_score,'retained_pairs':g.nnz//2,'minimum_degree':int(degree.min()),'maximum_distance':float(d.max()),'description':'Direct links cap mean directional bit scores at max, then use 1 - (score - min)/(max - min); excluded pairs use shortest sum of retained link distances; diagonal zero','seconds':round(time.monotonic()-start,2)}
a.summary.write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True)
