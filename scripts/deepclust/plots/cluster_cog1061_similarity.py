#!/usr/bin/env python3
"""Cluster reciprocal mean self-normalized bit-score dissimilarities."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--matrix',type=Path,required=True)
    p.add_argument('--proteins',type=Path,required=True)
    p.add_argument('--method',choices=['average'],required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    nodes=json.loads(a.proteins.read_text());n=len(nodes)
    raw=np.fromfile(a.matrix,dtype='<u2')
    if raw.size!=n*n:raise ValueError('matrix size mismatch')
    raw=raw.reshape((n,n));selfscore=np.diag(raw).astype(np.float64)
    if (selfscore==0).any():raise ValueError('zero self-score')
    directional=raw.astype(np.float64)/selfscore[:,None]
    symmetric=(directional+directional.T)/2
    if not np.allclose(np.diag(symmetric),1) or symmetric.min()<0 or symmetric.max()>1:
        raise ValueError('normalized scores outside expected range')
    distance=1-symmetric
    np.fill_diagonal(distance,0)
    condensed=squareform(distance,checks=True)
    print('Clustering',n,'proteins;',len(condensed),'unordered pairs; method:',a.method,flush=True)
    tree=linkage(condensed,method=a.method,optimal_ordering=False)
    result={'method':a.method,'distance':'1 - mean(score[i,j]/score[i,i], score[j,i]/score[j,j])',
            'leaf_order':leaves_list(tree).astype(int).tolist(),'linkage':tree.tolist(),
            'distance_min':float(condensed.min()),'distance_max':float(condensed.max())}
    with a.output.open('x') as f:json.dump(result,f,separators=(',',':'))
    print('Wrote',a.output,flush=True)

if __name__=='__main__':main()
