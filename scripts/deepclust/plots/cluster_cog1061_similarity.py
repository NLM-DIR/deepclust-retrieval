#!/usr/bin/env python3
"""Cluster direct and shortest-path distances without self-score normalization."""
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
    distance=np.fromfile(a.matrix,dtype='<f4')
    if distance.size!=n*n:raise ValueError('matrix size mismatch')
    distance=distance.reshape((n,n)).astype(np.float64)
    if not np.isfinite(distance).all() or (distance<0).any() or not np.allclose(np.diag(distance),0):raise ValueError('invalid distances')
    condensed=squareform(distance,checks=True)
    print('Clustering',n,'proteins;',len(condensed),'unordered pairs; method:',a.method,flush=True)
    tree=linkage(condensed,method=a.method,optimal_ordering=False)
    result={'method':a.method,'distance':'retained links: global min/max score distance; excluded links: shortest sum of retained-link distances',
            'leaf_order':leaves_list(tree).astype(int).tolist(),'linkage':tree.tolist(),
            'distance_min':float(condensed.min()),'distance_max':float(condensed.max())}
    with a.output.open('x') as f:json.dump(result,f,separators=(',',':'))
    print('Wrote',a.output,flush=True)

if __name__=='__main__':main()
