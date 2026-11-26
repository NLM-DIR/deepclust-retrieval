#!/usr/bin/env python3
"""Embed directed bit scores, clustering and lineages into one offline HTML."""
import argparse
import base64
import gzip
import json
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('matrix','distances','summary','proteins','clustering','template','output'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--overwrite',action='store_true')
    a=p.parse_args()
    nodes=json.loads(a.proteins.read_text());cluster=json.loads(a.clustering.read_text());n=len(nodes)
    if sorted(cluster['leaf_order'])!=list(range(n)) or len(cluster['linkage'])!=n-1:
        raise ValueError('invalid cluster order')
    data=a.matrix.read_bytes()
    if len(data)!=n*n*2:raise ValueError('matrix size mismatch')
    distance=a.distances.read_bytes()
    if len(distance)!=n*n*4:raise ValueError('distance matrix size mismatch')
    meta=json.loads(a.summary.read_text())
    template=a.template.read_text()
    entries={'__DISTANCE_DATA__':base64.b64encode(gzip.compress(distance,compresslevel=6,mtime=0)).decode('ascii'),
             '__DISTANCE_META__':json.dumps(meta,separators=(',',':')),
             '__NODE_DATA__':json.dumps(nodes,ensure_ascii=True,separators=(',',':')).replace('</','<\\/'),
             '__CLUSTER_DATA__':json.dumps(cluster,separators=(',',':')),
             '__SCORE_DATA__':base64.b64encode(gzip.compress(data,compresslevel=6,mtime=0)).decode('ascii')}
    for marker,value in entries.items():
        if template.count(marker)!=1:raise ValueError('invalid template marker '+marker)
        template=template.replace(marker,value)
    if a.output.exists() and not a.overwrite:raise FileExistsError(a.output)
    pending=a.output.with_name(a.output.name+'.partial')
    with pending.open('x') as f:f.write(template)
    pending.replace(a.output)
    print('Wrote',a.output,'proteins',n,'cells',n*n,'bytes',a.output.stat().st_size,flush=True)

if __name__=='__main__':main()
