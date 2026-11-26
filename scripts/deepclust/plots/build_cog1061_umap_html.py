#!/usr/bin/env python3
"""Build a self-contained UMAP page using the existing heatmap path algorithm."""
import argparse,base64,csv,gzip,json
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for name in ('matrix','distances','summary','proteins','coordinates','template','heatmap-template','output'):p.add_argument('--'+name,type=Path,required=True)
p.add_argument('--overwrite',action='store_true')
a=p.parse_args();nodes=json.loads(a.proteins.read_text());n=len(nodes)
with a.coordinates.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
if [r['protein_id'] for r in rows]!=[x['id'] for x in nodes]:raise ValueError('Coordinate IDs do not match proteins')
coords=[[float(r['x']),float(r['y'])] for r in rows];matrix=a.matrix.read_bytes()
if len(matrix)!=2*n*n:raise ValueError('Matrix size mismatch')
distance=a.distances.read_bytes()
if len(distance)!=n*n*4:raise ValueError('Distance matrix size mismatch')
meta=json.loads(a.summary.read_text())
h=a.heatmap_template.read_text();begin=h.index('function edgeDistance(');end=h.index('function queuePath(',begin);path_functions=h[begin:end]
markers={'__DISTANCE_META__':json.dumps(meta,separators=(',',':')),'__NODE_DATA__':json.dumps(nodes,ensure_ascii=True,separators=(',',':')).replace('</','<\\/'),'__COORDINATE_DATA__':json.dumps(coords,separators=(',',':')),'__SCORE_DATA__':base64.b64encode(gzip.compress(matrix,compresslevel=6,mtime=0)).decode('ascii'),'__PATH_FUNCTIONS__':path_functions}
t=a.template.read_text()
for k,v in markers.items():
 if t.count(k)!=1:raise ValueError('Invalid marker '+k)
 t=t.replace(k,v)
if a.output.exists() and not a.overwrite:raise FileExistsError(a.output)
with a.output.open('w' if a.overwrite else 'x') as f:f.write(t)
print('Wrote',a.output,'proteins',n,'bytes',a.output.stat().st_size)
