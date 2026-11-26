#!/usr/bin/env python3
"""Prepare a complete directed bit-score matrix and exact taxonomy metadata."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('nodes','annotations','taxonomy','hits','output-dir'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    with a.nodes.open() as f: nodes=list(csv.DictReader(f,delimiter='\t'))
    with a.annotations.open() as f: ann={r['protein_id']:r for r in csv.DictReader(f,delimiter='\t')}
    tax=json.loads(a.taxonomy.read_text())
    ids=[r['protein_id'] for r in nodes]; n=len(ids); ix={p:i for i,p in enumerate(ids)}
    if len(ix)!=n: raise ValueError('duplicate protein ID')
    matrix=np.full((n,n),65535,dtype='<u2'); rows=0
    with a.hits.open() as f:
        for line in f:
            c=line.split('\t',4);i,j=ix[c[0]],ix[c[1]];v=float(c[3])
            if not v.is_integer() or not 0<=v<65535 or matrix[i,j]!=65535:
                raise ValueError('non-integer, invalid or duplicate bit score')
            matrix[i,j]=int(v);rows+=1
    if rows!=n*n or (matrix==65535).any() or (np.diag(matrix)==0).any():
        raise ValueError('incomplete matrix or zero self-score')
    node_data=[]
    for row in nodes:
        r=ann[row['protein_id']]; lineage=tax[r['taxid']]
        node_data.append({'id':r['protein_id'],'name':r['protein_name'],'organism':r['organism'],
            'genome':row['assembly_id'],'lineage':lineage})
    a.output_dir.mkdir(parents=True,exist_ok=True)
    for path in [a.output_dir/'scores.u16',a.output_dir/'proteins.json',a.output_dir/'matrix_summary.json']:
        if path.exists():raise FileExistsError(path)
    matrix.tofile(a.output_dir/'scores.u16')
    (a.output_dir/'proteins.json').write_text(json.dumps(node_data,separators=(',',':'))+'\n')
    norm=matrix.astype(np.float32)/np.diag(matrix).astype(np.float32)[:,None]
    result={'proteins':n,'directed_scores':rows,'dtype':'little-endian uint16','bit_score_precision':'integer as reported by MMseqs2',
            'max_self_normalized_score':float(norm.max()),'normalized_above_one':int((norm>1).sum()),
            'asymmetric_unordered_pairs':int(np.count_nonzero(np.triu(matrix!=matrix.T,1)))}
    (a.output_dir/'matrix_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)

if __name__=='__main__': main()
