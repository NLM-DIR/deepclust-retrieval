#!/usr/bin/env python3
"""Embed the complete reciprocal-hit graph and NCBI taxonomy in one HTML file."""
import argparse
import base64
import csv
import gzip
import json
import struct
from pathlib import Path

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--nodes', type=Path, required=True)
    p.add_argument('--edges', type=Path, required=True)
    p.add_argument('--annotations', type=Path, required=True)
    p.add_argument('--taxonomy', type=Path, required=True)
    p.add_argument('--template', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--overwrite', action='store_true')
    a = p.parse_args()
    with a.nodes.open() as f:
        nodes = list(csv.DictReader(f, delimiter='\t'))
    with a.annotations.open() as f:
        annotations = {r['protein_id']:r for r in csv.DictReader(f, delimiter='\t')}
    with a.taxonomy.open() as f:
        taxonomy = json.load(f)
    ids = [r['protein_id'] for r in nodes]
    if len(ids) != len(set(ids)) or len(ids) > 65535:
        raise ValueError('node IDs must be unique and fit in uint16')
    index = {pid:i for i,pid in enumerate(ids)}
    payload = []
    for r in nodes:
        ann = annotations[r['protein_id']]
        if ann['taxid'] not in taxonomy:
            raise ValueError('missing taxonomy for '+r['protein_id'])
        payload.append({'id':r['protein_id'], 'genome':r['assembly_id'],
            'organism':r['organism'], 'name':r['protein_name'],
            'lineage':taxonomy[ann['taxid']]})
    edgebytes = bytearray()
    count = 0
    with gzip.open(a.edges, 'rt', newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            i,j=index[r['protein_1']],index[r['protein_2']]
            score1,score2=float(r['bitscore_1_to_2']),float(r['bitscore_2_to_1'])
            if not (score1.is_integer() and score2.is_integer() and 0 <= score1 <= 65535 and 0 <= score2 <= 65535):
                raise ValueError('reported bit score cannot be represented exactly')
            edgebytes.extend(struct.pack('<HHHH', i, j, int(score1), int(score2)))
            count += 1
    template = a.template.read_text()
    if template.count('__NODE_DATA__') != 1 or template.count('__EDGE_DATA__') != 1:
        raise ValueError('invalid template placeholders')
    node_json = json.dumps(payload, ensure_ascii=True, separators=(',',':')).replace('</','<\\/')
    edge64 = base64.b64encode(gzip.compress(edgebytes, compresslevel=6, mtime=0)).decode('ascii')
    html = template.replace('__NODE_DATA__',node_json).replace('__EDGE_DATA__',edge64)
    if a.output.exists() and not a.overwrite:
        raise FileExistsError(a.output)
    pending = a.output.with_name(a.output.name + '.partial')
    with pending.open('x') as f:
        f.write(html)
    pending.replace(a.output)
    print('HTML:',a.output,'nodes:',len(nodes),'edges:',count,'bytes:',a.output.stat().st_size)

if __name__ == '__main__':
    main()
