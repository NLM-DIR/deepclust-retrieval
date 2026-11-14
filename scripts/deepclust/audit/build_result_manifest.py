#!/usr/bin/env python3
"""Fingerprint explicitly configured result artifacts; never infer missing validation."""

import argparse
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(16<<20),b''):h.update(block)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.config.read_text());out=[]
    for group in cfg['results']:
        item={k:v for k,v in group.items() if k!='artifacts'};item['artifacts']=[]
        for spec in group['artifacts']:
            row=dict(spec);path=Path(spec['path'])
            if not path.exists():row['state']='missing'
            else:
                stat=path.stat();row.update(state='present',bytes=stat.st_size,mtime_ns=stat.st_mtime_ns)
                if spec.get('compute_sha256'):
                    before=(stat.st_size,stat.st_mtime_ns);row['sha256']=digest(path);stat=path.stat()
                    if before!=(stat.st_size,stat.st_mtime_ns):raise ValueError('Artifact changed during hashing: '+str(path))
                    if spec.get('expected_sha256') and row['sha256']!=spec['expected_sha256']:raise ValueError('Checksum mismatch: '+str(path))
                    row['checksum_validation']='Full file SHA-256 verified in this audit'
                elif spec.get('expected_sha256'):row['checksum_validation']='Historical checksum recorded; not recomputed in this audit'
                else:row['checksum_validation']='Size/mtime fingerprint only; no content checksum available in this manifest'
            item['artifacts'].append(row)
        out.append(item)
    result={'generated_at':datetime.now(timezone.utc).isoformat(),'config_sha256':digest(a.config),'results':out}
    Path(cfg['output']).write_text(json.dumps(result,indent=2)+'\n');print(cfg['output'])

if __name__=='__main__':main()
