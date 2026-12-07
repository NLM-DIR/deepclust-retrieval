#!/usr/bin/env python3
"""Archive validated raw HMMER shards and remove run-owned temporary files."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def write_json(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp')
    with tmp.open('w') as f:
        json.dump(obj,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    tmp.replace(path)


def local_file(run,name):
    p=Path(name)
    if p.name!=str(p):raise ValueError('Expected a run-local filename: '+str(name))
    path=run/p
    if path.is_symlink():raise ValueError('Refusing symbolic link: '+str(path))
    return path


def cleanup(run):
    run=run.resolve();manifest=json.loads((run/'manifest.json').read_text());summary=json.loads((run/'summary.json').read_text())
    if summary.get('status')!='complete' or summary.get('shards')!=len(manifest['volumes']):raise ValueError('A complete validated merge is required')
    for key in ('hits','domains','excluded'):
        value=summary['outputs'][key];path=local_file(run,value['path'])
        if sha(path)!=value['sha256']:raise ValueError('Merged output checksum mismatch: '+key)
    receipt_path=run/'cleanup_receipt.json'
    if receipt_path.exists():
        state=json.loads(receipt_path.read_text())
        if state['summary_sha256']!=sha(run/'summary.json'):raise ValueError('Merge receipt changed')
        for info in state['archives'].values():
            if sha(local_file(run,info['path']))!=info['sha256']:raise ValueError('Raw archive checksum mismatch')
        if state['status']=='complete':return state
        if state['status']!='archives_verified':raise ValueError('Unknown cleanup state')
    else:
        sources={name:[] for name in ('hits','domains')}
        for task in range(1,len(manifest['volumes'])+1):
            receipt=json.loads((run/f'shard_{task:03d}.complete.json').read_text())
            if receipt.get('status')!='complete' or receipt.get('manifest_sha256')!=sha(run/'manifest.json'):raise ValueError('Invalid shard completion receipt')
            for name in sources:
                info=receipt['outputs'][name];path=local_file(run,info['path'])
                if sha(path)!=info['sha256']:raise ValueError('Shard checksum mismatch: '+str(path))
                offset=sum(item['bytes'] for item in sources[name])
                sources[name].append({'task':task,'path':path.name,'sha256':info['sha256'],'offset':offset,'bytes':path.stat().st_size})
        archives={}
        for name,items in sources.items():
            final=run/('raw_'+name+'.tbl.gz');partial=run/('raw_'+name+'.tbl.gz.partial')
            if final.exists() or partial.exists():raise FileExistsError('Raw archive already exists: '+str(final))
            digest=hashlib.sha256();size=0
            with partial.open('xb') as raw, gzip.GzipFile(fileobj=raw,mode='wb',compresslevel=1,mtime=0) as out:
                for item in items:
                    with local_file(run,item['path']).open('rb') as inp:
                        for chunk in iter(lambda:inp.read(1024*1024),b''):
                            digest.update(chunk);size+=len(chunk);out.write(chunk)
            test=hashlib.sha256();observed=0
            with gzip.open(partial,'rb') as inp:
                for chunk in iter(lambda:inp.read(1024*1024),b''):test.update(chunk);observed+=len(chunk)
            if observed!=size or test.digest()!=digest.digest():raise ValueError('Raw archive validation failed: '+name)
            partial.replace(final)
            archives[name]={'path':final.name,'sha256':sha(final),'uncompressed_sha256':digest.hexdigest(),'uncompressed_bytes':size}
        state={'status':'archives_verified','summary_sha256':sha(run/'summary.json'),'archives':archives,'sources':sources,'removed_temporary_files':[]}
        write_json(receipt_path,state)
    for items in state['sources'].values():
        for item in items:
            source=local_file(run,item['path'])
            if source.exists():
                if sha(source)!=item['sha256']:raise ValueError('Shard changed before cleanup: '+str(source))
                source.unlink()
    patterns=('shard_*.hits.partial','shard_*.domains.partial','shard_*.qc.json.tmp','shard_*.status.json.tmp','shard_*.extraction.json.tmp','hits.partial.tsv','domains.partial.tsv','excluded.partial.tsv.gz')
    for pattern in patterns:
        for f in run.glob(pattern):
            if f.is_symlink() or not f.is_file():raise ValueError('Unexpected temporary path: '+str(f))
            f.unlink();state['removed_temporary_files'].append(f.name)
    for cache in [run/'__pycache__',*(run/'scripts').rglob('__pycache__')]:
        if cache.is_symlink():raise ValueError('Refusing symbolic link: '+str(cache))
        if cache.is_dir():
            for f in cache.iterdir():
                if f.is_symlink() or not f.is_file() or f.suffix!='.pyc':raise ValueError('Unexpected cache file: '+str(f))
                f.unlink();state['removed_temporary_files'].append(str(f.relative_to(run)))
            cache.rmdir()
    state['status']='complete';write_json(receipt_path,state);return state


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--run',required=True,type=Path)
    print(json.dumps(cleanup(parser.parse_args().run),indent=2))
