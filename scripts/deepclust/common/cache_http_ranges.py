#!/usr/bin/env python3
"""Cache a checksum-pinned public object using resumable verified byte ranges."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
from concurrent.futures import ThreadPoolExecutor,as_completed
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import threading
import time

import requests

from scripts.deepclust.common.nucleotide_common import now,write_json
from scripts.deepclust.indexing.probe_parquet_ids import fetch
from scripts.deepclust.common.script_config import ArgumentParser


def checksum(path,algorithm):
    digest=hashlib.new(algorithm)
    with path.open('rb') as inp:
        for block in iter(lambda:inp.read(2**20),b''):digest.update(block)
    return digest.hexdigest()


def cache(config,root,seed=None):
    root.mkdir(parents=True,exist_ok=True)
    with (root/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return download(config,root,seed)


def download(config,root,seed):
    if min(config['workers'],config['attempts'],config['chunk_bytes'],config['bytes'])<1:raise ValueError('Invalid execution settings')
    target=root/config['name'];partial=target.with_name(target.name+'.partial')
    with requests.Session() as session:_,identity=fetch(session,config,0,0)
    if identity['bytes']!=config['bytes']:raise ValueError('Source size differs from pinned size')
    if not(identity['etag'] or identity['last_modified']):raise ValueError('No source version validator')
    specification=dict(source=identity,md5=config['md5'],chunk_bytes=config['chunk_bytes'],name=config['name'])
    prior=root/'source.json'
    if prior.exists() and json.loads(prior.read_text())!=specification:raise ValueError('Source identity changed')
    write_json(prior,specification)
    if target.exists():
        if target.stat().st_size!=config['bytes'] or checksum(target,'md5')!=config['md5']:raise ValueError('Cached object checksum differs')
        return target
    db=sqlite3.connect(root/'ranges.sqlite');db.execute('CREATE TABLE IF NOT EXISTS chunks(start INTEGER PRIMARY KEY,bytes INTEGER,sha256 TEXT)');db.commit()
    if seed and not partial.exists():
        # A seed is only a provisional contiguous prefix. The final provider
        # checksum is mandatory before any object becomes reusable.
        if seed.stat().st_size>config['bytes']:raise ValueError('Seed exceeds source size')
        with seed.open('rb') as inp,partial.open('wb') as out:
            for block in iter(lambda:inp.read(2**20),b''):out.write(block)
            out.flush();os.fsync(out.fileno())
        size=partial.stat().st_size
        if size:db.execute('INSERT INTO chunks VALUES (?,?,?)',(0,size,checksum(partial,'sha256')));db.commit()
    fd=os.open(partial,os.O_CREAT|os.O_RDWR,0o664)
    try:
        os.ftruncate(fd,config['bytes']);old=list(db.execute('SELECT start,bytes,sha256 FROM chunks ORDER BY start'));completed={}
        for start,size,digest in old:
            if hashlib.sha256(os.pread(fd,size,start)).hexdigest()!=digest:raise ValueError('Partial cache range checksum differs')
            completed[start]=size
        jobs=[];position=0
        for start,size,_ in old:
            if start<position or start+size>config['bytes']:raise ValueError('Saved ranges overlap or exceed source size')
            position=start+size
        # Subsequent commits may arrive out of order; retain a fixed plan so
        # restart does not mistake an unfilled region for downloaded bytes.
        plan=root/'plan.json'
        if plan.exists():jobs=[tuple(v) for v in json.loads(plan.read_text())]
        else:
            if len(old)>1 or (old and old[0][0]!=0):raise ValueError('Missing plan for non-prefix ranges')
            jobs=[(start,min(config['chunk_bytes'],config['bytes']-start)) for start in range(position,config['bytes'],config['chunk_bytes'])];write_json(plan,jobs)
        pending=[j for j in jobs if j[0] not in completed];local=threading.local();sessions=[];guard=threading.Lock();last=0
        def retrieve(job):
            if not hasattr(local,'session'):
                local.session=requests.Session()
                with guard:sessions.append(local.session)
            start,size=job;body,_=fetch(local.session,config,start,start+size-1,config['bytes'],identity)
            written=0
            while written<len(body):written+=os.pwrite(fd,body[written:],start+written)
            os.fsync(fd);return start,size,hashlib.sha256(body).hexdigest()
        try:
            with ThreadPoolExecutor(max_workers=config['workers']) as pool:
                futures=[pool.submit(retrieve,job) for job in pending]
                for future in as_completed(futures):
                    try:start,size,digest=future.result()
                    except BaseException:
                        for queued in futures:queued.cancel()
                        raise
                    db.execute('INSERT OR REPLACE INTO chunks VALUES (?,?,?)',(start,size,digest));db.commit();completed[start]=size
                    if time.monotonic()-last>=config['checkpoint_seconds']:
                        result=dict(updated=now(),stage='downloading',committed_bytes=sum(completed.values()),total_bytes=config['bytes'],workers=config['workers']);write_json(root/'status.json',result);print(json.dumps(result),flush=True);last=time.monotonic()
        finally:
            for session in sessions:session.close()
        ranges=list(db.execute('SELECT start,bytes FROM chunks ORDER BY start'));position=0
        for start,size in ranges:
            if start!=position:raise ValueError('Range coverage has a gap or overlap')
            position+=size
        if position!=config['bytes']:raise ValueError('Incomplete object')
        if checksum(partial,'md5')!=config['md5']:raise ValueError('Provider MD5 differs; refusing publication')
        sha=checksum(partial,'sha256');partial.replace(target)
        write_json(root/'complete.json',dict(completed=now(),source=specification,path=str(target),sha256=sha,bytes=position));return target
    finally:os.close(fd);db.close()


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ['config','output']:parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--seed',type=Path,help='Provisional contiguous source prefix; provider checksum still mandatory')
    args=parser.parse_args();cache(json.loads(args.config.read_text()),args.output,args.seed)


if __name__=='__main__':main()
