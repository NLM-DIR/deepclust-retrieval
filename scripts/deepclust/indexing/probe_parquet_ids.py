#!/usr/bin/env python3
"""Resume exact ID membership checks using only necessary remote Parquet columns."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
from concurrent.futures import ThreadPoolExecutor,as_completed
import csv
import fcntl
import hashlib
import io
import json
import os
from pathlib import Path
import sqlite3
import struct
import threading
import time

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests

from scripts.deepclust.common.nucleotide_common import now,write_json
from scripts.deepclust.common.script_config import ArgumentParser


class SparseReader(io.RawIOBase):
    """Expose only explicitly downloaded ranges; forbid accidental broad reads."""
    def __init__(self,size,segments):
        self.size=size;self.segments=segments;self.position=0
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.position
    def seek(self,offset,whence=0):
        position=offset if whence==0 else self.position+offset if whence==1 else self.size+offset
        if position<0:raise ValueError('Negative seek')
        self.position=position;return position
    def read(self,size=-1):
        if size<0:size=self.size-self.position
        if self.position>=self.size:return b''
        size=min(size,self.size-self.position)
        for start,data in self.segments:
            if start<=self.position and self.position+size<=start+len(data):
                result=data[self.position-start:self.position-start+size];self.position+=size;return result
        raise ValueError('Parquet requested bytes outside selected column: '+str((self.position,size)))
    def readinto(self,target):
        data=self.read(len(target));target[:len(data)]=data;return len(data)


def column_range(metadata,group,column):
    chunk=metadata.row_group(group).column(column)
    offsets=[v for v in (chunk.dictionary_page_offset,chunk.data_page_offset) if v is not None and v>=0]
    return min(offsets),chunk.total_compressed_size


def decode(metadata,footer,file_bytes,group,column_name,start,body,candidates):
    reader=SparseReader(file_bytes,[(start,body),(file_bytes-len(footer),footer),(0,b'PAR1')])
    with pq.ParquetFile(reader,metadata=metadata,pre_buffer=False) as parquet:
        values=parquet.read_row_group(group,columns=[column_name],use_threads=False).column(0)
    return sorted(set(values.filter(pc.is_in(values,value_set=pa.array(candidates,type=values.type))).to_pylist()))


def fetch(session,config,start,end,total=None,identity=None):
    headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'}
    if identity:headers['If-Range']=identity.get('etag') or identity['last_modified']
    for attempt in range(config['attempts']):
        try:
            with session.get(config['url'],headers=headers,timeout=tuple(config['timeout_seconds']),stream=True) as response:
                response.raise_for_status()
                wanted=f'bytes {start}-{end}/'
                value=response.headers.get('Content-Range','')
                if response.status_code!=206 or not value.startswith(wanted):raise ValueError('Range not honored: '+value)
                actual_total=int(value.split('/')[-1])
                if total is not None and actual_total!=total:raise ValueError('Source size changed')
                current=dict(url=config['url'],bytes=actual_total,etag=response.headers.get('ETag'),last_modified=response.headers.get('Last-Modified'))
                if identity and current!=identity:raise ValueError('Source identity changed')
                data=bytearray()
                for block in response.iter_content(2**20):
                    data.extend(block)
                    if len(data)>end-start+1:raise ValueError('Range response exceeds requested size')
                if len(data)!=end-start+1:raise requests.exceptions.ChunkedEncodingError('Truncated range')
                return bytes(data),current
        except requests.RequestException:
            if attempt+1==config['attempts']:raise
            time.sleep(config['backoff_seconds']*2**attempt)


def run(config,input_path,output):
    output.mkdir(parents=True,exist_ok=True)
    with (output/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return scan(config,input_path,output)


def scan(config,input_path,output):
    with input_path.open() as inp:rows=list(csv.DictReader(inp,delimiter='\t'))
    targets=sorted({int(row['protein_id']) for row in rows})
    if not targets or config['workers']<1 or config['attempts']<1:raise ValueError('Empty input or invalid execution settings')
    print(json.dumps(dict(updated=now(),stage='probing_source',requested=len(targets),url=config['url'])),flush=True)
    with requests.Session() as session:
        _,identity=fetch(session,config,0,0)
        if not(identity['etag'] or identity['last_modified']):raise ValueError('Source has no version validator')
        trailer,_=fetch(session,config,identity['bytes']-8,identity['bytes']-1,identity['bytes'],identity)
        if trailer[4:]!=b'PAR1':raise ValueError('Not a Parquet trailer')
        length=struct.unpack('<I',trailer[:4])[0]+8
        footer,_=fetch(session,config,identity['bytes']-length,identity['bytes']-1,identity['bytes'],identity)
    metadata=pq.read_metadata(io.BytesIO(b'PAR1'+footer))
    columns=metadata.schema.names;column=columns.index(config['id_column'])
    fingerprint=dict(source=identity,footer_sha256=hashlib.sha256(footer).hexdigest(),column=config['id_column'],input_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest())
    receipt=output/'source.json'
    if receipt.exists() and json.loads(receipt.read_text())!=fingerprint:raise ValueError('Source or input identity changed; refusing mixed resume')
    write_json(receipt,fingerprint)
    (output/'footer.bin').write_bytes(footer)
    jobs=[];candidate_counts={number:0 for number in targets}
    import bisect
    for group in range(metadata.num_row_groups):
        stats=metadata.row_group(group).column(column).statistics
        candidates=targets if stats is None or not stats.has_min_max else targets[bisect.bisect_left(targets,stats.min):bisect.bisect_right(targets,stats.max)]
        if not candidates:continue
        start,size=column_range(metadata,group,column);jobs.append((group,start,size,candidates))
        for number in candidates:candidate_counts[number]+=1
    chunks=output/'id_columns';chunks.mkdir(exist_ok=True)
    db=sqlite3.connect(output/'scan.sqlite')
    db.execute('CREATE TABLE IF NOT EXISTS groups(id INTEGER PRIMARY KEY,start INTEGER,bytes INTEGER,sha256 TEXT,hits TEXT)');db.commit()
    prior={r[0]:r[1:] for r in db.execute('SELECT id,start,bytes,sha256,hits FROM groups')}
    hits=set();pending=[];completed=0;received=0
    for job in jobs:
        group,start,size,candidates=job;path=chunks/(str(group)+'.bin');old=prior.get(group)
        if old and old[:2]==(start,size) and path.exists() and hashlib.sha256(path.read_bytes()).hexdigest()==old[2]:
            hits.update(json.loads(old[3]));completed+=1
        else:pending.append(job)
    total_bytes=sum(j[2] for j in jobs);started=time.monotonic();last=0
    def progress(stage):
        result=dict(updated=now(),stage=stage,requested=len(targets),candidate_row_groups=len(jobs),completed_row_groups=completed,planned_column_bytes=total_bytes,new_bytes_received=received,found_ids=len(hits),workers=config['workers'],elapsed_seconds=time.monotonic()-started)
        write_json(output/'status.json',result);print(json.dumps(result),flush=True);return result
    progress('scanning')
    local=threading.local();sessions=[];guard=threading.Lock()
    def retrieve(job):
        if not hasattr(local,'session'):
            local.session=requests.Session()
            with guard:sessions.append(local.session)
        group,start,size,candidates=job
        body,_=fetch(local.session,config,start,start+size-1,identity['bytes'],identity)
        found=decode(metadata,footer,identity['bytes'],group,config['id_column'],start,body,candidates)
        digest=hashlib.sha256(body).hexdigest();path=chunks/(str(group)+'.bin');temporary=path.with_suffix('.partial')
        with temporary.open('wb') as out:out.write(body);out.flush();os.fsync(out.fileno())
        temporary.replace(path)
        return group,start,size,digest,found
    try:
        with ThreadPoolExecutor(max_workers=config['workers']) as pool:
            futures=[pool.submit(retrieve,job) for job in pending]
            for future in as_completed(futures):
                try:group,start,size,digest,found=future.result()
                except BaseException:
                    for queued in futures:queued.cancel()
                    raise
                hits.update(found);completed+=1;received+=size
                db.execute('INSERT OR REPLACE INTO groups VALUES (?,?,?,?,?)',(group,start,size,digest,json.dumps(found)))
                if time.monotonic()-last>=config['checkpoint_seconds']:
                    db.commit();progress('scanning');last=time.monotonic()
        db.commit()
        with (output/'membership.tsv').open('w') as out:
            writer=csv.DictWriter(out,fieldnames=list(rows[0])+['present','candidate_row_groups'],delimiter='\t',lineterminator='\n');writer.writeheader()
            for row in rows:
                number=int(row['protein_id']);writer.writerow(dict(row,present=int(number in hits),candidate_row_groups=candidate_counts[number]))
        result=progress('complete');result.update(absent_ids=len(targets)-len(hits),source=fingerprint,release=config['release'],row_groups=metadata.num_row_groups,rows=metadata.num_rows)
        write_json(output/'complete.json',result);return result
    finally:
        db.commit();db.close()
        for session in sessions:session.close()


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ['config','input','output']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args();run(json.loads(args.config.read_text()),args.input,args.output)


if __name__=='__main__':main()
