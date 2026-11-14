#!/usr/bin/env python3
"""Enumerate IMG project labels from every DeepClust sequence row, with resumable checkpoints."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from collections import Counter
from concurrent.futures import ThreadPoolExecutor,wait,FIRST_COMPLETED
import csv
import fcntl
import json
from pathlib import Path
import signal
import sqlite3
import threading
import time

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from scripts.deepclust.common.script_config import ArgumentParser,default_value


def summarize(ids):
    selected=pc.filter(ids,pc.match_substring(ids,pattern='_JGI_'))
    native=pc.replace_substring_regex(selected,pattern='^.*_JGI_(?:NON_Aquatic_|Aquatic_)?',replacement='')
    loc=pc.starts_with(native,pattern='loc_')
    known=pc.match_substring_regex(native,pattern='^(Ga[0-9]+|JGI[0-9]+J[0-9]+)_')
    primary=pc.list_element(pc.split_pattern(pc.filter(native,known),pattern='_',max_splits=1),0)
    other=pc.filter(native,pc.and_(pc.invert(known),pc.invert(loc)))
    fallback=pc.replace_substring_regex(other,pattern='_[^_]*$',replacement='')
    counts=pc.value_counts(pa.concat_arrays([primary.combine_chunks(),fallback.combine_chunks()]))
    return dict(rows=len(ids),img_rows=len(selected),unmapped_loc=pc.sum(pc.cast(loc,pa.int64())).as_py() or 0,
                projects={row['values']:row['counts'] for row in counts.to_pylist()})


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    parser.add_argument('--parquet',type=Path,required=True)
    parser.add_argument('--id-column',required=True)
    parser.add_argument('--output',type=Path,required=True)
    for name in ['workers','rowgroups_per_chunk']:
        parser.add_argument('--'+name.replace('_','-'),type=int,default=default_value(__file__,name))
    for name in ['checkpoint_seconds','heartbeat_seconds']:
        parser.add_argument('--'+name.replace('_','-'),type=float,default=default_value(__file__,name))
    args=parser.parse_args()
    if min(args.workers,args.rowgroups_per_chunk,args.checkpoint_seconds,args.heartbeat_seconds)<=0:
        parser.error('Worker, chunk and time settings must be positive')
    args.output.mkdir(parents=True,exist_ok=True)
    lock=(args.output/'.scan.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    source=pq.ParquetFile(args.parquet);stat=args.parquet.stat()
    identity=dict(path=str(args.parquet.resolve()),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns,
                  rows=source.metadata.num_rows,rowgroups=source.metadata.num_row_groups,
                  id_column=args.id_column,rowgroups_per_chunk=args.rowgroups_per_chunk)
    db=sqlite3.connect(args.output/'deepclust_img.sqlite')
    db.executescript('CREATE TABLE IF NOT EXISTS metadata(value TEXT); CREATE TABLE IF NOT EXISTS chunks(id INTEGER PRIMARY KEY,rows INTEGER,img_rows INTEGER,unmapped_loc INTEGER); CREATE TABLE IF NOT EXISTS projects(label TEXT PRIMARY KEY,protein_rows INTEGER);')
    old=db.execute('SELECT value FROM metadata').fetchone()
    if old and json.loads(old[0])!=identity:raise ValueError('Input identity or chunk boundaries changed; use a fresh output')
    if not old:db.execute('INSERT INTO metadata VALUES (?)',(json.dumps(identity),));db.commit()
    done={row[0] for row in db.execute('SELECT id FROM chunks')}
    total=(identity['rowgroups']+args.rowgroups_per_chunk-1)//args.rowgroups_per_chunk
    local=threading.local();stopping=threading.Event()
    for sig in [signal.SIGTERM,signal.SIGINT]:signal.signal(sig,lambda *_:stopping.set())
    def work(chunk):
        if not hasattr(local,'parquet'):local.parquet=pq.ParquetFile(args.parquet)
        start=chunk*args.rowgroups_per_chunk
        table=local.parquet.read_row_groups(list(range(start,min(start+args.rowgroups_per_chunk,identity['rowgroups']))),columns=[args.id_column],use_threads=False)
        return chunk,summarize(table.column(0))
    delta=Counter();finished=[];last_save=last_report=time.monotonic()
    def checkpoint():
        nonlocal last_save
        db.executemany('INSERT INTO projects VALUES (?,?) ON CONFLICT(label) DO UPDATE SET protein_rows=protein_rows+excluded.protein_rows',delta.items())
        db.executemany('INSERT INTO chunks VALUES (?,?,?,?)',finished);db.commit()
        delta.clear();finished.clear();last_save=time.monotonic()
    def status(state):
        rows,img,loc=db.execute('SELECT coalesce(sum(rows),0),coalesce(sum(img_rows),0),coalesce(sum(unmapped_loc),0) FROM chunks').fetchone()
        x=dict(status=state,updated=time.time(),chunks_complete=len(done),chunks_total=total,
               rows_scanned=rows,img_protein_rows=img,unmapped_loc_protein_rows=loc,
               project_labels=db.execute('SELECT count(*) FROM projects').fetchone()[0],input=identity)
        temporary=args.output/'status.json.partial';temporary.write_text(json.dumps(x,indent=2)+'\n');temporary.replace(args.output/'status.json')
        print(json.dumps({k:v for k,v in x.items() if k!='input'}),flush=True)
    status('running')
    remaining=iter(i for i in range(total) if i not in done)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        pending={}
        def fill():
            while len(pending)<args.workers and not stopping.is_set():
                chunk=next(remaining,None)
                if chunk is None:break
                pending[pool.submit(work,chunk)]=chunk
        fill()
        while pending:
            ready,_=wait(pending,timeout=args.heartbeat_seconds,return_when=FIRST_COMPLETED)
            for future in ready:
                pending.pop(future);chunk,result=future.result()
                delta.update(result['projects']);finished.append((chunk,result['rows'],result['img_rows'],result['unmapped_loc']));done.add(chunk)
            if time.monotonic()-last_save>=args.checkpoint_seconds:checkpoint()
            if time.monotonic()-last_report>=args.heartbeat_seconds:
                checkpoint();status('stopping' if stopping.is_set() else 'running');last_report=time.monotonic()
            fill()
    checkpoint()
    with (args.output/'deepclust_img_project_labels.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t');writer.writerow(['project_label','protein_rows'])
        writer.writerows(db.execute('SELECT label,protein_rows FROM projects ORDER BY label'))
    status('complete' if len(done)==total else 'interrupted')
    db.close()
    lock.close()


if __name__=='__main__':main()
