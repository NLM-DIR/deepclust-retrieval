#!/usr/bin/env python3
"""Retry an explicit MGnify error snapshot without resetting other live tasks."""
from concurrent.futures import ThreadPoolExecutor,as_completed
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import threading

from nucleotide_common import Client,Unresolved,fasta_records,now,resolve_mgnify,validate_nucleotide,write_json
from script_config import ArgumentParser,default_value


def persist_recovery(db,directory,original,records):
    """One short transaction; distinct temporary files cannot race the main writer."""
    db.execute('BEGIN IMMEDIATE')
    try:
        current=db.execute('SELECT status,expected,detail,records FROM tasks WHERE protein=?',(original['protein'],)).fetchone()
        if current!=('error',original['expected'],original['detail'],original['records']):db.rollback();return False,[]
        stored=[];folder=directory/'contigs';folder.mkdir(exist_ok=True)
        for item in records:
            record=dict(item);sequence=record.pop('sequence').upper();validate_nucleotide(sequence)
            identifier=record['nucleotide_id'];digest=hashlib.sha256(sequence.encode()).hexdigest()
            prior=db.execute('SELECT sha256 FROM contigs WHERE id=?',(identifier,)).fetchone()
            if prior and prior[0]!=digest:raise ValueError('Conflicting nucleotide sequence: '+identifier)
            target=folder/(hashlib.sha256(identifier.encode()).hexdigest()[:24]+'.fna')
            if target.exists():
                with target.open() as f:old=list(fasta_records(f))
                if len(old)!=1 or hashlib.sha256(old[0][1].upper().encode()).hexdigest()!=digest:raise ValueError('Cached nucleotide file conflict: '+identifier)
            else:
                temporary=target.with_name(target.name+'.retry-'+str(os.getpid())+'.partial')
                with temporary.open('w') as f:
                    f.write('>'+record['header']+'\n')
                    for pos in range(0,len(sequence),80):f.write(sequence[pos:pos+80]+'\n')
                temporary.replace(target)
            record.update(length=len(sequence),sha256=digest,path=str(target));stored.append(record)
            db.execute('INSERT OR IGNORE INTO contigs VALUES (?,?,?,?,?)',(identifier,str(target),digest,len(sequence),json.dumps(record)))
        combined=json.loads(current[3]);seen={json.dumps(r,sort_keys=True) for r in combined}
        for record in stored:
            key=json.dumps(record,sort_keys=True)
            if key not in seen:combined.append(record);seen.add(key)
        db.execute("UPDATE tasks SET status='downloaded',detail='',records=? WHERE protein=?",(json.dumps(combined),original['protein']))
        db.commit();return True,combined
    except BaseException:db.rollback();raise


def run(args):
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'retry.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        database=args.root/'mgnify/state.sqlite'
        if not database.is_file():raise FileNotFoundError(database)
        if getattr(args,'capture_errors',False):
            if args.snapshot.exists():raise FileExistsError('Refusing to overwrite the error snapshot')
            with sqlite3.connect(database.resolve().as_uri()+'?mode=ro',uri=True) as source:
                source.row_factory=sqlite3.Row
                snapshot=[dict(r) for r in source.execute("SELECT * FROM tasks WHERE status='error' ORDER BY priority")]
            args.snapshot.parent.mkdir(parents=True,exist_ok=True);write_json(args.snapshot,snapshot)
        rows=json.loads(args.snapshot.read_text())
        if any(r['status']!='error' for r in rows):raise ValueError('Snapshot must contain only explicit error rows')
        if len({r['protein'] for r in rows})!=len(rows):raise ValueError('Snapshot has duplicate proteins')
        trace_lock=threading.Lock();results=[]
        db=sqlite3.connect(database.resolve().as_uri()+'?mode=rw',uri=True,timeout=default_value('nucleotide_common.py','state_sqlite_timeout_seconds'))
        def resolve(row):
            client=Client(args.root);get=client.session.get;trace=[]
            def traced(url,**kwargs):
                try:
                    response=get(url,**kwargs)
                    event=dict(protein=row['protein'],url=url,status_code=response.status_code)
                    trace.append(event)
                    with trace_lock:
                        with (args.output/'http_attempts.jsonl').open('a') as f:f.write(json.dumps(dict(at=now(),**event))+'\n')
                    return response
                except Exception as error:
                    trace.append(dict(url=url,error=repr(error)));raise
            client.session.get=traced
            try:return resolve_mgnify(client,row['protein'],row['expected'],args.mgnify_cache),None,trace
            except Exception as error:return [],dict(type=type(error).__name__,reason=getattr(error,'reason',None),detail=str(error)),trace
            finally:client.session.close()
        try:
            with ThreadPoolExecutor(max_workers=args.workers) as pool:
                futures={pool.submit(resolve,row):row for row in rows}
                for future in as_completed(futures):
                    original=futures[future];records,error,trace=future.result();applied=False;stored=[]
                    if records and args.apply:applied,stored=persist_recovery(db,args.root/'mgnify',original,records)
                    item=dict(protein=original['protein'],retrieved=bool(records),applied=applied,error=error,
                              records=stored if applied else [{k:v for k,v in r.items() if k!='sequence'} for r in records],http_attempts=trace)
                    results.append(item);write_json(args.output/'results.json',dict(updated=now(),requested=len(rows),finished=len(results),results=results));print(json.dumps(item),flush=True)
            unique={r['nucleotide_id']:r for item in results if item['applied'] for r in item['records']}
            with (args.output/'recovered_contigs.fna').open('wb') as out:
                for r in unique.values():
                    with Path(r['path']).open('rb') as f:
                        for block in iter(lambda:f.read(1024*1024),b''):out.write(block)
            summary=dict(completed=now(),requested=len(rows),retrieved=sum(r['retrieved'] for r in results),applied=sum(r['applied'] for r in results),
                         full_contigs=len(unique),failed=sum(not r['retrieved'] for r in results),
                         current_status_counts=dict(db.execute('SELECT status,count(*) FROM tasks GROUP BY status')),
                         snapshot=str(args.snapshot.resolve()),cache=str(args.mgnify_cache.resolve()),results=results)
            write_json(args.output/'summary.json',summary);print(json.dumps({k:v for k,v in summary.items() if k!='results'}),flush=True);return summary
        finally:db.close()


def main():
    p=ArgumentParser(source_id=__file__,description=__doc__)
    for name in ['root','mgnify-cache','snapshot','output']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--workers',type=int,required=True);p.add_argument('--apply',action='store_true',help='Merge only successful results into unchanged error tasks')
    p.add_argument('--capture-errors',action='store_true',help='Create the explicit snapshot from current error tasks; never overwrite an existing snapshot')
    args=p.parse_args()
    if args.workers<1:p.error('Workers must be positive')
    run(args)


if __name__=='__main__':main()
