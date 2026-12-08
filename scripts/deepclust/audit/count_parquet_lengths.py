#!/usr/bin/env python3
"""Count original sequence lengths above an explicit threshold in Parquet."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import time
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq


def save(path,data):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(data,indent=2)+'\n');tmp.replace(path)


def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def fingerprint(path):
    st=path.stat();return dict(path=str(path),bytes=st.st_size,mtime_ns=st.st_mtime_ns)


def count_long(array,threshold):
    if array.null_count:raise ValueError('Null sequence rows need explicit resolution')
    return int(pc.sum(pc.cast(pc.greater(pc.utf8_length(array),threshold),pa.int64())).as_py() or 0)


def prepare(config):
    cfg=json.loads(config.read_text());source=Path(cfg['parquet']);f=pq.ParquetFile(source)
    if not isinstance(cfg['length_threshold'],int) or cfg['length_threshold']<1:raise ValueError('Invalid length threshold')
    if cfg['tasks']<1 or cfg['tasks']>f.metadata.num_row_groups:raise ValueError('Invalid task count')
    if cfg['tasks']*4+10>=1000:raise ValueError('Large file count requires explicit permission')
    if cfg['sequence_column'] not in f.schema_arrow.names:raise ValueError('Sequence column absent')
    tasks=[];groups=f.metadata.num_row_groups
    for i in range(cfg['tasks']):
        start=i*groups//cfg['tasks'];stop=(i+1)*groups//cfg['tasks']
        tasks.append(dict(start=start,stop=stop,rows=sum(f.metadata.row_group(k).num_rows for k in range(start,stop))))
    checkpoints=[];resume=None
    if cfg.get('resume_from_run'):
        old=Path(cfg['resume_from_run']);old_manifest=json.loads((old/'manifest.json').read_text())
        old_sha=sha(old/'manifest.json')
        if old_manifest['source']!=fingerprint(source) or old_manifest['tasks']!=tasks or old_manifest['config']['sequence_column']!=cfg['sequence_column'] or old_manifest['length_threshold']!=cfg['length_threshold']:
            raise ValueError('Resume source, partition or length threshold differs')
        for i,task in enumerate(tasks,1):
            path=old/('task_%03d.json'%i)
            if not path.exists():continue
            state=json.loads(path.read_text());next_rg=state['next_rowgroup']
            if state['manifest_sha256']!=old_sha or not task['start']<=next_rg<=task['stop']:
                raise ValueError('Invalid checkpoint provenance or rowgroup')
            expected=sum(f.metadata.row_group(k).num_rows for k in range(task['start'],next_rg))
            if state['rows']!=expected or not 0<=state['rows_over_length']<=expected:
                raise ValueError('Invalid checkpoint row counts')
            checkpoints.append(dict(task=i,next_rowgroup=next_rg,rows=expected,rows_over_length=state['rows_over_length'],
                status='complete' if next_rg==task['stop'] else 'resumable',started=state['started'],updated=stamp()))
        resume=dict(path=str(old),manifest_sha256=old_sha,imported_rows=sum(s['rows'] for s in checkpoints),
            imported_tasks=len(checkpoints),policy='Import validated length counts only; original source and rowgroup partitions unchanged')
    out=Path(cfg['output']);out.mkdir()
    shutil.copy2(__file__,out/'runner.py');shutil.copy2(config,out/'config.json')
    save(out/'manifest.json',dict(created=stamp(),config=cfg,source=fingerprint(source),total_rows=f.metadata.num_rows,
        tasks=tasks,pyarrow_version=pa.__version__,runner_sha256=sha(out/'runner.py'),resume=resume,
        policy='Original sequence length strictly exceeds configured threshold; count each Parquet row once without deduplication',
        length_threshold=cfg['length_threshold']))
    for state in checkpoints:
        state['manifest_sha256']=sha(out/'manifest.json');save(out/('task_%03d.json'%state['task']),state)
    for mode in ('worker','merge'):
        (out/(mode+'.sh')).write_text('#!/bin/bash\nset -eu\nexec '+shlex.join([cfg['python'],str(out/'runner.py'),mode,'--run',str(out)])+'\n')
    print(json.dumps(dict(prepared=str(out),tasks=len(tasks),rows=f.metadata.num_rows)))


def worker(run,task):
    m=json.loads((run/'manifest.json').read_text());cfg=m['config'];work=m['tasks'][task-1]
    if fingerprint(Path(cfg['parquet']))!=m['source'] or sha(run/'runner.py')!=m['runner_sha256']:raise ValueError('Inputs changed')
    ident=sha(run/'manifest.json');path=run/('task_%03d.json'%task)
    state=dict(status='running',task=task,manifest_sha256=ident,next_rowgroup=work['start'],rows=0,rows_over_length=0,started=stamp())
    if path.exists():
        state=json.loads(path.read_text())
        if state['manifest_sha256']!=ident:raise ValueError('Resume manifest mismatch')
        if state['status']=='complete':return
        state['status']='running'
    f=pq.ParquetFile(cfg['parquet']);last=time.monotonic();save(path,state)
    try:
        for rg in range(state['next_rowgroup'],work['stop']):
            count=0;over_length=0
            for batch in f.iter_batches(batch_size=cfg['batch_size'],row_groups=[rg],columns=[cfg['sequence_column']],use_threads=False):
                count+=batch.num_rows
                over_length+=count_long(batch.column(0),cfg['length_threshold'])
            if count!=f.metadata.row_group(rg).num_rows:raise ValueError('Rowgroup count mismatch')
            state.update(next_rowgroup=rg+1,rows=state['rows']+count,updated=stamp())
            state['rows_over_length']+=over_length
            save(path,state)
            if time.monotonic()-last>=cfg['progress_seconds']:print(json.dumps(state),flush=True);last=time.monotonic()
        if state['rows']!=work['rows']:raise ValueError('Task row count mismatch')
        state.update(status='complete',finished=stamp());save(path,state)
    except BaseException as e:
        state.update(status='failed',error=type(e).__name__,updated=stamp());save(path,state);raise


def merge(run):
    m=json.loads((run/'manifest.json').read_text());states=[]
    for i,task in enumerate(m['tasks'],1):
        s=json.loads((run/('task_%03d.json'%i)).read_text())
        if s['status']!='complete' or s['manifest_sha256']!=sha(run/'manifest.json') or s['rows']!=task['rows']:raise ValueError('Incomplete or mismatched task')
        states.append(s)
    total=sum(s['rows'] for s in states)
    if total!=m['total_rows']:raise ValueError('Global row count mismatch')
    result=dict(status='complete',finished=stamp(),rows=total,policy=m['policy'],
        manifest_sha256=sha(run/'manifest.json'),length_threshold=m['length_threshold'],
        rows_over_length=sum(s['rows_over_length'] for s in states))
    save(run/'summary.json',result)


def submit(run):
    if (run/'submission.json').exists():raise ValueError('Already submitted')
    m=json.loads((run/'manifest.json').read_text());s=m['config']['scheduler'];(run/'logs').mkdir()
    base=[s['qsub'],'-clear','-terse','-P',s['project'],'-q',s['queue'],'-S',s['shell'],'-wd',str(run),'-o',str(run/'logs'),'-e',str(run/'logs')]
    cmd=base+['-N','parquet_length','-t','1-'+str(len(m['tasks'])),'-tc',str(s['max_parallel_jobs']),'-pe',s['parallel_environment'],str(s['slots']),'-l',s['worker_resources'],str(run/'worker.sh')]
    job=subprocess.check_output(cmd,text=True).strip().split('.')[0];receipt=dict(array_job_id=job,array_command=cmd,submitted=stamp());save(run/'submission.json',receipt)
    cmd=base+['-N','parquet_length_merge','-hold_jid',job,'-l',s['merge_resources'],str(run/'merge.sh')]
    receipt.update(merge_job_id=subprocess.check_output(cmd,text=True).strip(),merge_command=cmd);save(run/'submission.json',receipt);print(json.dumps(receipt))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['prepare','submit','worker','merge']);p.add_argument('--config',type=Path);p.add_argument('--run',type=Path);p.add_argument('--task',type=int);a=p.parse_args()
    if a.mode=='prepare':prepare(a.config)
    elif a.mode=='submit':submit(a.run)
    elif a.mode=='worker':worker(a.run,a.task or int(os.environ['SGE_TASK_ID']))
    else:
        try:merge(a.run)
        except Exception as e:save(a.run/'summary.json',dict(status='failed',error=str(e),updated=stamp()));raise
