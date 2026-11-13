#!/usr/bin/env python3
"""Count rows containing X in an explicit sequence Parquet column, once per row."""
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


def count_batch(array):
    if array.null_count:raise ValueError('Null sequence rows need explicit resolution')
    if not (pa.types.is_string(array.type) or pa.types.is_large_string(array.type)):
        raise ValueError('Expected an Arrow string sequence column')
    return int(pc.sum(pc.cast(pc.match_substring(array,pattern='X',ignore_case=True),pa.int64())).as_py() or 0)


def count_long(array,threshold):
    if array.null_count:raise ValueError('Null sequence rows need explicit resolution')
    return int(pc.sum(pc.cast(pc.greater(pc.utf8_length(array),threshold),pa.int64())).as_py() or 0)


def prepare(config):
    cfg=json.loads(config.read_text());source=Path(cfg['parquet']);f=pq.ParquetFile(source)
    if cfg.get('length_threshold') is not None and (not isinstance(cfg['length_threshold'],int) or cfg['length_threshold']<1):raise ValueError('Invalid optional length threshold')
    if cfg['tasks']<1 or cfg['tasks']>f.metadata.num_row_groups:raise ValueError('Invalid task count')
    if cfg['tasks']*4+10>=1000:raise ValueError('Large file count requires explicit permission')
    if cfg['sequence_column'] not in f.schema_arrow.names:raise ValueError('Sequence column absent')
    tasks=[];groups=f.metadata.num_row_groups
    for i in range(cfg['tasks']):
        start=i*groups//cfg['tasks'];stop=(i+1)*groups//cfg['tasks']
        tasks.append(dict(start=start,stop=stop,rows=sum(f.metadata.row_group(k).num_rows for k in range(start,stop))))
    out=Path(cfg['output']);out.mkdir()
    shutil.copy2(__file__,out/'runner.py');shutil.copy2(config,out/'config.json')
    save(out/'manifest.json',dict(created=stamp(),config=cfg,source=fingerprint(source),total_rows=f.metadata.num_rows,
        tasks=tasks,pyarrow_version=pa.__version__,runner_sha256=sha(out/'runner.py'),
        policy='At least one X or x in the original sequence; count each Parquet row once, without deduplication or length filtering',
        length_threshold=cfg.get('length_threshold')))
    for mode in ('worker','merge'):
        (out/(mode+'.sh')).write_text('#!/bin/bash\nset -eu\nexec '+shlex.join([cfg['python'],str(out/'runner.py'),mode,'--run',str(out)])+'\n')
    print(json.dumps(dict(prepared=str(out),tasks=len(tasks),rows=f.metadata.num_rows)))


def worker(run,task):
    m=json.loads((run/'manifest.json').read_text());cfg=m['config'];work=m['tasks'][task-1]
    if fingerprint(Path(cfg['parquet']))!=m['source'] or sha(run/'runner.py')!=m['runner_sha256']:raise ValueError('Inputs changed')
    ident=sha(run/'manifest.json');path=run/('task_%03d.json'%task)
    state=dict(status='running',task=task,manifest_sha256=ident,next_rowgroup=work['start'],rows=0,rows_with_x=0,started=stamp())
    if cfg.get('length_threshold') is not None:state['rows_over_length']=0
    if path.exists():
        state=json.loads(path.read_text())
        if state['manifest_sha256']!=ident:raise ValueError('Resume manifest mismatch')
        if state['status']=='complete':return
        state['status']='running'
    f=pq.ParquetFile(cfg['parquet']);last=time.monotonic();save(path,state)
    try:
        for rg in range(state['next_rowgroup'],work['stop']):
            count=0;with_x=0;over_length=0
            for batch in f.iter_batches(batch_size=cfg['batch_size'],row_groups=[rg],columns=[cfg['sequence_column']],use_threads=False):
                count+=batch.num_rows;with_x+=count_batch(batch.column(0))
                if cfg.get('length_threshold') is not None:over_length+=count_long(batch.column(0),cfg['length_threshold'])
            if count!=f.metadata.row_group(rg).num_rows:raise ValueError('Rowgroup count mismatch')
            state.update(next_rowgroup=rg+1,rows=state['rows']+count,rows_with_x=state['rows_with_x']+with_x,updated=stamp())
            if cfg.get('length_threshold') is not None:state['rows_over_length']+=over_length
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
    total=sum(s['rows'] for s in states);with_x=sum(s['rows_with_x'] for s in states)
    if total!=m['total_rows']:raise ValueError('Global row count mismatch')
    result=dict(status='complete',finished=stamp(),rows=total,rows_with_x=with_x,rows_without_x=total-with_x,
        percent_with_x=100*with_x/total,policy=m['policy'],manifest_sha256=sha(run/'manifest.json'))
    if m.get('length_threshold') is not None:result.update(length_threshold=m['length_threshold'],rows_over_length=sum(s['rows_over_length'] for s in states))
    save(run/'summary.json',result)


def submit(run):
    if (run/'submission.json').exists():raise ValueError('Already submitted')
    m=json.loads((run/'manifest.json').read_text());s=m['config']['scheduler'];(run/'logs').mkdir()
    base=[s['qsub'],'-clear','-terse','-P',s['project'],'-q',s['queue'],'-S',s['shell'],'-wd',str(run),'-o',str(run/'logs'),'-e',str(run/'logs')]
    cmd=base+['-N','parquet_x','-t','1-'+str(len(m['tasks'])),'-tc',str(s['max_parallel_jobs']),'-pe',s['parallel_environment'],str(s['slots']),'-l',s['worker_resources'],str(run/'worker.sh')]
    job=subprocess.check_output(cmd,text=True).strip().split('.')[0];receipt=dict(array_job_id=job,array_command=cmd,submitted=stamp());save(run/'submission.json',receipt)
    cmd=base+['-N','parquet_x_merge','-hold_jid',job,'-l',s['merge_resources'],str(run/'merge.sh')]
    receipt.update(merge_job_id=subprocess.check_output(cmd,text=True).strip(),merge_command=cmd);save(run/'submission.json',receipt);print(json.dumps(receipt))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['prepare','submit','worker','merge']);p.add_argument('--config',type=Path);p.add_argument('--run',type=Path);p.add_argument('--task',type=int);a=p.parse_args()
    if a.mode=='prepare':prepare(a.config)
    elif a.mode=='submit':submit(a.run)
    elif a.mode=='worker':worker(a.run,a.task or int(os.environ['SGE_TASK_ID']))
    else:
        try:merge(a.run)
        except Exception as e:save(a.run/'summary.json',dict(status='failed',error=str(e),updated=stamp()));raise
