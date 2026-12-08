#!/usr/bin/env python3
"""Resume a stopped BLAST-volume hmmscan from a verified accession checkpoint.

The original manifest and scientific parameters are immutable. A complete query
prefix is retained and the boundary query is searched again. No live job is
cancelled by this tool. Only hmmscan (independent protein queries) is supported.
"""
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

import argparse
from array import array
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import time

from scripts.deepclust.search.compare_hit_sequence_duplicates import Volume
from scripts.deepclust.search.search_hmm_shards import now, sha, save, normalize_scan, rows


def table_snapshot(path, fields, query_column):
    """Keep only newline-terminated rows; remember first byte of each query."""
    data=Path(path).read_bytes(); starts={}; order=[]; offset=0
    for line in data.splitlines(keepends=True):
        if not line.endswith(b'\n'):break
        if line.strip() and not line.startswith(b'#'):
            values=line.split()
            if len(values)<fields:raise ValueError('Malformed complete row: '+str(path))
            accession=values[query_column].decode()
            if accession not in starts:
                starts[accession]=offset;order.append(accession)
            elif order[-1]!=accession:
                raise ValueError('Noncontiguous query rows: '+accession)
        offset+=len(line)
    return dict(path=str(path),bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),starts=starts,order=order)


def checkpoint(run, task, accession=None):
    run=Path(run);manifest=json.loads((run/'manifest.json').read_text())
    if not isinstance(task,int) or not 1<=task<=len(manifest['volumes']):raise ValueError('Invalid shard number')
    if manifest['config'].get('engine')!='hmmscan':raise ValueError('Only hmmscan checkpoints are supported')
    item=manifest['volumes'][task-1]
    if 'extract_command' in item:raise ValueError('Checkpoint seek requires a physical BLAST volume')
    tables={name:table_snapshot(run/f'shard_{task:03d}.{name}.partial',fields,col)
            for name,fields,col in [('hits',18,2),('domains',22,3)]}
    common=set(tables['hits']['starts']) & set(tables['domains']['starts'])
    if accession is None:
        accession=next((a for a in reversed(tables['hits']['order']) if a in common),None)
    if accession is None or accession not in common:
        raise ValueError('No checkpoint accession present in both complete-row tables')
    volume=Volume(item['prefix'],map_sequences=False)
    try:
        oid=volume.find(accession)
        if oid is None or volume.title(oid)!=accession:raise ValueError('Exact checkpoint accession not found in source volume')
        if (oid and volume.title(oid-1)==accession) or (oid+1<volume.count and volume.title(oid+1)==accession):
            raise ValueError('Ambiguous repeated checkpoint accession')
        if volume.count!=item['sequences']:raise ValueError('Volume sequence count changed')
        for table in tables.values():
            before=table['order'].index(accession)
            # Verify neighboring query groups against physical record order.
            check=table['order'][max(0,before-1):before+2]
            positions=[volume.find(a) for a in check]
            if any(o is None for o in positions) or positions!=sorted(set(positions)):
                raise ValueError('Query order does not match BLAST record order')
        offsets=array('I',volume.pin[volume.sequences:volume.sequences+4*(oid+1)])
        if sys.byteorder=='little':offsets.byteswap()
        limit=manifest['config']['length_limit']
        excluded=[]
        for o in range(oid):
            length=offsets[o+1]-offsets[o]-1
            if length>limit:
                excluded.append(dict(oid=o,accession=volume.title(o),original_length=length,reason='length_exceeds_limit'))
        result=dict(task=task,accession=accession,start_oid_zero_based=oid,
                    prefix_input_records=oid,prefix_excluded=excluded,
                    suffix_input_records=volume.count-oid,total_records=volume.count,
                    volume=item['prefix'],manifest_sha256=sha(run/'manifest.json'),captured=now(),
                    tables={name:{k:v for k,v in table.items() if k not in ['starts','order']} |
                            dict(prefix_bytes=table['starts'][accession]) for name,table in tables.items()})
        return result
    finally:volume.close()


def ensure_stopped(qstat, job_ids, task):
    """Fail closed if the scheduler cannot be queried or a source task exists."""
    output=subprocess.check_output([qstat,'-u',os.environ.get('USER','tolstoy')],text=True,timeout=30)
    for line in output.splitlines():
        fields=line.split()
        if not fields or fields[0] not in {str(x) for x in job_ids if x}:continue
        # Nonarray jobs have no task column. A matching source ID blocks resume.
        if task is None or len(fields)<10 or fields[-1]==str(task) or '-' in fields[-1]:
            raise RuntimeError('Source job/task still exists; refusing to restart a live shard')


def verify_inputs(run, manifest, task):
    cfg=manifest['config']
    for name,digest in manifest['frozen_files'].items():
        if sha(run/name)!=digest:raise ValueError('Frozen run file changed: '+name)
    for key,value in manifest['executables'].items():
        if sha(cfg[key])!=value['sha256']:raise ValueError('Executable changed: '+key)
    for item in manifest['volumes'][task-1]['fingerprints']:
        path=Path(item['path']);st=path.stat()
        if st.st_size!=item['bytes'] or st.st_mtime_ns!=item['mtime_ns']:raise ValueError('BLAST volume changed')
        if 'sha256' in item and sha(path)!=item['sha256']:raise ValueError('BLAST index changed')


def resume(cfg, task):
    if task in cfg.get('excluded_tasks',[]):raise ValueError('Shard explicitly excluded from continuation')
    run=Path(cfg['run']);base=f'shard_{task:03d}';prefix=run/base
    receipt=run/(base+'.complete.json')
    if receipt.exists():raise ValueError('Refusing to modify a completed shard')
    state_path=run/(base+'.status.json');old=json.loads(state_path.read_text())
    ensure_stopped(cfg['qstat'],[cfg['source_job_id'],old.get('job_id')],task)
    manifest=json.loads((run/'manifest.json').read_text());settings=manifest['config']
    if old.get('manifest_sha256')!=sha(run/'manifest.json'):raise ValueError('Original status has a different manifest')
    expected=[settings['hmmscan'],'--qformat','fasta','--cpu',str(settings['hmm_threads']),
              '-Z',str(len(manifest['models'])),'--cut_ga','--noali','--tblout',str(run/(base+'.hits.partial')),
              '--domtblout',str(run/(base+'.domains.partial')),'-o','/dev/null',str(run/'model.hmm'),'-']
    if old.get('search_command')!=expected:raise ValueError('Original HMMER command differs from the supported immutable settings')
    verify_inputs(run,manifest,task)
    cp=checkpoint(run,task,cfg.get('accessions',{}).get(str(task)))
    accounting_path=Path(cfg['checkpoint_root'])/'submission.json'
    prior_wallclock=None
    if accounting_path.exists():
        accounting=json.loads(accounting_path.read_text()).get('accounting',{}).get(str(task))
        if accounting:prior_wallclock=float(accounting['ru_wallclock'].split()[0])
    destination=Path(cfg['checkpoint_root'])/base
    destination.parent.mkdir(parents=True,exist_ok=True)
    destination.mkdir()  # Atomic ownership; never overwrite a previous attempt.
    cp.update(original_status=old,tool_sha256=sha(__file__),status='prepared')
    for name,info in cp['tables'].items():
        repaired=destination/('prefix.'+name+'.tbl')
        with Path(info['path']).open('rb') as source:
            repaired.write_bytes(source.read(info['prefix_bytes']))
        info['repaired_prefix_sha256']=sha(repaired)
    save(destination/'checkpoint.json',cp)
    alias=destination/'suffix'
    alias.with_suffix('.pal').write_text('TITLE accession checkpoint continuation\nDBLIST '+
        json.dumps(cp['volume'])+'\nFIRST_OID '+str(cp['start_oid_zero_based']+1)+
        '\nLAST_OID '+str(cp['total_records'])+'\n')
    # A bounded lookup verifies BLAST itself resolves the intended first record.
    probe=destination/'probe.pal'
    probe.write_text(alias.with_suffix('.pal').read_text().replace('LAST_OID '+str(cp['total_records']),
                     'LAST_OID '+str(cp['start_oid_zero_based']+1)))
    try:
        title=subprocess.check_output([settings['blastdbcmd'],'-db',str(probe.with_suffix('')),
                                      '-entry','all','-outfmt','%t'],text=True,timeout=60).strip().split()[0]
        if title!=cp['accession']:raise ValueError('BLAST alias starts at wrong accession')
    finally:probe.unlink()
    extraction=[settings['blastdbcmd'],'-db',str(alias),'-entry','all','-outfmt','%f']
    filtering=[str(run/'filter_fasta_length'),str(settings['length_limit']),
               str(destination/'suffix.qc.json'),str(destination/'suffix.excluded.tsv.gz')]
    command=[settings['hmmscan'],'--qformat','fasta','--cpu',str(settings['hmm_threads']),
             '-Z',str(len(manifest['models'])),'--cut_ga','--noali',
             '--tblout',str(destination/'suffix.hits.partial'),
             '--domtblout',str(destination/'suffix.domains.partial'),
             '-o','/dev/null',str(run/'model.hmm'),'-']
    state=dict(status='running',task=task,started=now(),hostname=socket.getfqdn(),
               job_id=os.environ.get('JOB_ID'),volume=cp['volume'],manifest_sha256=cp['manifest_sha256'],
               extract_command=extraction,filter_command=filtering,search_command=command,
               continuation=dict(checkpoint=str(destination/'checkpoint.json'),accession=cp['accession'],
                                 preserved_input_records=cp['prefix_input_records']))
    save(state_path,state);start=time.monotonic();processes=[]
    try:
        with (destination/'worker.log').open('wb') as log:
            producer=subprocess.Popen(extraction,stdout=subprocess.PIPE,stderr=log);processes.append(producer)
            filtered=subprocess.Popen(filtering,stdin=producer.stdout,stdout=subprocess.PIPE,stderr=log)
            processes.append(filtered);producer.stdout.close()
            consumer=subprocess.Popen(command,stdin=filtered.stdout,stdout=log,stderr=log)
            processes.append(consumer);filtered.stdout.close()
            codes=[consumer.wait(),filtered.wait(),producer.wait()]
        if any(codes):raise RuntimeError('Continuation pipeline failed: '+str(codes))
        suffix_qc=json.loads((destination/'suffix.qc.json').read_text())
        if not suffix_qc['complete'] or suffix_qc['input_records']!=cp['suffix_input_records']:
            raise ValueError('Suffix extraction count does not reconcile')
        if suffix_qc['retained_records']+suffix_qc['excluded_records']!=suffix_qc['input_records']:
            raise ValueError('Suffix filter counts do not reconcile')
        outputs={}
        # Original tables stay byte-for-byte intact at their original paths.
        for name,nfields in [('hits',18),('domains',22)]:
            original=run/(base+'.'+name+'.partial');info=cp['tables'][name]
            if sha(original)!=info['sha256']:raise ValueError('Stopped table changed during continuation')
            suffix=destination/('suffix.'+name+'.partial');data=suffix.read_bytes()
            if b'# [ok]' not in data[-4096:]:raise ValueError('Missing HMMER completion marker')
            combined=destination/('combined.'+name+'.tbl')
            repaired=destination/('prefix.'+name+'.tbl')
            if sha(repaired)!=info['repaired_prefix_sha256']:raise ValueError('Repaired prefix changed')
            with combined.open('wb') as out:
                out.write(repaired.read_bytes());out.write(data)
            # Validate every assembled row before replacing any original file.
            count=sum(1 for _ in rows(combined,nfields))
            normalized=destination/('normalized.'+name+'.tbl');normalize_scan(combined,normalized,nfields)
            outputs[name]=dict(path=base+'.'+name+'.tbl',sha256=sha(normalized),rows=count)
            outputs[name+'_hmmscan']=dict(path=base+'.'+name+'.hmmscan.tbl',sha256=sha(combined))
        qc=dict(complete=True,input_records=cp['total_records'],length_limit=settings['length_limit'],
                excluded_records=len(cp['prefix_excluded'])+suffix_qc['excluded_records'])
        qc['retained_records']=qc['input_records']-qc['excluded_records']
        if qc['retained_records']!=cp['prefix_input_records']-len(cp['prefix_excluded'])+suffix_qc['retained_records']:
            raise ValueError('Full-shard counts do not reconcile')
        excluded_path=destination/'combined.excluded.tsv.gz'
        with gzip.open(excluded_path,'wt',compresslevel=1) as out:
            out.write('oid\taccession\toriginal_length\treason\n')
            for row in cp['prefix_excluded']:
                out.write('\t'.join(str(row[k]) for k in ['oid','accession','original_length','reason'])+'\n')
            with gzip.open(destination/'suffix.excluded.tsv.gz','rt') as source:
                next(source)
                for line in source:
                    values=line.rstrip('\n').split('\t');values[0]=str(int(values[0])+cp['start_oid_zero_based'])
                    out.write('\t'.join(values)+'\n')
        # Publication is after all validation. Completion receipt is written last.
        for name in ['hits','domains']:
            (destination/('combined.'+name+'.tbl')).rename(run/outputs[name+'_hmmscan']['path'])
            (destination/('normalized.'+name+'.tbl')).rename(run/outputs[name]['path'])
        excluded_path.replace(run/(base+'.excluded.tsv.gz'));save(run/(base+'.qc.json'),qc)
        for name,suffix in [('excluded','.excluded.tsv.gz'),('qc','.qc.json')]:
            path=run/(base+suffix);outputs[name]=dict(path=path.name,sha256=sha(path))
        cp.update(status='complete',finished=now(),suffix_qc=suffix_qc,outputs=outputs)
        save(destination/'checkpoint.json',cp)
        continuation_elapsed=time.monotonic()-start
        state.update(status='complete',finished=now(),elapsed_seconds=continuation_elapsed+(prior_wallclock or 0),
                     continuation_elapsed_seconds=continuation_elapsed,original_wallclock_seconds=prior_wallclock,
                     runtime_accounting_complete=prior_wallclock is not None,
                     qc=qc,target_sequences=qc['retained_records'],outputs=outputs,
                     extract_returncode=0,filter_returncode=0,search_returncode=0)
        save(receipt,state)
    except BaseException as error:
        for proc in reversed(processes):
            if proc.poll() is None:proc.terminate()
        for proc in processes:proc.wait()
        state.update(status='failed',finished=now(),error=str(error))
        raise
    finally:save(state_path,state)
    return state


def parse_accounting(text):
    records={};record={}
    for line in text.splitlines()+['======']:
        if line.startswith('======'):
            if record.get('taskid','').isdigit() and record.get('pe_taskid')=='NONE':
                records[int(record['taskid'])]=record
            record={};continue
        values=line.split(None,1)
        if len(values)==2:record[values[0]]=values[1].strip()
    return records


def timeout_record(record, cfg):
    """Only abnormal exits at the configured wallclock limit, not user deletion."""
    runtime=float(record.get('ru_wallclock','0').split()[0])
    code=int(record.get('exit_status','0').split()[0])
    return (record.get('jobnumber')==str(cfg['source_job_id']) and
            record.get('deleted_by')=='NONE' and code in cfg['timeout_exit_statuses'] and
            cfg['source_runtime_seconds']-cfg['timeout_tolerance_seconds']<=runtime<=
            cfg['source_runtime_seconds']+cfg['timeout_tolerance_seconds'])


def recover_timeouts(cfg, config_path):
    """Run only after the original array ends; schedule stopped suffixes held first."""
    ensure_stopped(cfg['qstat'],[cfg['source_job_id']],None)
    root=Path(cfg['checkpoint_root']);root.mkdir(parents=True,exist_ok=True)
    receipt_path=root/'submission.json'
    if receipt_path.exists():raise ValueError('Continuation submission already recorded')
    run=Path(cfg['run']);manifest=json.loads((run/'manifest.json').read_text())
    excluded=cfg.get('excluded_tasks',[])
    if not isinstance(excluded,list) or any(type(i) is not int or not 1<=i<=len(manifest['volumes']) for i in excluded):
        raise ValueError('excluded_tasks must be a list of valid one-based shard numbers')
    incomplete=[i for i in range(1,len(manifest['volumes'])+1) if not (run/f'shard_{i:03d}.complete.json').exists()]
    pending=[i for i in incomplete if i not in excluded]
    # qacct may lag the disappearance of a finished task from qstat.
    accounting={}
    for attempt in range(cfg['accounting_attempts'] if pending else 0):
        result=subprocess.run([cfg['qacct'],'-j',str(cfg['source_job_id'])],text=True,
                              stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=cfg['accounting_timeout_seconds'])
        if result.returncode==0:accounting=parse_accounting(result.stdout)
        if all(i in accounting for i in pending):break
        if attempt+1<cfg['accounting_attempts']:time.sleep(cfg['accounting_retry_seconds'])
    selected=[i for i in pending if i in accounting and timeout_record(accounting[i],cfg)]
    unresolved=[dict(task=i,reason='Missing accounting or not a verified wallclock-limit exit',accounting=accounting.get(i))
                for i in pending if i not in selected]
    unresolved.extend(dict(task=i,reason='Excluded from automatic retries by configuration; result remains required for merge')
                      for i in incomplete if i in excluded)
    # Includes per-task scheduler logs, repaired copies, suffix tables, final tables,
    # manifests and temporary publication files. Shared files included separately.
    estimate=24*len(selected)+50
    if estimate>=1000 and not cfg.get('file_count_explicitly_approved',False):
        raise ValueError(f'Estimated {estimate} new files; explicit file-count permission required')
    receipt=dict(status='preparing',created=now(),source_job_id=cfg['source_job_id'],
                 selected_tasks=selected,excluded_tasks=sorted(set(excluded)),unresolved=unresolved,estimated_new_files=estimate,
                 accounting={str(i):accounting[i] for i in selected},jobs=[])
    save(receipt_path,receipt)
    scheduler=cfg['scheduler'];(root/'logs').mkdir(exist_ok=True)
    try:
        for task in selected:
            # Validate the accession boundary before submitting this task.
            checkpoint(run,task)
            command=[cfg['qsub'],'-clear','-terse','-h','-P',scheduler['project'],'-q',scheduler['queue'],
                     '-wd',str(run),'-o',str(root/'logs'),'-e',str(root/'logs'),
                     '-N',scheduler['job_name']+f'_{task:03d}','-pe',scheduler['parallel_environment'],
                     str(scheduler['slots']),'-l',scheduler['worker_resources'],'-b','y',
                     cfg['python'],str(Path(__file__).resolve()),'resume','--config',str(config_path),'--task',str(task)]
            job=subprocess.check_output(command,text=True,timeout=60).strip().split('.')[0]
            receipt['jobs'].append(dict(task=task,job_id=job,command=command));save(receipt_path,receipt)
        # This farm forbids qalter -hold_jid. Preserve the old merger on user hold
        # and submit a new merger with immutable dependencies at creation.
        subprocess.run([cfg['qhold'],str(cfg['merge_job_id'])],check=True,timeout=60)
        if not unresolved:
            dependencies=[os.environ['JOB_ID']]+[j['job_id'] for j in receipt['jobs']]
            command=[cfg['qsub'],'-clear','-terse','-h','-hold_jid',','.join(dependencies),
                     '-P',scheduler['project'],'-q',scheduler['queue'],'-S','/bin/bash',
                     '-wd',str(run),'-o',str(root/'logs'),'-e',str(root/'logs'),
                     '-N',scheduler['merge_job_name'],'-l',scheduler['merge_resources'],str(run/'merge.sh')]
            merge_id=subprocess.check_output(command,text=True,timeout=60).strip().split('.')[0]
            receipt['continuation_merge_job']=dict(job_id=merge_id,command=command);save(receipt_path,receipt)
        for job in receipt['jobs']:
            subprocess.run([cfg['qrls'],job['job_id']],check=True,timeout=60)
        if not unresolved:subprocess.run([cfg['qrls'],merge_id],check=True,timeout=60)
        receipt.update(status='submitted' if not unresolved else 'submitted_with_unresolved_failures',finished=now())
        save(receipt_path,receipt)
    except BaseException as error:
        # Never release merge on a failed controller; preserve submitted jobs held.
        subprocess.run([cfg['qhold'],str(cfg['merge_job_id'])],check=False,timeout=60)
        receipt.update(status='failed',error=str(error),finished=now());save(receipt_path,receipt)
        raise
    return receipt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['inspect','resume','recover-timeouts']);p.add_argument('--run',type=Path)
    p.add_argument('--task',type=int);p.add_argument('--accession')
    p.add_argument('--config',type=Path);args=p.parse_args()
    if args.mode!='recover-timeouts' and args.task is None:p.error('--task is required')
    if args.mode=='inspect':result=checkpoint(args.run,args.task,args.accession)
    elif args.mode=='resume':
        cfg=json.loads(args.config.read_text())
        if args.accession:cfg.setdefault('accessions',{})[str(args.task)]=args.accession
        result=resume(cfg,args.task)
    else:
        cfg=json.loads(args.config.read_text())
        try:result=recover_timeouts(cfg,args.config.resolve())
        except BaseException:
            subprocess.run([cfg['qhold'],str(cfg['merge_job_id'])],check=False,timeout=60)
            raise
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
