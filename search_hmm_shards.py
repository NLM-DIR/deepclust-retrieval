#!/usr/bin/env python3
"""Search one HMM against BLAST volumes via streaming FASTA on SGE."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import datetime
import hashlib
import gzip
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import socket
import subprocess
import time

from search_diamond_shards import leaf_volumes


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda:handle.read(1024*1024),b''):digest.update(chunk)
    return digest.hexdigest()


def save(path,data):
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(data,indent=2)+'\n');temp.replace(path)


def rows(path,fields):
    with path.open() as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():continue
            values=line.rstrip('\n').split(maxsplit=fields)
            if len(values)<fields:raise ValueError('Malformed HMMER table: '+str(path))
            yield values[:fields]+[' '.join(values[fields:])]


def worker(run,task):
    m=json.loads((run/'manifest.json').read_text());cfg=m['config'];volume=m['volumes'][task-1]
    for name,digest in m['frozen_files'].items():
        if sha(run/name)!=digest:raise ValueError('Frozen run input changed: '+name)
    for key in m['executables']:
        if sha(cfg[key])!=m['executables'][key]['sha256']:raise ValueError('Executable changed: '+key)
    for item in volume['fingerprints']:
        p=Path(item['path']);s=p.stat()
        if s.st_size!=item['bytes'] or s.st_mtime_ns!=item['mtime_ns']:raise ValueError('BLAST input changed')
        if 'sha256' in item and sha(p)!=item['sha256']:raise ValueError('BLAST index changed')
    prefix=run/('shard_%03d'%task)
    receipt=prefix.with_suffix('.complete.json')
    if receipt.exists():raise ValueError('Refusing to overwrite completed shard')
    extract=volume['extract_command'] if 'extract_command' in volume else [cfg['blastdbcmd'],'-db',volume['prefix'],'-entry','all','-outfmt','%f']
    filter_command=[str(run/'filter_fasta_length'),str(cfg['length_limit']),str(prefix.with_suffix('.qc.json')),
                    str(prefix.with_suffix('.excluded.tsv.gz'))]
    search=[cfg['hmmsearch'],'--tformat','fasta','--cpu',str(cfg['hmm_threads']),
            '-Z',str(m['total_sequences']),'--cut_ga','--noali',
            '--tblout',str(prefix.with_suffix('.hits.partial')),
            '--domtblout',str(prefix.with_suffix('.domains.partial')),
            str(run/'model.hmm'),'-']
    state=dict(status='running',task=task,started=now(),hostname=socket.getfqdn(),
               volume=volume['prefix'],extract_command=extract,filter_command=filter_command,search_command=search,
               manifest_sha256=sha(run/'manifest.json'),job_id=os.environ.get('JOB_ID'))
    save(prefix.with_suffix('.status.json'),state);started=time.monotonic()
    try:
        with prefix.with_suffix('.extract.log').open('wb') as elog,prefix.with_suffix('.hmm.log').open('wb') as hlog:
            producer=subprocess.Popen(extract,stdout=subprocess.PIPE,stderr=elog)
            processes=[producer]
            try:
                filtered=subprocess.Popen(filter_command,stdin=producer.stdout,stdout=subprocess.PIPE,stderr=elog)
                processes.append(filtered);producer.stdout.close()
                consumer=subprocess.Popen(cfg['resource_monitor']+['-o',str(prefix.with_suffix('.resources.txt'))]+search,
                    stdin=filtered.stdout,stdout=hlog,stderr=subprocess.STDOUT)
                processes.append(consumer);filtered.stdout.close()
                search_rc=consumer.wait();filter_rc=filtered.wait();extract_rc=producer.wait()
            except BaseException:
                for process in reversed(processes):
                    if process.poll() is None:process.terminate()
                for process in processes:process.wait()
                raise
        state.update(extract_returncode=extract_rc,filter_returncode=filter_rc,search_returncode=search_rc)
        if extract_rc or filter_rc or search_rc:raise RuntimeError('Sequence extraction, length exclusion or HMM search failed; see logs')
        qc=json.loads(prefix.with_suffix('.qc.json').read_text())
        expected_records=volume['sequences']
        if volume.get('extraction_receipt'):
            extracted=json.loads((run/volume['extraction_receipt']).read_text())
            if extracted['status']!='complete' or not extracted['streamed_fasta']:raise RuntimeError('Incomplete Parquet extraction')
            if extracted['streamed_records']!=extracted['cluster_members']:raise RuntimeError('Extracted member counts disagree')
            expected_records=extracted['cluster_members'];state['extraction']=extracted
        if not qc['complete'] or qc['input_records']!=expected_records or qc['input_records']!=qc['retained_records']+qc['excluded_records'] or qc['length_limit']!=cfg['length_limit']:
            raise RuntimeError('Filter counts do not reconcile with input records')
        log=prefix.with_suffix('.hmm.log').read_text()
        count=re.search(r'Target sequences:\s+(\d+)',log)
        if not count or int(count[1])!=qc['retained_records'] or '[ok]' not in log:
            raise RuntimeError('HMMER target count/completion does not match retained input records')
        outputs={}
        for name,nfields in [('hits',18),('domains',22)]:
            partial=prefix.with_suffix('.'+name+'.partial');count=sum(1 for _ in rows(partial,nfields))
            final=prefix.with_suffix('.'+name+'.tbl');partial.replace(final)
            outputs[name]=dict(path=final.name,sha256=sha(final),rows=count)
        for name,suffix in [('qc','.qc.json'),('excluded','.excluded.tsv.gz')]:
            path=prefix.with_suffix(suffix);outputs[name]=dict(path=path.name,sha256=sha(path))
        state.update(status='complete',outputs=outputs,qc=qc,target_sequences=qc['retained_records'],finished=now(),elapsed_seconds=time.monotonic()-started)
        save(receipt,state)
    except BaseException as error:
        state.update(status='failed',error=str(error),finished=now(),elapsed_seconds=time.monotonic()-started)
        raise
    finally:save(prefix.with_suffix('.status.json'),state)


def merge(run):
    m=json.loads((run/'manifest.json').read_text());receipts=[]
    for task,volume in enumerate(m['volumes'],1):
        receipt=json.loads((run/('shard_%03d.complete.json'%task)).read_text())
        if receipt['status']!='complete' or receipt['volume']!=volume['prefix'] or receipt['manifest_sha256']!=sha(run/'manifest.json'):
            raise ValueError('Incomplete or mismatched shard')
        for info in receipt['outputs'].values():
            if sha(run/info['path'])!=info['sha256']:raise ValueError('Shard checksum mismatch')
        receipts.append(receipt)
    expansion=None
    if 'cluster_plan.json' in m.get('frozen_files',{}):
        plan=json.loads((run/'cluster_plan.json').read_text());counts={}
        for receipt in receipts:
            extracted=receipt['extraction']
            if set(extracted['cluster_sizes'])!=set(plan['tasks'][receipt['task']-1]):raise ValueError('Task cluster membership mismatch')
            for key,count in extracted['cluster_sizes'].items():
                if key in counts:raise ValueError('Cluster retrieved by multiple tasks')
                counts[key]=count
        if set(counts)!=set(plan['targets']):raise ValueError('Incomplete cluster expansion')
        if any(counts[k]!=v for k,v in plan['expected'].items()):raise ValueError('Cluster member counts disagree with index')
        expansion=dict(clusters=len(counts),cluster_member_records=sum(counts.values()),indexed_clusters=len(plan['expected']),
            unindexed_clusters=len(counts)-len(plan['expected']),verified_singletons=sum(v==1 for v in counts.values()))
    headers={
        'hits':'target target_accession model model_accession sequence_evalue sequence_score sequence_bias best_domain_independent_evalue best_domain_score best_domain_bias expected_domains regions clusters overlaps envelopes domains reported_domains included_domains description'.split(),
        'domains':'target target_accession target_length model model_accession model_length sequence_evalue sequence_score sequence_bias domain_index domain_count shard_conditional_evalue independent_evalue domain_score domain_bias model_start model_end target_start target_end envelope_start envelope_end accuracy description'.split()}
    outputs={}
    for name,nfields in [('hits',18),('domains',22)]:
        partial=run/(name+'.partial.tsv');count=0
        with partial.open('w') as handle:
            extra=['model_coverage_percent','target_alignment_coverage_percent'] if name=='domains' else []
            handle.write('\t'.join(['shard']+headers[name]+extra)+'\n')
            for receipt in receipts:
                local_count=0
                for values in rows(run/receipt['outputs'][name]['path'],nfields):
                    coverage=[]
                    if name=='domains':
                        coverage=['%.6f'%(100*(int(values[16])-int(values[15])+1)/int(values[5])),
                                  '%.6f'%(100*(int(values[18])-int(values[17])+1)/int(values[2]))]
                    handle.write('\t'.join([str(receipt['task'])]+values+coverage)+'\n');count+=1;local_count+=1
                if local_count!=receipt['outputs'][name]['rows']:raise ValueError('Shard row count mismatch')
        final=run/(name+'.tsv');partial.replace(final)
        outputs[name]=dict(path=final.name,rows=count,sha256=sha(final))
    if all('qc' in r for r in receipts):
        qc={key:sum(r['qc'][key] for r in receipts) for key in ['input_records','retained_records','excluded_records']}
        partial=run/'excluded.partial.tsv.gz';count=0
        with gzip.open(partial,'wt',compresslevel=1) as out:
            out.write('shard\toid\taccession\toriginal_length\treason\n')
            for receipt in receipts:
                local_count=0
                with gzip.open(run/receipt['outputs']['excluded']['path'],'rt') as source:
                    next(source)
                    for line in source:out.write(str(receipt['task'])+'\t'+line);count+=1;local_count+=1
                if local_count!=receipt['qc']['excluded_records']:raise ValueError('Exclusion row count mismatch')
        if count!=qc['excluded_records']:raise ValueError('Exclusion counts differ')
        final=run/'excluded.tsv.gz';partial.replace(final)
        outputs['excluded']=dict(path=final.name,rows=count,sha256=sha(final))
    else:qc=None
    save(run/'summary.json',dict(status='complete',finished=now(),model=m['model'],shards=len(receipts),qc=qc,cluster_expansion=expansion,
        searched_sequences=sum(r['target_sequences'] for r in receipts),outputs=outputs,
        threshold='Pfam model GA sequence and domain bit-score cutoffs',
        evalue_policy=m.get('evalue_policy','Sequence and independent-domain E-values use the original unfiltered global sequence count, a conservative search space. Conditional domain E-values remain explicitly shard-local.'),
        wall_seconds=(datetime.datetime.now(datetime.timezone.utc)-datetime.datetime.fromisoformat(m['created'])).total_seconds(),
        summed_worker_seconds=sum(r['elapsed_seconds'] for r in receipts)))


def validate_config(cfg):
    model=Path(cfg['model']).read_text()
    if len(re.findall(r'^HMMER3',model,re.M))!=1 or not re.search(r'^GA\s',model,re.M):
        raise ValueError('Require one HMMER3 model with curated GA cutoffs')
    if cfg['hmm_threads']<1 or cfg['scheduler']['slots']<cfg['hmm_threads']+3:
        raise ValueError('Allocate HMM workers plus master, length filter and sequence producer slots')
    if cfg['sequence_filter']!='exclude_length_gt':raise ValueError('Only explicit length filtering is supported')
    if not isinstance(cfg['length_limit'],int) or cfg['length_limit']<1:raise ValueError('Invalid length_limit')
    return model


def prepare(config):
    cfg=json.loads(config.read_text());model=validate_config(cfg);run=Path(cfg['output']);run.mkdir()
    volumes=leaf_volumes(cfg['database'])
    if len(volumes)*12+25>=1000:raise ValueError('This file count requires explicit user approval and a different layout')
    def describe(prefix):
        info=subprocess.check_output([cfg['blastdbcmd'],'-db',prefix,'-info'],text=True)
        match=re.search(r'([\d,]+) sequences; ([\d,]+) total residues',info)
        if not match:raise ValueError('Cannot read BLAST volume metadata')
        fingerprints=[]
        for ext in ('.pin','.phr','.psq'):
            p=Path(prefix+ext);s=p.stat();item=dict(path=str(p),bytes=s.st_size,mtime_ns=s.st_mtime_ns)
            if ext=='.pin':item['sha256']=sha(p)
            fingerprints.append(item)
        return dict(prefix=prefix,sequences=int(match[1].replace(',','')),letters=int(match[2].replace(',','')),fingerprints=fingerprints)
    with ThreadPoolExecutor(max_workers=cfg['metadata_workers']) as pool:volumes=list(pool.map(describe,volumes))
    master=subprocess.check_output([cfg['blastdbcmd'],'-db',cfg['database'],'-info'],text=True)
    total=int(re.search(r'([\d,]+) sequences;',master)[1].replace(',',''))
    if total!=sum(v['sequences'] for v in volumes):raise ValueError('Master and shard sequence counts differ')
    (run/'database_info.txt').write_text(master)
    freeze_run(config,cfg,run,model,volumes,total,['hmmsearch','blastdbcmd'],[],
        'BLAST index SHA256 and all core volume sizes/mtimes; no full .psq/.phr content hashing',
        'Sequence and independent-domain E-values use the original unfiltered global sequence count, a conservative search space. Conditional domain E-values remain explicitly shard-local.')


def prepare_parquet(config):
    cfg=json.loads(config.read_text());model=validate_config(cfg)
    source=Path(cfg['sequences']);index=Path(cfg['cluster_index']);hits=Path(cfg['representative_hits'])
    search_receipt=Path(cfg['representative_search_receipt']);receipt=json.loads(search_receipt.read_text())
    if receipt['status']!='complete' or sha(hits)!=receipt['outputs']['hits']['sha256']:
        raise ValueError('Representative hits do not match completed search')
    total=cfg['search_space_sequences']
    if not isinstance(total,int) or total<1:raise ValueError('Explicit positive statistical search-space size required')
    run=Path(cfg['output']);run.mkdir()
    scripts=Path(__file__).parent/'scripts/deepclust'
    extra=[(scripts/name,name) for name in ['LOGAN.expand_diamond_hit_clusters.py','script_config.py','runtime_defaults.json','source_releases.json']]
    plan_path=Path(cfg['cluster_plan']);plan=json.loads(plan_path.read_text())
    if plan['status']!='planned' or plan['hits_sha256']!=sha(hits):raise ValueError('Cluster plan/hit mismatch')
    if len(plan['tasks'])*13+35>=1000:raise ValueError('This file count requires explicit user approval')
    if sorted(k for task in plan['tasks'] for k in task)!=sorted(plan['targets']):raise ValueError('Plan tasks do not partition targets')
    extra.extend([(hits,'representative_hits.tsv'),(search_receipt,'representative_search_receipt.json'),(plan_path,'cluster_plan.json')])
    fingerprints=[]
    for path in [source,index]:
        stat=path.stat();fingerprints.append(dict(path=str(path),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns))
    volumes=[]
    for i,targets in enumerate(plan['tasks'],1):
        prefix=run/('shard_%03d.extraction'%i)
        extract=[cfg['python'],'-u',str(run/'LOGAN.expand_diamond_hit_clusters.py'),
            '--hits',str(run/'representative_hits.tsv'),'--hits-format','hmmer',
            '--sequences',str(source),'--index',str(index),'--output',str(prefix),
            '--threads',str(cfg['parquet_threads']),'--memory-limit',cfg['parquet_memory_limit'],'--stream-fasta',
            '--plan-file',str(run/'cluster_plan.json'),'--plan-task',str(i)]
        volumes.append(dict(prefix=str(source),sequences=None,extract_command=extract,
            extraction_receipt=prefix.name+'.json',fingerprints=fingerprints,clusters=len(targets)))
    freeze_run(config,cfg,run,model,volumes,total,['hmmsearch','python'],extra,
        'Sequence/index Parquet sizes and mtimes; frozen hit SHA256 and representative completion receipt',
        'Sequence and independent-domain E-values use explicit -Z '+str(total)+'. Conditional domain E-values remain explicitly shard-local.')


def freeze_run(config,cfg,run,model,volumes,total,executable_keys,extra_files,fingerprint_policy,evalue_policy):
    sources=[(Path(__file__),'runner.py'),(Path(__file__).with_name('search_diamond_shards.py'),'search_diamond_shards.py'),(Path(cfg['model']),'model.hmm'),(config,'config.json'),(Path(cfg['filter_executable']),'filter_fasta_length')]+extra_files
    for source,name in sources:shutil.copy2(source,run/name)
    manifest=dict(created=now(),config=cfg,total_sequences=total,volumes=volumes,
        model={key:re.search(r'^'+key+r'\s+(.+)$',model,re.M)[1] for key in ['NAME','ACC','DESC','LENG','GA','DATE']},
        executables={key:dict(path=cfg[key],sha256=sha(cfg[key])) for key in executable_keys},
        frozen_files={name:sha(run/name) for _,name in sources},
        input_fingerprint_policy=fingerprint_policy,evalue_policy=evalue_policy)
    save(run/'manifest.json',manifest)
    for mode in ['worker','merge']:
        (run/(mode+'.sh')).write_text('#!/bin/bash\nset -eu\nexec '+shlex.join([cfg['python'],str(run/'runner.py'),mode,'--run',str(run)])+'\n')
    print(json.dumps(dict(prepared=str(run),shards=len(volumes),sequences=total,estimated_files=len(volumes)*13+35)))


def submit(run):
    if (run/'submission.json').exists():raise ValueError('Submission already recorded')
    m=json.loads((run/'manifest.json').read_text());cfg=m['config'];s=cfg['scheduler'];(run/'logs').mkdir(exist_ok=True)
    base=[s['qsub'],'-clear','-terse','-P',s['project'],'-q',s['queue'],'-S',s['shell'],'-wd',str(run),'-o',str(run/'logs'),'-e',str(run/'logs')]
    cmd=base+['-N','terminase_hmm','-t','1-'+str(len(m['volumes'])),'-tc',str(min(s['max_parallel_jobs'],len(m['volumes']))),'-pe',s['parallel_environment'],str(s['slots']),'-l',s['worker_resources'],str(run/'worker.sh')]
    array=subprocess.check_output(cmd,text=True).strip().split('.')[0]
    receipt=dict(array_job_id=array,array_command=cmd,submitted=now());save(run/'submission.json',receipt)
    cmd=base+['-N','terminase_merge','-hold_jid',array,'-l',s['merge_resources'],str(run/'merge.sh')]
    merge_id=subprocess.check_output(cmd,text=True).strip();receipt.update(merge_job_id=merge_id,merge_command=cmd);save(run/'submission.json',receipt)
    print(json.dumps(receipt,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['prepare','prepare-parquet','submit','worker','merge']);parser.add_argument('--config',type=Path);parser.add_argument('--run',type=Path);parser.add_argument('--task',type=int)
    args=parser.parse_args()
    if args.mode=='prepare':prepare(args.config)
    elif args.mode=='prepare-parquet':prepare_parquet(args.config)
    elif args.mode=='submit':submit(args.run)
    elif args.mode=='worker':worker(args.run,args.task or int(os.environ['SGE_TASK_ID']))
    else:
        try:merge(args.run)
        except Exception as error:
            save(args.run/'summary.json',dict(status='failed',finished=now(),error=str(error)));raise
