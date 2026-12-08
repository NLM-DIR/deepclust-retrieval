#!/usr/bin/env python3
"""Search HMM profiles against streamed BLAST or Parquet proteins on SGE."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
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
import tempfile
import threading
import time

try:
    from .search_diamond_shards import leaf_volumes
except ImportError:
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


def normalize_scan(source,destination,nfields):
    """Keep proteins as target and HMMs as model in the shared output schema."""
    width=2 if nfields==18 else 3
    with destination.open('w') as handle:
        handle.write('# hmmscan normalized to protein target / HMM model; trailing description belongs to model\n')
        for fields in rows(source,nfields):
            fields[:2*width]=fields[width:2*width]+fields[:width]
            handle.write(' '.join(fields)+'\n')


@contextmanager
def model_location(run, manifest):
    """Stage only the small verified model library; never copy protein inputs."""
    cfg=manifest['config'];setting=cfg.get('model_storage', {'mode':'shared'})
    if setting['mode']=='shared':
        yield run/'model.hmm', dict(mode='shared')
        return
    if setting['mode']!='node_local':raise ValueError('Unsupported model storage mode')
    root=Path(os.environ[setting['scratch_env']])
    if not root.is_dir():raise ValueError('Configured node scratch is not a directory')
    names=['model.hmm']
    if cfg.get('engine')=='hmmscan':names += ['model.hmm'+s for s in ['.h3m','.h3i','.h3f','.h3p']]
    with tempfile.TemporaryDirectory(prefix='deepclust-hmm-',dir=root) as scratch:
        local=Path(scratch);checksums={}
        for name in names:
            expected=manifest['frozen_files'][name]
            if sha(run/name)!=expected:raise ValueError('Frozen model changed: '+name)
            shutil.copyfile(run/name,local/name)
            if sha(local/name)!=expected:raise ValueError('Staged model checksum mismatch: '+name)
            checksums[name]=expected
        yield local/'model.hmm',dict(mode='node_local',scratch_env=setting['scratch_env'],
                                    directory=str(local),verified_sha256=checksums,cleanup='on worker exit')


def worker(run,task):
    manifest=json.loads((run/'manifest.json').read_text())
    with model_location(run,manifest) as (model,placement):
        return run_worker(run,task,model,placement)


def run_hmmsearch_multimodel(run,task,placement):
    """Search each model against the same freshly streamed Parquet partition."""
    m=json.loads((run/'manifest.json').read_text());cfg=m['config'];volume=m['volumes'][task-1]
    prefix=run/('shard_%03d'%task);started=time.monotonic()
    state=dict(status='running',task=task,started=now(),volume=volume['prefix'],
               hostname=socket.getfqdn(),manifest_sha256=sha(run/'manifest.json'),
               job_id=os.environ.get('JOB_ID'),model_storage=placement,completed_models=[])
    save(prefix.with_suffix('.status.json'),state)
    try:
        previous_qc=None;previous_clusters=None;last_extraction=None
        with prefix.with_suffix('.hits.partial').open('xb') as hits, prefix.with_suffix('.domains.partial').open('xb') as domains, prefix.with_suffix('.extract.log').open('wb') as elog, prefix.with_suffix('.hmm.log').open('w+') as hlog:
            for i,record in enumerate(m['models'],1):
                extract=volume['extract_command']+['--reuse-stream-receipt']
                exclusion=str(prefix.with_suffix('.excluded.tsv.gz')) if i==1 else '-'
                filtering=[str(run/'filter_fasta_length'),str(cfg['length_limit']),str(prefix.with_suffix('.qc.json')),exclusion]
                settings=cfg['hmmsearch_settings']
                read_hits,write_hits=os.pipe();read_domains,write_domains=os.pipe();errors=[]
                def copy_pipe(fd,out):
                    try:
                        with os.fdopen(fd,'rb') as stream:shutil.copyfileobj(stream,out)
                    except BaseException as error:errors.append(error)
                threads=[threading.Thread(target=copy_pipe,args=(read_hits,hits)),threading.Thread(target=copy_pipe,args=(read_domains,domains))]
                for thread in threads:thread.start()
                command=[cfg['hmmsearch'],'--tformat','fasta','--cpu',str(cfg['hmm_threads']),'--noali',
                         '-E',str(settings['E']),'--domE',str(settings['domE']),'-Z',str(settings['Z']),'--domZ',str(settings['domZ']),
                         '--tblout',f'/dev/fd/{write_hits}','--domtblout',f'/dev/fd/{write_domains}',
                         str(run/'models'/f'{i:03d}.hmm'),'-']
                hlog.flush();offset=hlog.tell();processes=[]
                try:
                    producer=subprocess.Popen(extract,stdout=subprocess.PIPE,stderr=elog);processes.append(producer)
                    filtered=subprocess.Popen(filtering,stdin=producer.stdout,stdout=subprocess.PIPE,stderr=elog);processes.append(filtered);producer.stdout.close()
                    consumer=subprocess.Popen(command,stdin=filtered.stdout,stdout=hlog,stderr=elog,pass_fds=(write_hits,write_domains));processes.append(consumer);filtered.stdout.close()
                    os.close(write_hits);os.close(write_domains);write_hits=write_domains=None
                    search_rc=consumer.wait();filter_rc=filtered.wait();extract_rc=producer.wait()
                except BaseException:
                    for process in reversed(processes):
                        if process.poll() is None:process.terminate()
                    for process in processes:process.wait()
                    raise
                finally:
                    for fd in (write_hits,write_domains):
                        if fd is not None:os.close(fd)
                    for thread in threads:thread.join()
                if errors or search_rc or filter_rc or extract_rc:raise RuntimeError(f'Model {record["NAME"]} pipeline failed: {search_rc}, {filter_rc}, {extract_rc}, {errors}')
                qc=json.loads(prefix.with_suffix('.qc.json').read_text())
                extracted=json.loads((run/volume['extraction_receipt']).read_text())
                if not extracted.get('streamed_fasta') or extracted.get('status')!='complete' or extracted['streamed_records']!=extracted['cluster_members'] or qc['input_records']!=extracted['cluster_members'] or qc['input_records']!=qc['retained_records']+qc['excluded_records'] or qc['length_limit']!=cfg['length_limit']:raise RuntimeError('Extraction/filter counts disagree')
                if previous_qc is not None and (qc!=previous_qc or extracted['cluster_sizes']!=previous_clusters):raise RuntimeError('Repeated model streams differ')
                hlog.flush();hlog.seek(offset);output=hlog.read();hlog.seek(0,os.SEEK_END)
                count=re.search(r'Target sequences:\s+(\d+)',output)
                if not count or int(count[1])!=qc['retained_records'] or '[ok]' not in output:raise RuntimeError('HMMER target count/completion mismatch')
                hits.flush();domains.flush();previous_qc=qc;previous_clusters=extracted['cluster_sizes'];last_extraction=extracted
                state['completed_models'].append(record['NAME']);save(prefix.with_suffix('.status.json'),state)
        outputs={}
        for name,nfields in [('hits',18),('domains',22)]:
            partial=prefix.with_suffix('.'+name+'.partial');count=sum(1 for _ in rows(partial,nfields));final=prefix.with_suffix('.'+name+'.tbl');partial.replace(final)
            outputs[name]=dict(path=final.name,sha256=sha(final),rows=count)
        for name,suffix in [('qc','.qc.json'),('excluded','.excluded.tsv.gz')]:
            path=prefix.with_suffix(suffix);outputs[name]=dict(path=path.name,sha256=sha(path))
        state.update(status='complete',outputs=outputs,qc=previous_qc,extraction=last_extraction,target_sequences=previous_qc['retained_records'],finished=now(),elapsed_seconds=time.monotonic()-started)
        save(prefix.with_suffix('.complete.json'),state)
    except BaseException as error:
        state.update(status='failed',error=str(error),finished=now(),elapsed_seconds=time.monotonic()-started);raise
    finally:save(prefix.with_suffix('.status.json'),state)


def run_worker(run,task,model,placement):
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
    if cfg.get('hmmsearch_multimodel'):
        return run_hmmsearch_multimodel(run,task,placement)
    extract=volume['extract_command'] if 'extract_command' in volume else [cfg['blastdbcmd'],'-db',volume['prefix'],'-entry','all','-outfmt','%f']
    filter_command=[str(run/'filter_fasta_length'),str(cfg['length_limit']),str(prefix.with_suffix('.qc.json')),
                    str(prefix.with_suffix('.excluded.tsv.gz'))]
    engine=cfg.get('engine','hmmsearch')
    search=[cfg[engine],'--tformat' if engine=='hmmsearch' else '--qformat','fasta','--cpu',str(cfg['hmm_threads']),
            '-Z',str(m['total_sequences'] if engine=='hmmsearch' else len(m['models'])),'--cut_ga','--noali',
            '--tblout',str(prefix.with_suffix('.hits.partial')),
            '--domtblout',str(prefix.with_suffix('.domains.partial'))]
    if engine=='hmmscan':search+=['-o','/dev/null']
    search+=[str(model),'-']
    state=dict(status='running',task=task,started=now(),hostname=socket.getfqdn(),
               volume=volume['prefix'],extract_command=extract,filter_command=filter_command,search_command=search,
               manifest_sha256=sha(run/'manifest.json'),job_id=os.environ.get('JOB_ID'),model_storage=placement)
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
        if engine=='hmmsearch':
            log=prefix.with_suffix('.hmm.log').read_text();count=re.search(r'Target sequences:\s+(\d+)',log)
            if not count or int(count[1])!=qc['retained_records'] or '[ok]' not in log:
                raise RuntimeError('HMMER target count/completion does not match retained input records')
        else:
            for name in ['hits','domains']:
                table=prefix.with_suffix('.'+name+'.partial')
                with table.open('rb') as handle:
                    handle.seek(max(0,table.stat().st_size-4096));tail=handle.read()
                if b'# [ok]' not in tail:raise RuntimeError('hmmscan completion marker missing')
        outputs={}
        for name,nfields in [('hits',18),('domains',22)]:
            partial=prefix.with_suffix('.'+name+'.partial')
            if engine=='hmmscan':
                raw=prefix.with_suffix('.'+name+'.hmmscan.tbl');partial.replace(raw)
                normalize_scan(raw,partial,nfields)
                outputs[name+'_hmmscan']=dict(path=raw.name,sha256=sha(raw))
            count=sum(1 for _ in rows(partial,nfields))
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
    if m.get('config',{}).get('engine')=='hmmscan':
        headers['hits'][-1]='model_description';headers['domains'][-1]='model_description'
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
        threshold=(m.get('config',{}).get('hmmsearch_settings') if m.get('config',{}).get('hmmsearch_multimodel') else 'Model-specific GA sequence and domain bit-score cutoffs'),
        evalue_policy=m.get('evalue_policy','Sequence and independent-domain E-values use the original unfiltered global sequence count, a conservative search space. Conditional domain E-values remain explicitly shard-local.'),
        wall_seconds=(datetime.datetime.now(datetime.timezone.utc)-datetime.datetime.fromisoformat(m['created'])).total_seconds(),
        summed_worker_seconds=sum(r['elapsed_seconds'] for r in receipts)))


def model_records(text):
    result=[]
    for block in text.split('//'):
        if not block.strip():continue
        if not block.strip().startswith('HMMER3'):raise ValueError('Expected HMMER3 model')
        values={}
        for key in ['NAME','ACC','DESC','LENG','GA','DATE']:
            match=re.search(r'^'+key+r'\s+(.+)$',block,re.M);values[key]=match[1] if match else ''
        if not values['NAME'] or not values['LENG']:raise ValueError('Missing model name or length')
        result.append(values)
    if len({m['NAME'] for m in result})!=len(result):raise ValueError('Duplicate model names')
    return result


def validate_config(cfg):
    model=Path(cfg['model']).read_text()
    engine=cfg.get('engine','hmmsearch');models=model_records(model)
    if engine not in ('hmmsearch','hmmscan'):raise ValueError('Unsupported HMMER engine')
    multi=cfg.get('hmmsearch_multimodel',False)
    if multi:
        if engine!='hmmsearch' or cfg.get('model_storage',{'mode':'shared'})['mode']!='shared':raise ValueError('Multi-model hmmsearch requires shared model storage')
        settings=cfg.get('hmmsearch_settings',{})
        if set(settings)!={'E','domE','Z','domZ'} or any(not isinstance(x,(int,float)) or x<=0 for x in settings.values()):raise ValueError('Explicit positive E, domE, Z and domZ required')
    elif engine=='hmmsearch' and len(models)!=1:raise ValueError('hmmsearch stdin requires one model; use a pressed library with hmmscan for multiple models')
    if not models or (not multi and any(not m.get('GA') for m in models)):raise ValueError('All models require GA cutoffs unless explicit multi-model E-value settings are configured')
    if cfg['hmm_threads']<0 or cfg['scheduler']['slots']<cfg['hmm_threads']+3:
        raise ValueError('Allocate HMM workers plus master, length filter and sequence producer slots')
    storage=cfg.get('model_storage',{'mode':'shared'})
    if storage['mode'] not in ('shared','node_local'):raise ValueError('Unsupported model storage mode')
    if storage['mode']=='node_local' and not storage.get('scratch_env'):raise ValueError('Explicit scratch environment variable required')
    if cfg['sequence_filter']!='exclude_length_gt':raise ValueError('Only explicit length filtering is supported')
    if not isinstance(cfg['length_limit'],int) or cfg['length_limit']<1:raise ValueError('Invalid length_limit')
    return model


def estimated_file_count(cfg, tasks):
    per_task=16 if cfg.get('engine')=='hmmscan' else 13
    if cfg.get('model_storage',{}).get('mode')=='node_local':
        per_task += 5 if cfg.get('engine')=='hmmscan' else 1
    models=len(model_records(Path(cfg['model']).read_text())) if cfg.get('hmmsearch_multimodel') else 0
    return tasks*per_task+35+(4 if 'representative_hits' in cfg else 0)+models


def require_file_count_approval(cfg,tasks):
    count=estimated_file_count(cfg,tasks)
    if count>=1000 and not cfg.get('file_count_explicitly_approved',False):
        raise ValueError(f'Estimated {count} files including node-local temporary models; explicit user permission required')


def prepare(config):
    cfg=json.loads(config.read_text());model=validate_config(cfg);run=Path(cfg['output']);run.mkdir()
    volumes=leaf_volumes(cfg['database'])
    require_file_count_approval(cfg,len(volumes))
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
    freeze_run(config,cfg,run,model,volumes,total,[cfg.get('engine','hmmsearch'),'blastdbcmd'],[],
        'BLAST index SHA256 and all core volume sizes/mtimes; no full .psq/.phr content hashing',
        'Sequence and independent-domain E-values use the original unfiltered global sequence count, a conservative search space. Conditional domain E-values remain explicitly shard-local.')


def parquet_dependency_files():
    """Freeze a closed package, not a namespace that could import another checkout."""
    scripts=Path(__file__).resolve().parents[1]
    names=['search/LOGAN.expand_diamond_hit_clusters.py','common/script_config.py',
           'runtime_defaults.json','source_releases.json','__init__.py',
           'common/__init__.py','search/__init__.py']
    return [(scripts/name,'scripts/deepclust/'+name) for name in names]+[
        (scripts.parent/'__init__.py','scripts/__init__.py')]


def prepare_parquet(config):
    cfg=json.loads(config.read_text());model=validate_config(cfg)
    source=Path(cfg['sequences']);index=Path(cfg['cluster_index']);hits=Path(cfg['representative_hits'])
    search_receipt=Path(cfg['representative_search_receipt']);receipt=json.loads(search_receipt.read_text())
    if receipt['status'] not in ('complete','verified') or sha(hits)!=receipt['outputs']['hits']['sha256']:
        raise ValueError('Representative hits do not match completed search')
    total=cfg['search_space_sequences']
    if not isinstance(total,int) or total<1:raise ValueError('Explicit positive statistical search-space size required')
    run=Path(cfg['output']);run.mkdir()
    extra=parquet_dependency_files()
    plan_path=Path(cfg['cluster_plan']);plan=json.loads(plan_path.read_text())
    if plan['status']!='planned' or plan['hits_sha256']!=sha(hits):raise ValueError('Cluster plan/hit mismatch')
    require_file_count_approval(cfg,len(plan['tasks']))
    if sorted(k for task in plan['tasks'] for k in task)!=sorted(plan['targets']):raise ValueError('Plan tasks do not partition targets')
    extra.extend([(hits,'representative_hits.tsv'),(search_receipt,'representative_search_receipt.json'),(plan_path,'cluster_plan.json')])
    fingerprints=[]
    for path in [source,index]:
        stat=path.stat();fingerprints.append(dict(path=str(path),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns))
    volumes=[]
    for i,targets in enumerate(plan['tasks'],1):
        prefix=run/('shard_%03d.extraction'%i)
        extract=[cfg['python'],'-u',str(run/'scripts/deepclust/search/LOGAN.expand_diamond_hit_clusters.py'),
            '--hits',str(run/'representative_hits.tsv'),'--hits-format',cfg.get('representative_hits_format','hmmer'),
            '--sequences',str(source),'--index',str(index),'--output',str(prefix),
            '--threads',str(cfg['parquet_threads']),'--memory-limit',cfg['parquet_memory_limit'],'--stream-fasta',
            '--plan-file',str(run/'cluster_plan.json'),'--plan-task',str(i)]
        volumes.append(dict(prefix=str(source),sequences=None,extract_command=extract,
            extraction_receipt=prefix.name+'.json',fingerprints=fingerprints,clusters=len(targets)))
    freeze_run(config,cfg,run,model,volumes,total,[cfg.get('engine','hmmsearch'),'python'],extra,
        'Sequence/index Parquet sizes and mtimes; frozen hit SHA256 and representative completion receipt',
        ('Sequence E-values use -Z '+str(cfg['hmmsearch_settings']['Z'])+' and conditional domain E-values use --domZ '+str(cfg['hmmsearch_settings']['domZ']) if cfg.get('hmmsearch_multimodel') else 'Sequence and independent-domain E-values use explicit -Z '+str(total)+'. Conditional domain E-values remain explicitly shard-local.'))


def freeze_run(config,cfg,run,model,volumes,total,executable_keys,extra_files,fingerprint_policy,evalue_policy):
    sources=[(Path(__file__),'runner.py'),(Path(__file__).with_name('search_diamond_shards.py'),'search_diamond_shards.py'),(Path(cfg['model']),'model.hmm'),(config,'config.json'),(Path(cfg['filter_executable']),'filter_fasta_length')]+extra_files
    if cfg.get('engine')=='hmmscan':
        sources.extend((Path(cfg['model']+suffix),'model.hmm'+suffix) for suffix in ['.h3m','.h3i','.h3f','.h3p'])
        evalue_policy='hmmscan compares each protein against the full '+str(len(model_records(model)))+'-model library. Sequence/independent-domain E-values use that model count; conditional domain E-values are per protein. These are not hmmsearch E-values scaled to all representative proteins.'
    for source,name in sources:
        (run/name).parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(source,run/name)
    split_files=[]
    if cfg.get('hmmsearch_multimodel'):
        for i,block in enumerate((x for x in model.split('//') if x.strip()),1):
            name='models/%03d.hmm'%i;path=run/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_text(block.lstrip()+'//\n');split_files.append(name)
    manifest=dict(created=now(),config=cfg,total_sequences=total,volumes=volumes,
        model=model_records(model)[0] if len(model_records(model))==1 else dict(library=Path(cfg['model']).name,count=len(model_records(model))),
        models=model_records(model),
        executables={key:dict(path=cfg[key],sha256=sha(cfg[key])) for key in executable_keys},
        frozen_files={name:sha(run/name) for name in [*(name for _,name in sources),*split_files]},
        input_fingerprint_policy=fingerprint_policy,evalue_policy=evalue_policy)
    save(run/'manifest.json',manifest)
    for mode in ['worker','merge']:
        (run/(mode+'.sh')).write_text('#!/bin/bash\nset -eu\nexec '+shlex.join([cfg['python'],str(run/'runner.py'),mode,'--run',str(run)])+'\n')
    print(json.dumps(dict(prepared=str(run),shards=len(volumes),sequences=total,estimated_files=estimated_file_count(cfg,len(volumes)))))


def submit(run):
    if (run/'submission.json').exists():raise ValueError('Submission already recorded')
    m=json.loads((run/'manifest.json').read_text());cfg=m['config'];s=cfg['scheduler'];(run/'logs').mkdir(exist_ok=True)
    base=[s['qsub'],'-clear','-terse','-P',s['project'],'-q',s['queue'],'-S',s['shell'],'-wd',str(run),'-o',str(run/'logs'),'-e',str(run/'logs')]
    cmd=base+['-N',s['job_name'],'-t','1-'+str(len(m['volumes'])),'-tc',str(min(s['max_parallel_jobs'],len(m['volumes']))),'-pe',s['parallel_environment'],str(s['slots']),'-l',s['worker_resources'],str(run/'worker.sh')]
    array=subprocess.check_output(cmd,text=True).strip().split('.')[0]
    receipt=dict(array_job_id=array,array_command=cmd,submitted=now());save(run/'submission.json',receipt)
    cmd=base+['-N',s['merge_job_name'],'-hold_jid',array,'-l',s['merge_resources'],str(run/'merge.sh')]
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
