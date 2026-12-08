#!/usr/bin/env python3
"""Count member records behind representative HMM hits and select a bounded real-cluster pilot."""
if __package__ in (None,''):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import argparse
import bisect
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import fcntl
import json
from pathlib import Path
import subprocess
import threading
import time
import duckdb
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scripts.deepclust.hmm.report_hmm_progress import choose_tables
from scripts.deepclust.search.search_hmm_shards import normalize_scan, now, save, sha

HEADER='target target_accession model model_accession sequence_evalue sequence_score sequence_bias best_domain_independent_evalue best_domain_score best_domain_bias expected_domains regions clusters overlaps envelopes domains reported_domains included_domains description'.split()

def identity(path):
    p=Path(path);s=p.stat();return dict(path=str(p.resolve()),bytes=s.st_size,mtime_ns=s.st_mtime_ns)

def selected_cluster_counts(column,chosen):
    """Count dictionary codes without expanding repeated cluster-name strings."""
    found=Counter();wanted=pa.array(chosen,type=pa.string())
    for chunk in column.chunks:
        if pa.types.is_dictionary(chunk.type):
            codes=pc.cast(pc.indices_nonzero(pc.is_in(chunk.dictionary,value_set=wanted)),chunk.indices.type)
            selected=pc.filter(chunk.indices,pc.is_in(chunk.indices,value_set=codes))
            for row in pc.value_counts(selected).to_pylist():
                if row['values'] is not None:found[chunk.dictionary[row['values']].as_py()]+=row['counts']
        else:
            for row in pc.value_counts(pc.filter(chunk,pc.is_in(chunk,value_set=wanted))).to_pylist():
                found[row['values']]+=row['counts']
    return dict(found)

def audit(cfg):
    """Independently reconcile indexed sizes against every matching sequence-Parquet row."""
    start=time.monotonic();root=Path(cfg['output']);root.mkdir(exist_ok=False)
    inputs={k:identity(cfg[k]) for k in ['sequences','count_table']}
    table=pq.read_table(cfg['count_table'],columns=['cluster_id','members'])
    keys=table['cluster_id'].to_pylist();expected=dict(zip(keys,table['members'].to_pylist()))
    if len(expected)!=len(keys):raise ValueError('Duplicate cluster in count table')
    targets=sorted(expected);pf=pq.ParquetFile(cfg['sequences'],pre_buffer=False);ci=pf.schema_arrow.get_field_index('f2');tasks=[]
    for g in range(pf.num_row_groups):
        stat=pf.metadata.row_group(g).column(ci).statistics
        if not stat or not stat.has_min_max:raise ValueError('Missing cluster bounds')
        lo,hi=stat.min,stat.max
        if isinstance(lo,bytes):lo,hi=lo.decode(),hi.decode()
        chosen=targets[bisect.bisect_left(targets,lo):bisect.bisect_right(targets,hi)]
        if chosen:tasks.append((g,chosen))
    readers=threading.local();observed=Counter()
    def count(item):
        if not hasattr(readers,'parquet'):readers.parquet=pq.ParquetFile(cfg['sequences'],metadata=pf.metadata,pre_buffer=False,read_dictionary=['f2'])
        g,chosen=item
        return selected_cluster_counts(readers.parquet.read_row_group(g,columns=['f2'],use_threads=False)['f2'],chosen)
    save(root/'status.json',dict(stage='counting_actual_parquet_rows',expected_member_rows=sum(expected.values()),clusters=len(expected),row_groups=len(tasks)))
    with ThreadPoolExecutor(max_workers=cfg['threads']) as pool:
        for n,counts in enumerate(pool.map(count,tasks),1):
            observed.update(counts)
            if n%cfg['progress_groups']==0:save(root/'status.json',dict(stage='counting_actual_parquet_rows',groups_done=n,groups_total=len(tasks),actual_member_rows_so_far=sum(observed.values()),seconds=time.monotonic()-start))
    mismatch=[dict(cluster_id=k,expected_rows=v,actual_rows=observed[k]) for k,v in expected.items() if observed[k]!=v]
    schema=pa.schema([('cluster_id',pa.string()),('expected_rows',pa.int64()),('actual_rows',pa.int64())])
    pq.write_table(pa.Table.from_pylist(mismatch,schema=schema),root/'count_discrepancies.parquet',compression='zstd')
    if inputs!={k:identity(cfg[k]) for k in inputs}:raise ValueError('Source changed during audit')
    result=dict(status='complete',verified_exact_match=not mismatch,created=now(),configuration=cfg,inputs=inputs,clusters=len(expected),expected_member_rows=sum(expected.values()),actual_member_rows=sum(observed.values()),mismatched_clusters=len(mismatch),sequence_row_groups_read=len(tasks),sequence_columns_read=['f2'],seconds=time.monotonic()-start)
    save(root/'complete.json',result);save(root/'status.json',result);return result

def hit_ids(run,checkpoint):
    m=json.loads((run/'manifest.json').read_text());ids=set();sources=[];hit_rows=0
    for task in range(1,len(m['volumes'])+1):
        base=f'shard_{task:03d}';paths,kind=choose_tables(run,base,checkpoint)
        for path in paths:
            # A fixed byte prefix avoids a moving incomplete final line.
            with path.open('rb') as f:
                st=__import__('os').fstat(f.fileno());data=f.read(st.st_size)
            sources.append(dict(path=str(path),bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),kind=kind))
            for line in data.split(b'\n')[:-1]:
                if not line.strip() or line.startswith(b'#'):continue
                fields=line.split(maxsplit=18)
                if len(fields)<18:raise ValueError('Malformed complete HMM row')
                ids.add(fields[2].decode());hit_rows+=1
    return sorted(ids),hit_rows,sources,m

def census(cfg):
    started=time.monotonic();out=Path(cfg['output']);out.mkdir(exist_ok=False)
    inputs={k:identity(cfg[k]) for k in ['sequences','cluster_index']}
    run=Path(cfg['representative_run']);checkpoint=Path(cfg['checkpoint_root']) if cfg.get('checkpoint_root') else None
    targets,hit_rows,sources,manifest=hit_ids(run,checkpoint)
    if not targets:raise ValueError('No hit representatives')
    save(out/'status.json',dict(stage='cluster_index_join',representatives=len(targets)))
    con=duckdb.connect();con.execute('SET threads=?',[cfg['threads']]);con.execute('SET memory_limit=?',[cfg['memory_limit']])
    con.register('wanted',pa.table({'cluster_id':targets}))
    table=con.execute('SELECT CLUSTER AS cluster_id,CAST(NMEMBER AS BIGINT) AS members,RowGroup AS row_groups FROM read_parquet(?) JOIN wanted ON CLUSTER=cluster_id',[cfg['cluster_index']]).fetch_arrow_table();con.close()
    keys=table['cluster_id'].to_pylist();counts=dict(zip(keys,table['members'].to_pylist()))
    if len(keys)!=len(counts):raise ValueError('Duplicate cluster index key')
    if any(v<1 for v in counts.values()):raise ValueError('Nonpositive cluster size')
    pq.write_table(table,out/'indexed_clusters.parquet',compression='zstd')
    missing=sorted(set(targets)-counts.keys());fallback=Counter();candidate=[]
    pf=pq.ParquetFile(cfg['sequences'],pre_buffer=False);ci=pf.schema_arrow.get_field_index('f2')
    for g in range(pf.num_row_groups):
        stat=pf.metadata.row_group(g).column(ci).statistics
        if not stat or not stat.has_min_max:raise ValueError('Missing cluster column bounds')
        lo,hi=stat.min,stat.max
        if isinstance(lo,bytes):lo,hi=lo.decode(),hi.decode()
        chosen=missing[bisect.bisect_left(missing,lo):bisect.bisect_right(missing,hi)]
        if chosen:candidate.append((g,chosen))
    save(out/'status.json',dict(stage='checking_unindexed_cluster_ids',indexed_clusters=len(counts),indexed_member_rows=sum(counts.values()),unindexed_representatives=len(missing),candidate_row_groups=len(candidate)))
    readers=threading.local()
    def count_group(item):
        if not hasattr(readers,'parquet'):
            readers.parquet=pq.ParquetFile(cfg['sequences'],metadata=pf.metadata,pre_buffer=False)
        g,chosen=item;column=readers.parquet.read_row_group(g,columns=['f2'],use_threads=False)['f2']
        values=pc.value_counts(pc.filter(column,pc.is_in(column,value_set=pa.array(chosen)))).to_pylist()
        return {v['values']:v['counts'] for v in values}
    with ThreadPoolExecutor(max_workers=cfg['threads']) as pool:
        for n,part in enumerate(pool.map(count_group,candidate),1):
            fallback.update(part)
            if n%cfg['progress_groups']==0:save(out/'status.json',dict(stage='checking_unindexed_cluster_ids',groups_done=n,groups_total=len(candidate),member_rows_found=sum(fallback.values())))
    unresolved=sorted(set(missing)-fallback.keys())
    pq.write_table(pa.table({'cluster_id':pa.array(missing,type=pa.string()),'members':pa.array([fallback[k] for k in missing],type=pa.int64())}),out/'unindexed_clusters.parquet',compression='zstd')
    all_counts=counts|dict(fallback)
    eligible=[(v,k) for k,v in counts.items() if cfg['pilot_minimum_members']<=v<=cfg['pilot_maximum_members']]
    if not eligible:raise ValueError('No cluster in configured pilot-size range')
    size,pilot=max(eligible)
    # Retain original representative hit rows for just the selected cluster.
    with (out/'pilot_hits.tsv').open('w') as dest:
        dest.write('\t'.join(HEADER)+'\n')
        for source in sources:
            with Path(source['path']).open('rb') as f:data=f.read(source['bytes'])
            if hashlib.sha256(data).hexdigest()!=source['sha256']:raise ValueError('Snapshot prefix changed')
            for line in data.split(b'\n')[:-1]:
                if not line.strip() or line.startswith(b'#'):continue
                fields=line.decode().split(maxsplit=18)
                if fields[2]!=pilot:continue
                if len(fields)==18:fields.append('')
                fields[:4]=fields[2:4]+fields[:2];dest.write('\t'.join(fields)+'\n')
    pilot_hits=out/'pilot_hits.tsv'
    result=dict(status='complete',created=now(),scope='live_hit_snapshot',configuration=cfg,sources=sources,representative_manifest_sha256=sha(run/'manifest.json'),sequence_source=identity(cfg['sequences']),cluster_index=identity(cfg['cluster_index']),hit_rows=hit_rows,distinct_representatives=len(targets),indexed_clusters=len(counts),indexed_member_rows=sum(counts.values()),unindexed_clusters_verified=len(fallback),unindexed_member_rows=sum(fallback.values()),unresolved_representatives=unresolved,total_cluster_member_records=sum(all_counts.values()),count_scope='Parquet member rows, not globally deduplicated accessions or distinct sequences; before length exclusion',singleton_clusters=sum(v==1 for v in all_counts.values()),largest_clusters=[dict(cluster_id=k,members=v) for v,k in sorted([(v,k) for k,v in all_counts.items()],reverse=True)[:10]],pilot=dict(cluster_id=pilot,members=size,hits=str(pilot_hits),sha256=sha(pilot_hits)),seconds=time.monotonic()-started)
    if inputs!={k:identity(cfg[k]) for k in inputs}:raise ValueError('Cluster metadata changed during census')
    save(out/'complete.json',result);save(out/'status.json',result);return result

def pilot(cfg):
    """Use the existing frozen Parquet-to-filter-to-hmmscan runner on one cluster."""
    from scripts.deepclust.search.search_hmm_shards import prepare_parquet,worker,merge
    started=time.monotonic();root=Path(cfg['output']);root.mkdir(exist_ok=False)
    if cfg.get('census_receipt'):
        c=json.loads(Path(cfg['census_receipt']).read_text())
        if c['status']!='complete':raise ValueError('Census incomplete')
    else:
        # A selected indexed cluster can be tested while unindexed IDs are counted.
        con=duckdb.connect()
        selected=con.execute('SELECT cluster_id,members FROM read_parquet(?) WHERE cluster_id=?',[cfg['indexed_clusters_file'],cfg['cluster_id']]).fetchall();con.close()
        if len(selected)!=1:raise ValueError('Pilot cluster must have exactly one indexed size')
        cluster,size=selected[0]
        _,_,sources,_=hit_ids(Path(cfg['representative_run']),Path(cfg['checkpoint_root']) if cfg.get('checkpoint_root') else None)
        hits=root/'pilot_hits.tsv';count=0
        with hits.open('w') as dest:
            dest.write('\t'.join(HEADER)+'\n')
            for item in sources:
                with Path(item['path']).open('rb') as f:data=f.read(item['bytes'])
                if hashlib.sha256(data).hexdigest()!=item['sha256']:raise ValueError('Hit snapshot changed')
                for line in data.split(b'\n')[:-1]:
                    if not line.strip() or line.startswith(b'#'):continue
                    fields=line.decode().split(maxsplit=18)
                    if fields[2]!=cluster:continue
                    if len(fields)==18:fields.append('')
                    fields[:4]=fields[2:4]+fields[:2];dest.write('\t'.join(fields)+'\n');count+=1
        if not count:raise ValueError('Pilot representative has no observed hit')
        c=dict(status='complete',scope='single_indexed_cluster_selection',configuration=cfg,pilot=dict(cluster_id=cluster,members=size,hits=str(hits),sha256=sha(hits)))
        save(root/'selection.provenance.json',dict(selection=c,sources=sources))
    source=Path(cfg['representative_run']);m=json.loads((source/'manifest.json').read_text())
    for name,value in m['frozen_files'].items():
        if name.startswith('model.hmm') and sha(source/name)!=value:raise ValueError('Original model changed')
    hits=Path(c['pilot']['hits'])
    if sha(hits)!=c['pilot']['sha256']:raise ValueError('Pilot hit selection changed')
    selected=root/'selection.json'
    save(selected,dict(status='complete',scope='one_cluster_pilot_from_live_hits',source_receipt=cfg.get('census_receipt'),outputs={'hits':{'sha256':sha(hits)}}))
    plan=root/'plan'
    command=[cfg['python'],cfg['extractor'],'--hits',str(hits),'--hits-format','hmmer','--sequences',c['configuration']['sequences'],'--index',c['configuration']['cluster_index'],'--output',str(plan),'--threads',str(cfg['parquet_threads']),'--memory-limit',cfg['parquet_memory_limit'],'--prepare-plan-tasks','1']
    subprocess.run(command,check=True)
    run=root/'run';scan={**m['config'],**cfg['scan_overrides'], 'output':str(run),'model':str(source/'model.hmm'),'filter_executable':str(source/'filter_fasta_length'),'sequences':c['configuration']['sequences'],'cluster_index':c['configuration']['cluster_index'],'representative_hits':str(hits),'representative_search_receipt':str(selected),'search_space_sequences':c['pilot']['members'],'cluster_plan':str(plan)+'.json','parquet_threads':cfg['parquet_threads'],'parquet_memory_limit':cfg['parquet_memory_limit']}
    if scan['engine']!='hmmscan' or scan['length_limit']!=m['config']['length_limit']:raise ValueError('Pilot must preserve engine and length rule')
    config=root/'scan.config.json';save(config,scan);prepare_parquet(config)
    worker(run,1);merge(run)
    done=json.loads((run/'summary.json').read_text());task=json.loads((run/'shard_001.complete.json').read_text())
    if done['qc']['input_records']!=c['pilot']['members']:raise ValueError('Pilot member count differs from index')
    # The chosen representative must reproduce its original model/score rows.
    import csv
    original=list(csv.DictReader(hits.open(),delimiter='\t'))
    with (run/'hits.tsv').open() as f:actual=[r for r in csv.DictReader(f,delimiter='\t') if r['target']==c['pilot']['cluster_id']]
    key=lambda r:(r['model'],r['sequence_score'],r['sequence_evalue'])
    if sorted(map(key,original))!=sorted(map(key,actual)):raise ValueError('Representative scores changed in pilot')
    result=dict(status='complete',scope='one_cluster_local_pilot',cluster=c['pilot'],configuration=cfg,summary=done,worker_seconds=task['elapsed_seconds'],total_seconds=time.monotonic()-started,representative_scores_reproduced=True,intermediate_fasta_written=False,member_records_per_second=done['qc']['retained_records']/task['elapsed_seconds'])
    save(root/'complete.json',result);return result

def followup(cfg):
    """Wait for the complete representative scan, then plan and submit its member scan."""
    from scripts.deepclust.search.search_hmm_shards import prepare_parquet,submit,estimated_file_count
    from scripts.deepclust.hmm.report_hmm_progress import scheduler_rows
    root=Path(cfg['output']);root.mkdir(parents=True,exist_ok=True)
    source=Path(cfg['representative_run']);manifest=json.loads((source/'manifest.json').read_text())
    for name,value in manifest['frozen_files'].items():
        if name.startswith('model.hmm') and sha(source/name)!=value:raise ValueError('Original HMM library changed')
    with (root/'followup.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        started=time.monotonic()
        while not (source/'summary.json').exists():
            complete=sum((source/f'shard_{i:03d}.complete.json').exists() for i in range(1,len(manifest['volumes'])+1))
            save(root/'followup.status.json',dict(stage='waiting_for_representatives',updated=now(),completed_shards=complete,total_shards=len(manifest['volumes'])))
            if complete==len(manifest['volumes']):
                jobs=scheduler_rows(cfg['qstat'],cfg['user'])
                existing=next((j for j in jobs if j['job_id']==cfg['source_merge_job_id']),None)
                if existing is None or existing['state']=='hqw':
                    # A held original merge cannot finalize continued shards itself.
                    subprocess.run(cfg['source_finalize_command'],check=True)
                    break
            if time.monotonic()-started>cfg['wait_timeout_seconds']:raise TimeoutError('Representative scan not complete')
            time.sleep(cfg['poll_seconds'])
        summary=json.loads((source/'summary.json').read_text());hits=source/'hits.tsv'
        if summary['status']!='complete' or sha(hits)!=summary['outputs']['hits']['sha256']:raise ValueError('Final representative result is not validated')
        if summary.get('shards')!=len(manifest['volumes']) or not all((source/f'shard_{i:03d}.complete.json').exists() for i in range(1,len(manifest['volumes'])+1)):
            raise ValueError('Not every representative shard is complete')
        if cfg.get('required_audit_receipt'):
            audit_path=Path(cfg['required_audit_receipt'])
            while not audit_path.exists():
                save(root/'followup.status.json',dict(stage='waiting_for_direct_count_audit',updated=now()))
                if time.monotonic()-started>cfg['wait_timeout_seconds']:raise TimeoutError('Direct count audit incomplete')
                time.sleep(cfg['poll_seconds'])
            verified=json.loads(audit_path.read_text())
            if verified['status']!='complete' or not verified['verified_exact_match']:raise ValueError('Independent cluster-count audit failed')
            if verified['inputs']['sequences']!=identity(cfg['sequences']):raise ValueError('Audit used a different sequence source')
        control=json.loads(Path(cfg['control']).read_text());tasks=control['tasks'];plan=root/'member_plan'
        if not plan.with_suffix('.json').exists():
            subprocess.run([cfg['python'],cfg['extractor'],'--hits',str(hits),'--hits-format','hmmer','--sequences',cfg['sequences'],'--index',cfg['cluster_index'],'--output',str(plan),'--threads',str(cfg['parquet_threads']),'--memory-limit',cfg['parquet_memory_limit'],'--prepare-plan-tasks',str(tasks),'--plan-balance','members'],check=True)
        planned=json.loads(plan.with_suffix('.json').read_text())
        if planned['hits_sha256']!=sha(hits) or len(planned['tasks'])!=tasks:raise ValueError('Existing plan belongs to different input or task count')
        config={**manifest['config'],**cfg['scan_overrides'],'output':str(root/'run'),'model':str(source/'model.hmm'),'filter_executable':str(source/'filter_fasta_length'),'sequences':cfg['sequences'],'cluster_index':cfg['cluster_index'],'representative_hits':str(hits),'representative_search_receipt':str(source/'summary.json'),'search_space_sequences':sum(planned['task_estimated_member_rows']),'cluster_plan':str(plan.with_suffix('.json')),'parquet_threads':cfg['parquet_threads'],'parquet_memory_limit':cfg['parquet_memory_limit']}
        if config['engine']!='hmmscan' or config['length_limit']!=manifest['config']['length_limit']:raise ValueError('Preserve original engine and length filter')
        config['scheduler']['max_parallel_jobs']=tasks
        count=estimated_file_count(config,tasks);config['file_count_explicitly_approved']=control['file_count_explicitly_approved']
        config_path=root/'scan.config.json';save(config_path,config)
        ready=dict(stage='ready_for_submission',updated=now(),clusters=len(planned['targets']),indexed_member_rows=sum(planned['expected'].values()),unindexed_clusters=len(planned['targets'])-len(planned['expected']),estimated_file_count=count,configuration=str(config_path))
        save(root/'followup.status.json',ready)
        if not control['submit'] or count>=1000 and not control['file_count_explicitly_approved']:
            ready['stage']='prepared_not_submitted';save(root/'followup.status.json',ready);return ready
        if not (root/'run/manifest.json').exists():prepare_parquet(config_path)
        if not (root/'run/submission.json').exists():submit(root/'run')
        ready.update(stage='submitted',submission=json.loads((root/'run/submission.json').read_text()));save(root/'followup.status.json',ready);return ready

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--mode',choices=['census','audit','pilot','followup'],default='census');p.add_argument('--config',type=Path,required=True)
    args=p.parse_args();cfg=json.loads(args.config.read_text())
    try:r={'census':census,'audit':audit,'pilot':pilot,'followup':followup}[args.mode](cfg)
    except Exception as error:
        root=Path(cfg['output'])
        if root.exists():save(root/('followup.status.json' if args.mode=='followup' else 'status.json'),dict(stage='failed',updated=now(),error=str(error)))
        raise
    print(json.dumps({k:v for k,v in r.items() if k not in ['sources','configuration']},indent=2))
