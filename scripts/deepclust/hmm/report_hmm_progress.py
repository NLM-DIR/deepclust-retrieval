#!/usr/bin/env python3
"""Snapshot HMM shard progress and compare with the previous requested report."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from collections import Counter, deque
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

from scripts.deepclust.search.compare_hit_sequence_duplicates import Volume


def timestamp():return datetime.now(timezone.utc).isoformat()


def scheduler_rows(command, user):
    root=ET.fromstring(subprocess.check_output([command,'-xml','-u',user],text=True,timeout=30))
    return [dict(job_id=e.findtext('JB_job_number'),state=e.findtext('state'),
                 tasks=e.findtext('tasks'),slots=int(e.findtext('slots') or 0))
            for e in root.findall('.//job_list')]


def task_matches(text, task):
    if not text:return True
    for part in text.split(','):
        span,_,step=part.partition(':');first,sep,last=span.partition('-')
        if sep:
            if int(first)<=task<=int(last) and (task-int(first))%int(step or 1)==0:return True
        elif int(first)==task:return True
    return False


def hit_snapshot(paths):
    count=0;proteins=set();last=deque(maxlen=3);sources=[]
    for path in paths:
        with path.open('rb') as handle:
            st=os.fstat(handle.fileno());data=handle.read(st.st_size)
        sources.append(dict(path=str(path),bytes=st.st_size,mtime_ns=st.st_mtime_ns))
        for line in data.split(b'\n')[:-1]:
            if not line.strip() or line.startswith(b'#'):continue
            fields=line.split()
            if len(fields)<18:raise ValueError('Malformed complete hit row in '+str(path))
            accession=fields[2].decode();count+=1;proteins.add(accession)
            if not last or last[-1]!=accession:last.append(accession)
    return count,proteins,list(reversed(last)),sources


def choose_tables(run, base, checkpoint_root):
    full=run/(base+'.hits.hmmscan.tbl')
    if (run/(base+'.complete.json')).exists():return [full],'complete'
    attempt=checkpoint_root/base if checkpoint_root else None
    if attempt and (attempt/'checkpoint.json').exists():
        prefix=attempt/'prefix.hits.tbl';suffix=attempt/'suffix.hits.partial'
        if prefix.exists():return [prefix]+([suffix] if suffix.exists() else []),'continuation'
    return [run/(base+'.hits.partial')],'original'


def snapshot(cfg):
    run=Path(cfg['run']);manifest_bytes=(run/'manifest.json').read_bytes();manifest=json.loads(manifest_bytes)
    captured=timestamp();jobs=scheduler_rows(cfg['qstat'],cfg['user']);all_ids=set();shards=[];hit_rows=0
    checkpoint_root=Path(cfg['checkpoint_root']) if cfg.get('checkpoint_root') else None
    continuation={}
    if checkpoint_root and (checkpoint_root/'submission.json').exists():
        continuation=json.loads((checkpoint_root/'submission.json').read_text())
    retry_ids={j['task']:j['job_id'] for j in continuation.get('jobs',[])}
    for task,item in enumerate(manifest['volumes'],1):
        base=f'shard_{task:03d}';paths,attempt=choose_tables(run,base,checkpoint_root)
        try:count,ids,last,sources=hit_snapshot(paths)
        except FileNotFoundError:
            # Original workers rename tables when publishing completion.
            paths,attempt=choose_tables(run,base,checkpoint_root)
            if not all(p.exists() for p in paths):paths=[run/(base+'.hits.hmmscan.tbl')]
            count,ids,last,sources=hit_snapshot(paths)
        all_ids.update(ids);hit_rows+=count
        state=json.loads((run/(base+'.status.json')).read_text())
        complete=(run/(base+'.complete.json')).exists()
        for fp in item['fingerprints']:
            st=Path(fp['path']).stat()
            if st.st_size!=fp['bytes'] or st.st_mtime_ns!=fp['mtime_ns']:raise ValueError('Source volume changed')
        volume=Volume(item['prefix'],map_sequences=False)
        try:
            if volume.count!=item['sequences']:raise ValueError('Volume count changed')
            oids=[volume.find(a) for a in last]
            valid=all(o is not None and volume.title(o)==a for a,o in zip(last,oids))
            valid=valid and oids==sorted(set(oids),reverse=True)
            if not valid:raise ValueError('Last-hit accession/order cannot be verified in shard '+str(task))
            position=oids[0]+1 if oids else 0
            traversed=volume.count if complete else position
        finally:volume.close()
        source_job=str(state.get('job_id') or cfg['source_job_id'])
        job=next((j for j in jobs if j['job_id']==source_job and task_matches(j['tasks'],task)),None)
        if job is None and task in retry_ids:
            job=next((j for j in jobs if j['job_id']==retry_ids[task]),None)
            if job:source_job=retry_ids[task]
        phase='complete' if complete else ('running' if job and job['state']=='r' else
               ('queued' if job else 'not_in_queue'))
        shards.append(dict(shard=task,complete=complete,phase=phase,job_id=source_job,
                           scheduler_state=job['state'] if job else None,attempt=attempt,
                           slots=job['slots'] if job else 0,
                           total=item['sequences'],last_hit=last[0] if last else None,
                           last_hit_position_1based=position,records_passed_lower_bound=traversed,
                           percent_lower_bound=100*traversed/item['sequences'],hit_rows=count,
                           unique_proteins=len(ids),sources=sources))
    passed=sum(r['records_passed_lower_bound'] for r in shards);phases=Counter(r['phase'] for r in shards)
    auxiliary=set(cfg.get('auxiliary_job_ids',[]))
    if continuation.get('continuation_merge_job'):auxiliary.add(continuation['continuation_merge_job']['job_id'])
    return dict(captured=captured,finished=timestamp(),manifest_sha256=hashlib.sha256(manifest_bytes).hexdigest(),
                total_sequences=manifest['total_sequences'],records_passed_lower_bound=passed,
                percent_lower_bound=100*passed/manifest['total_sequences'],hit_rows=hit_rows,
                unique_proteins=len(all_ids),completed_shards=phases['complete'],running_shards=phases['running'],
                queued_shards=phases['queued'],missing_from_queue=phases['not_in_queue'],
                running_slots=sum(r['slots'] for r in shards if r['phase']=='running'),
                auxiliary_jobs=[j for j in jobs if j['job_id'] in auxiliary],shards=shards)


def comparison(previous, current):
    if previous is None:return None
    if previous.get('manifest_sha256') and previous['manifest_sha256']!=current['manifest_sha256']:
        raise ValueError('Previous snapshot belongs to a different manifest')
    elapsed=(datetime.fromisoformat(current['captured'])-datetime.fromisoformat(previous['captured'])).total_seconds()
    if elapsed<=0:raise ValueError('Snapshot timestamps are not increasing')
    delta={key:current[key]-previous[key] for key in
           ['records_passed_lower_bound','hit_rows','unique_proteins','completed_shards','running_shards']
           if key in previous}
    old={r['shard']:r for r in previous['shards']};changes=[]
    for r in current['shards']:
        p=old[r['shard']];gain=r['records_passed_lower_bound']-p['records_passed_lower_bound']
        changes.append(dict(shard=r['shard'],previous_percent=p['percent_lower_bound'],
                            current_percent=r['percent_lower_bound'],record_position_gain=gain,
                            newly_complete=r['complete'] and not p['complete'],
                            unchanged_last_hit=r['last_hit']==p['last_hit'],
                            rewound_to_checkpoint=gain<0))
    return dict(previous_captured=previous['captured'],elapsed_seconds=elapsed,deltas=delta,
                last_hit_position_rate_per_second=delta['records_passed_lower_bound']/elapsed,
                percentage_point_gain=current['percent_lower_bound']-previous['percent_lower_bound'],
                newly_completed=[r['shard'] for r in changes if r['newly_complete']],
                advanced_shards=sum(r['record_position_gain']>0 for r in changes),
                unchanged_last_hit_shards=[r['shard'] for r in changes if r['unchanged_last_hit'] and not old[r['shard']]['complete']],
                rewound_shards=[r['shard'] for r in changes if r['rewound_to_checkpoint']],shards=changes)


def update_evidence(path,key,value):
    text=path.read_text();marker=json.dumps(key)+': ';position=text.find(marker)
    replacement=json.dumps(value,indent=2).replace('\n','\n    ')
    if position>=0:
        start=position+len(marker);_,size=json.JSONDecoder().raw_decode(text[start:])
        text=text[:start]+replacement+text[start+size:]
    else:
        start=text.index('"records": {')+len('"records": {')
        text=text[:start]+'\n    '+marker+replacement+','+text[start:]
    json.loads(text);path.write_text(text)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.config.read_text());latest=Path(cfg['snapshot']);history=Path(cfg['history'])
    latest.parent.mkdir(parents=True,exist_ok=True);history.parent.mkdir(parents=True,exist_ok=True)
    # Lock the single history file: repeated reports never create per-shard files.
    with history.open('a+') as log:
        fcntl.flock(log,fcntl.LOCK_EX)
        previous=json.loads(latest.read_text()) if latest.exists() else None
        if previous is None and cfg.get('bootstrap_snapshot'):
            previous=json.loads(Path(cfg['bootstrap_snapshot']).read_text())
            previous.update(cfg.get('bootstrap_totals',{}))
            previous.setdefault('completed_shards',sum(r['complete'] for r in previous['shards']))
            if log.tell()==0:log.write(json.dumps(dict(kind='bootstrap',snapshot=previous))+'\n')
        current=snapshot(cfg);change=comparison(previous,current)
        log.write(json.dumps(dict(kind='snapshot',snapshot=current,comparison=change))+'\n');log.flush()
        temporary=latest.with_suffix('.tmp');temporary.write_text(json.dumps(current,indent=2)+'\n');temporary.replace(latest)
        if cfg.get('evidence'):
            update_evidence(Path(cfg['evidence']),cfg['evidence_key'],dict(snapshot=current,comparison=change,
                configuration_path=str(args.config.resolve()),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                method='Exact last-hit accession positions are progress lower bounds; record-position gain is not an exact processing-rate counter. No scan jobs changed.'))
    summary={k:v for k,v in current.items() if k!='shards'}
    print(json.dumps(dict(current=summary,comparison=change),indent=2))


if __name__=='__main__':main()
