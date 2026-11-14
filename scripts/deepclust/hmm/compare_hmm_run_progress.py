#!/usr/bin/env python3
"""Compare independent HMM runs by verified last-hit positions over one interval."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import time

from scripts.deepclust.search.compare_hit_sequence_duplicates import Volume
from scripts.deepclust.hmm.report_hmm_progress import hit_snapshot, choose_tables, update_evidence


def sample(case):
    run=Path(case['run']);task=case['task'];manifest=json.loads((run/'manifest.json').read_text())
    item=manifest['volumes'][task-1];base=f'shard_{task:03d}'
    state=json.loads((run/(base+'.status.json')).read_text())
    paths,kind=choose_tables(run,base,None)
    try:count,ids,last,sources=hit_snapshot(paths)
    except FileNotFoundError:count,ids,last,sources=0,set(),[],[]
    volume=Volume(item['prefix'],map_sequences=False)
    start=item.get('start_oid_zero_based',0)
    try:
        if last:
            oid=volume.find(last[0])
            if oid is None or volume.title(oid)!=last[0]:raise ValueError('Accession lookup failed')
            position=oid+1
        else:position=start
        complete=(run/(base+'.complete.json')).exists()
        if complete:position=start+item['sequences']
    finally:volume.close()
    return dict(label=case['label'],run=str(run),task=task,job_id=state['job_id'],
                timestamp=datetime.now(timezone.utc).isoformat(),started=state['started'],
                complete=complete,last_hit=last[0] if last else None,global_record_position=position,
                run_start_oid=start,run_records_passed_lower_bound=position-start,
                total_run_sequences=item['sequences'],hit_rows=count,unique_proteins=len(ids),sources=sources,
                hmm_threads=manifest['config']['hmm_threads'],
                model_storage=state.get('model_storage',{'mode':'shared'})['mode'])


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.config.read_text());points=[]
    output=Path(cfg['output']);history=Path(cfg['history'])
    if output.exists() or history.exists():raise ValueError('Use a fresh comparison output/history')
    for index in range(cfg['samples']):
        point=[sample(case) for case in cfg['runs']];points.append(point)
        with history.open('a') as handle:handle.write(json.dumps(point)+'\n')
        result=dict(status='complete' if index+1==cfg['samples'] else 'sampling',samples=len(points),
                    configuration_path=str(args.config.resolve()),first=points[0],latest=point,comparison=[])
        if index:
            for first,last in zip(points[0],point):
                elapsed=(datetime.fromisoformat(last['timestamp'])-datetime.fromisoformat(first['timestamp'])).total_seconds()
                gain=last['global_record_position']-first['global_record_position']
                result['comparison'].append(dict(label=last['label'],elapsed_seconds=elapsed,
                    record_position_gain=gain,observed_records_per_second=gain/elapsed,
                    additional_hit_rows=last['hit_rows']-first['hit_rows']))
        result['limitation']='Last-hit positions are lower bounds. Sparse hits and buffered rows can make short-interval rates jump; these are not exact live counters.'
        output.write_text(json.dumps(result,indent=2)+'\n')
        if cfg.get('evidence'):update_evidence(Path(cfg['evidence']),cfg['evidence_key'],result)
        print(json.dumps(dict(sample=len(points),comparison=result['comparison'])),flush=True)
        if index+1<cfg['samples']:time.sleep(cfg['interval_seconds'])


if __name__=='__main__':main()
