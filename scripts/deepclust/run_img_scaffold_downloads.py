#!/usr/bin/env python3
"""Reuse full-contig caches, then roll exact scaffold selections through IMG Cart."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import subprocess

from img_contig_cache import ContigCache
from img_scaffold_web import ImgWeb
from img_request_retry import configure, retry_delays
from prepare_img_scaffold_cart import upload_verified, cart_members
from retrieve_img_online_contigs import cached_sequence
from download_img_scaffold_cart import verify_saved
from img_missing_fasta import verified_entries,load_report,publish_report,validate_missing
from nucleotide_common import fasta_records, validate_nucleotide, write_json, now, Unresolved


def key(entry):
    return str(entry['taxon']), entry['scaffold']


def prepare(cfg, entries, out, report):
    planfile=out/'queue_plan.json'
    if planfile.exists():
        plan=json.loads(planfile.read_text())
        missing=json.loads((out/'missing_scaffolds.json').read_text())
        if hashlib.sha256((out/'missing_scaffolds.json').read_bytes()).hexdigest()!=plan['missing_sha256']:
            raise ValueError('Frozen download queue checksum mismatch')
        return plan,missing
    wanted={key(e):e for e in entries};missing=dict(wanted)
    shared=ContigCache(cfg['download']['scaffold_cache_database'],cfg['download']['scaffold_cache_objects'],cfg['download']['cache_timeout_seconds'])
    counters=dict(reused_shared=0,reused_exports=0,reused_IMGVR=0,reused_project_sources=0)
    def publish(entry,seq,source,category):
        validate_nucleotide(seq);seq=seq.upper()
        if len(seq)!=entry['length']:raise ValueError('Cached full-scaffold length mismatch')
        old=shared.get(entry['taxon'],entry['scaffold'],entry['length'])
        if old is not None and old!=seq:raise ValueError('Conflicting cached full-scaffold sequences')
        if old is None:shared.put(entry['taxon'],entry['scaffold'],entry['length'],seq,source)
        if missing.pop(key(entry),None) is not None:counters[category]+=1
    try:
        indexed={(r['taxon'],r['scaffold'],r['length']) for r in shared.db.execute('SELECT taxon,scaffold,length FROM contigs')}
        for i,e in enumerate(entries,1):
            seq=(shared.get(e['taxon'],e['scaffold'],e['length'])
                 if (e['taxon'],e['scaffold'],e['length']) in indexed else None)
            if seq is not None:missing.pop(key(e));counters['reused_shared']+=1
            if i%cfg['progress_interval']==0:report('checking_shared_cache',checked_scaffolds=i,**counters)
        seen_paths=set()
        for name in cfg['cached_result_fastas']:
            path=Path(name).resolve()
            if path in seen_paths:continue
            seen_paths.add(path);report('checking_cached_exports',current_file=str(path),**counters)
            with path.open() as f:
                for header,seq in fasta_records(f):
                    identity=header.split()[0];parts=identity.split('|');candidate=None
                    if len(parts)==2 and parts[0].isdigit():candidate=(parts[0],parts[1])
                    elif len(parts)==3 and parts[0].startswith('IMG_') and parts[0][4:].isdigit():
                        candidate=(parts[0][4:],parts[2])
                    if candidate in wanted:
                        publish(wanted[candidate],seq,'verified_export:'+str(path)+'#'+identity,'reused_exports')
        if cfg['cached_imgvr_fastas']:
            db=sqlite3.connect(Path(cfg['mapping_cache']).resolve().as_uri()+'?mode=ro',uri=True)
            db.row_factory=sqlite3.Row;aliases={}
            try:
                for r in db.execute("SELECT * FROM relationships WHERE provider='IMG/VR' AND quality='verified' AND kind='full_viral_contig'"):
                    evidence=json.loads(r['evidence_json'])
                    candidate=(r['taxon'],evidence.get('imgvr_original_scaffold'))
                    if evidence.get('imgvr_original_coordinates')!='whole' or candidate not in wanted:continue
                    entry=wanted[candidate]
                    if r['length']!=entry['length']:continue
                    aliases.setdefault(r['contig'],[]).append((entry,evidence['imgvr_sequence_sha256'],r['release']))
            finally:db.close()
            for name in cfg['cached_imgvr_fastas']:
                report('checking_cached_IMGVR',current_file=name,**counters)
                with Path(name).open() as f:
                    for header,seq in fasta_records(f):
                        for entry,expected,release in aliases.get(header.split()[0],[]):
                            if hashlib.sha256(seq.upper().encode()).hexdigest()!=expected:
                                raise ValueError('Cached IMG/VR whole-record checksum disagrees with pinned mapping')
                            publish(entry,seq,'IMG/VR:'+release+':'+header.split()[0]+':'+name,'reused_IMGVR')
        db=sqlite3.connect(Path(cfg['project_cache']).resolve().as_uri()+'?mode=ro',uri=True);db.row_factory=sqlite3.Row
        versions={}
        try:
            remaining=list(missing.values())
            for i,e in enumerate(remaining,1):
                seq=cached_sequence(db,versions,e)
                if seq is not None:publish(e,seq,'verified_project_cache:'+cfg['project_cache'],'reused_project_sources')
                if i%cfg['progress_interval']==0:report('checking_project_cache',checked_scaffolds=i,source_candidates=len(remaining),**counters)
        finally:db.close()
    finally:shared.close()
    selected=[e for e in entries if key(e) in missing]
    write_json(out/'missing_scaffolds.json',selected)
    plan=dict(prepared=now(),requested_scaffolds=len(entries),requested_nucleotides=sum(e['length'] for e in entries),
        cached_scaffolds=len(entries)-len(selected),missing_scaffolds=len(selected),missing_nucleotides=sum(e['length'] for e in selected),
        cart_capacity=cfg['cart_capacity'],cart_batches=(len(selected)+cfg['cart_capacity']-1)//cfg['cart_capacity'],
        missing_sha256=hashlib.sha256((out/'missing_scaffolds.json').read_bytes()).hexdigest(),**counters)
    write_json(planfile,plan);return plan,selected


def verified_download(directory,entries):
    receipt=directory/'download_verified.json'
    if not receipt.exists():return False
    expected=json.loads(receipt.read_text());path=directory/'full_scaffolds.fna'
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected['fasta_sha256']:
        raise ValueError('Completed cart transfer checksum failed')
    available,missing=verified_entries(directory,entries)
    verify_saved(path,available)
    return True


def verified_transfer(directory,entries):
    return (directory/'cart_cleanup_verified.json').exists() and verified_download(directory,entries)


def run(cfg,plan_only=False):
    out=Path(cfg['output']);out.mkdir(parents=True,exist_ok=True)
    with (out/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        source=Path(cfg['entries']);entries=json.loads(source.read_text())
        if len({key(e) for e in entries})!=len(entries):raise ValueError('Duplicate frozen scaffold identities')
        request=dict(config=cfg,entries_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
        if (out/'request.json').exists():
            previous=json.loads((out/'request.json').read_text())
            def semantic(value):
                config={k:v for k,v in value['config'].items() if k!='cart_upload_size'}
                config['download']={k:v for k,v in config['download'].items() if k not in ('request_deadline_seconds','skip_missing_fasta','missing_fasta_report')}
                return dict(entries_sha256=value['entries_sha256'],config=config)
            if semantic(previous)!=semantic(request):raise ValueError('Job source/configuration changed')
            with (out/'resume_requests.jsonl').open('a') as f:
                f.write(json.dumps(dict(request,resumed=now()))+'\n');f.flush();os.fsync(f.fileno())
        else:write_json(out/'request.json',request)
        state=dict(started=now(),requested_scaffolds=len(entries),completed_cart_batches=0,downloaded_scaffolds=0,unavailable_scaffolds=0,processed_scaffolds=0)
        def report(stage,**extra):
            state.update(extra,stage=stage,updated=now());write_json(out/'status.json',state);print(json.dumps(state),flush=True)
        try:
            plan,missing=prepare(cfg,entries,out,report)
            state.update(plan);report('plan_ready')
            if plan_only:return
            settings=json.loads(Path(cfg['download']['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
            controls=settings['scaffold_cart']
            if not 1<=cfg['cart_capacity']<=controls['max_cart_scaffolds']:raise ValueError('Configured cart capacity exceeds provider setting')
            if not 1<=cfg['cart_upload_size']<=cfg['cart_capacity']:raise ValueError('Invalid cart upload size')
            with Path(cfg['cart_lock']).open('a') as cartlock:
                fcntl.flock(cartlock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                for number,start in enumerate(range(0,len(missing),cfg['cart_capacity']),1):
                    batch=missing[start:start+cfg['cart_capacity']];directory=out/'cart_batches'/('%03d'%number);directory.mkdir(parents=True,exist_ok=True)
                    transfer=directory/'download'
                    state.update(active_cart_batch=number,active_batch_scaffolds=len(batch),transfer_status=str(transfer/'status.json'))
                    if not verified_transfer(transfer,batch):
                        d=cfg['download'];web=configure(ImgWeb(d['base_url'],Path(d['cookie_file']),tuple(d['timeout']),d['max_hops'],settings,d['request_interval']),d)
                        selected={e['taxon']+'|'+e['scaffold']:e for e in batch}
                        # Unknown user/cart entries are preserved and stop this job.
                        live=cart_members(web,selected)
                        pending=[e for k,e in selected.items() if k not in live]
                        snapshot=directory/'snapshot.json'
                        if snapshot.exists():
                            if json.loads(snapshot.read_text())!=batch:raise ValueError('Existing cart snapshot changed')
                        else:write_json(snapshot,batch)
                        download_cfg=dict(d,snapshot=str(snapshot),output=str(transfer),clear_downloaded_entries=True)
                        write_json(directory/'download_config.json',download_cfg)
                        # Verified DNA can resume cleanup without refilling an already-cleared cart.
                        if not verified_download(transfer,batch):
                            report('filling_cart',cart_entries_present=len(live),cart_entries_to_add=len(pending))
                            for offset in range(0,len(pending),cfg['cart_upload_size']):
                                part=pending[offset:offset+cfg['cart_upload_size']]
                                def retry_report(attempt,delay):report('waiting_cart_retry',attempt=attempt,delay_seconds=delay)
                                upload_verified(web,selected,part,retry_delays(cfg,'cart_retry_delays_seconds'),retry_report)
                                report('filling_cart',cart_entries_present=len(live)+min(offset+len(part),len(pending)))
                            actual=cart_members(web,selected)
                            if len(actual)!=len(batch):raise ValueError('Cart does not match frozen full batch')
                            write_json(directory/'cart_verified.json',dict(verified=now(),scaffolds=len(actual),snapshot_sha256=hashlib.sha256(snapshot.read_bytes()).hexdigest()))
                        web.session.close();report('downloading_cart')
                        command=[cfg['python'],str(Path(__file__).with_name('download_img_scaffold_cart.py')),'--config',str(directory/'download_config.json')]
                        write_json(directory/'launch.json',dict(started=now(),command=command))
                        with (directory/'download.log').open('ab') as log:
                            process=subprocess.run(command,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
                        if process.returncode:
                            error=json.loads((transfer/'status.json').read_text()) if (transfer/'status.json').exists() else {}
                            raise Unresolved(error.get('failure','download_worker_failed'),error.get('failure_detail','Return code '+str(process.returncode)))
                        if not verified_transfer(transfer,batch):raise ValueError('Download/cleanup completion receipts are absent')
                    receipt_path=transfer/'download_verified.json'
                    receipt=json.loads(receipt_path.read_text()) if receipt_path.exists() else dict(scaffolds=len(batch))
                    records=load_report(transfer/'unavailable_scaffolds.tsv')
                    if records:publish_report(out/'unavailable_scaffolds.tsv',records)
                    state['completed_cart_batches']+=1
                    state['downloaded_scaffolds']+=receipt['scaffolds']
                    state['unavailable_scaffolds']+=receipt.get('unavailable_scaffolds',0)
                    state['processed_scaffolds']+=len(batch)
                    report('cart_batch_complete')
            shared=ContigCache(cfg['download']['scaffold_cache_database'],cfg['download']['scaffold_cache_objects'],cfg['download']['cache_timeout_seconds'])
            temporary=out/'full_scaffolds.fna.partial';digest=hashlib.sha256()
            missing_records=load_report(out/'unavailable_scaffolds.tsv')
            unavailable=set(validate_missing(missing_records,entries))
            returned=0;returned_nt=0
            try:
                report('verifying_all_cached_scaffolds')
                with temporary.open('wb') as f:
                    for i,e in enumerate(entries,1):
                        if key(e) in unavailable:continue
                        seq=shared.get(e['taxon'],e['scaffold'],e['length'])
                        if seq is None:raise ValueError('Requested scaffold missing from common sequence cache')
                        data=('>'+e['taxon']+'|'+e['scaffold']+'\n'+'\n'.join(seq[j:j+80] for j in range(0,len(seq),80))+'\n').encode()
                        f.write(data);digest.update(data);returned+=1;returned_nt+=len(seq)
                        if i%cfg['progress_interval']==0:report('verifying_all_cached_scaffolds',verified_scaffolds=i)
                    f.flush();os.fsync(f.fileno())
                temporary.replace(out/'full_scaffolds.fna')
            finally:shared.close()
            if returned+len(unavailable)!=len(entries):raise ValueError('Final DNA and unavailable records do not account for requested scaffolds')
            write_json(out/'completion.json',dict(completed=now(),requested_scaffolds=len(entries),scaffolds=returned,unavailable_scaffolds=len(unavailable),nucleotides=returned_nt,all_requested_scaffolds_accounted_for=returned+len(unavailable)==len(entries),fasta_sha256=digest.hexdigest(),unavailable_report=str(out/'unavailable_scaffolds.tsv') if unavailable else None,queue_plan=plan))
            report('complete')
        except Exception as error:
            report('stopped_on_problem',failure=getattr(error,'reason',type(error).__name__),failure_detail=getattr(error,'detail',str(error)))
            raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);p.add_argument('--plan-only',action='store_true');a=p.parse_args()
    run(json.loads(a.config.read_text()),a.plan_only)
