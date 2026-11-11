#!/usr/bin/env python3
"""Download a frozen IMG Scaffold Cart selection, verify it, then remove it."""
import csv
import fcntl
import hashlib
import io
import json
import os
import threading
import time
import subprocess
import signal
from concurrent.futures import ThreadPoolExecutor,as_completed
from contextlib import ExitStack
from pathlib import Path
from urllib.parse import urlencode,urljoin

from img_scaffold_web import ImgWeb,Page
from img_request_retry import configure,retry_delays,TRANSIENT
from img_scaffold_cart import table_records,fasta_batch,ScaffoldSequences
from img_missing_fasta import publish_report,load_report,validate_missing
from img_gene_cart import remove_cart_selections
from nucleotide_common import now,write_json,fasta_records,validate_nucleotide,Unresolved
from script_config import ArgumentParser,default_value
from img_contig_cache import ContigCache


def export_existing(web,controls,entries,request_fields=None,missing_messages=()):
    if request_fields is not None:
        fields=[tuple(pair) for pair in request_fields]
        if tuple(controls['full_scaffold_option']) not in fields:
            raise ValueError('Direct export must explicitly request full-scaffold DNA')
        if sum(name==controls['export_button'] for name,value in fields)!=1:
            raise ValueError('Direct export requires the verified full-scaffold export control')
        if any(name==controls['selection_field'] for name,value in fields):
            raise ValueError('Direct export selection must come only from the frozen snapshot')
        fields.extend((controls['selection_field'],e['selection']) for e in entries)
        body,_=web.request('post',web.base_url,fields)
    else:
        text,url=web.request('get',web.base_url+'?'+urlencode(controls['query']))
        forms=[(f,b) for f in Page(text).forms for b in f['buttons'] if b.get('name')==controls['export_button']]
        if len(forms)!=1:raise ValueError('Expected one existing full-scaffold export form')
        form,button=forms[0]
        if tuple(controls['full_scaffold_option']) not in form['fields']:raise ValueError('Full-scaffold nucleotide export is not selected')
        fields=[(n,v) for n,v in form['fields'] if n!=controls['selection_field']]
        fields.extend((controls['selection_field'],e['selection']) for e in entries)
        fields.append((button['name'],button['value']))
        body,_=web.request(form['method'],urljoin(url,form['action']),fields)
    wanted={(e['taxon'],e['scaffold']):e for e in entries}
    result=fasta_batch(body,wanted,missing_messages)
    for record in result.unavailable.values():
        record.update(source=web.base_url+'?section=ScaffoldCart',checked_at=now())
    return result


def verify_saved(path,entries):
    wanted={e['taxon']+'|'+e['scaffold']:e for e in entries};seen={}
    with Path(path).open() as f:
        for header,seq in fasta_records(f):
            key=header.split()[0]
            if key not in wanted or key in seen:raise ValueError('Saved FASTA has unknown or duplicate scaffold')
            validate_nucleotide(seq)
            if len(seq)!=wanted[key]['length']:raise ValueError('Saved full-scaffold length mismatch')
            seen[key]=hashlib.sha256(seq.upper().encode()).hexdigest()
    if set(seen)!=set(wanted):raise ValueError('Saved FASTA is incomplete')
    return seen


def read_export_result(path,entries,missing_messages=()):
    path=Path(path);sidecar=Path(str(path)+'.unavailable.json')
    records=json.loads(sidecar.read_text()) if sidecar.exists() else []
    missing=validate_missing(records,entries,missing_messages)
    available=[e for e in entries if (str(e['taxon']),e['scaffold']) not in missing]
    verify_saved(path,available)
    with path.open() as f:
        return ScaffoldSequences({tuple(h.split()[0].split('|',1)):s for h,s in fasta_records(f)},unavailable=missing)


def configured_missing_messages(cfg):
    if not cfg.get('skip_missing_fasta',False):return ()
    if not cfg.get('missing_fasta_report'):raise ValueError('Explicit persistent missing-FASTA report path required')
    messages=json.loads(Path(cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']['scaffold_cart']['missing_fasta_messages']
    if not messages:raise ValueError('No configured explicit missing-FASTA provider messages')
    return tuple(messages)


def fetch_isolated(cfg,entries):
    digest=hashlib.sha256(json.dumps(entries,sort_keys=True).encode()).hexdigest()
    spool=Path(cfg['output'])/'http_exports';spool.mkdir(exist_ok=True)
    destination=spool/(digest+'.fna');error_path=spool/(digest+'.error.json');request=spool/(digest+'.json')
    messages=configured_missing_messages(cfg)
    if destination.exists():
        read_export_result(destination,entries,messages)
    else:
        child=dict(cfg,export_entries=entries,export_output=str(destination))
        worker=Path(__file__).with_name('img_scaffold_export_worker.py')
        last_failure=None
        for attempt,delay in enumerate((None,*retry_delays(cfg,'retry_delays_seconds'))):
            error_path=spool/(digest+'.attempt'+str(attempt+1)+'.'+str(time.time_ns())+'.error.json')
            write_json(request,dict(child,export_error=str(error_path)))
            if delay is not None:
                # Retry metadata contains no cookies or authorization headers.
                logger=configure(type('Log',(),{})(),cfg)
                if getattr(logger,'observer',None):logger.observer(dict(event='export_retry_wait',batch=digest,attempt=attempt+1,delay_seconds=delay,reason=last_failure[0],error_detail=last_failure[1]))
                time.sleep(delay)
            try:
                process=subprocess.run([cfg['export_python'],str(worker),'--config',str(request)],
                    stdin=subprocess.DEVNULL,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=cfg['export_timeout_seconds'])
                if process.returncode in (-signal.SIGALRM,124):raise Unresolved('network_error','ExportDeadlineExceeded')
                if process.returncode:
                    error=json.loads(error_path.read_text()) if error_path.exists() else dict(reason='export_worker_failed',detail='Return code '+str(process.returncode))
                    raise Unresolved(error['reason'],error['detail'])
                read_export_result(destination,entries,messages);break
            except subprocess.TimeoutExpired:
                error=Unresolved('network_error','ExportDeadlineExceeded')
                last_failure=(error.reason,error.detail)
                if attempt==len(retry_delays(cfg,'retry_delays_seconds')):raise error from None
            except Unresolved as error:
                last_failure=(error.reason,error.detail)
                if error.reason not in TRANSIENT or attempt==len(retry_delays(cfg,'retry_delays_seconds')):raise
    return read_export_result(destination,entries,messages)


def download(cfg):
    out=Path(cfg['output']);out.mkdir(parents=True,exist_ok=True)
    with (out/'worker.lock').open('a') as lock,ExitStack() as cleanup:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        snapshot=Path(cfg['snapshot']);entries=json.loads(snapshot.read_text());identity={'config':cfg,'snapshot_sha256':hashlib.sha256(snapshot.read_bytes()).hexdigest()}
        if (out/'request.json').exists():
            previous=json.loads((out/'request.json').read_text())
            def semantic(value):
                return dict(snapshot_sha256=value['snapshot_sha256'],config={k:v for k,v in value['config'].items() if k not in ('download_workers','max_batches_this_run','export_python','export_timeout_seconds','skip_missing_fasta','missing_fasta_report')})
            if semantic(previous)!=semantic(identity):raise ValueError('Existing job has a different snapshot/configuration')
            with (out/'resume_requests.jsonl').open('a') as f:f.write(json.dumps(dict(identity,resumed=now()))+'\n')
        else:write_json(out/'request.json',identity)
        if len({(x['taxon'],x['scaffold']) for x in entries})!=len(entries):raise ValueError('Snapshot contains duplicate identities')
        settings=json.loads(Path(cfg['source_settings']).read_text());queries=settings['img_scaffold_retrieval.py']['queries'];ctl=queries['scaffold_cart']
        web=configure(ImgWeb(cfg['base_url'],Path(cfg['cookie_file']),tuple(cfg['timeout']),cfg['max_hops'],queries,cfg['request_interval']),cfg)
        shared=ContigCache(cfg['scaffold_cache_database'],cfg['scaffold_cache_objects'],cfg['cache_timeout_seconds'])
        cleanup.callback(shared.close)
        messages=configured_missing_messages(cfg)
        unavailable={}
        workers=cfg.get('download_workers',default_value(__file__,'download_workers'))
        if workers<1:raise ValueError('download_workers must be positive')
        pool=cleanup.enter_context(ThreadPoolExecutor(max_workers=workers));local=threading.local()
        previous_status=json.loads((out/'status.json').read_text()) if (out/'status.json').exists() else {}
        state=dict(started=previous_status.get('started',now()),resumed=now(),requested_scaffolds=len(entries),expected_nucleotides=sum(e['length'] for e in entries),downloaded_scaffolds=0,removed_scaffolds=0,reused_shared_scaffolds=0,reused_transfer_scaffolds=0,newly_downloaded_scaffolds=0,unavailable_scaffolds=0,processed_scaffolds=0,download_workers=workers)
        export_started=None
        def report(stage):
            if export_started is not None:state['export_elapsed_seconds']=round(time.monotonic()-export_started,3)
            state.update(stage=stage,updated=now());write_json(out/'status.json',state);print(json.dumps(state),flush=True)
        expected={e['selection'] for e in entries}
        if cfg.get('selection_source','cart')=='official_mapping':
            if cfg['clear_downloaded_entries']:
                raise ValueError('Direct mapped exports must preserve the browser cart')
            if not cfg.get('export_request_fields'):
                raise ValueError('Direct mapped exports require explicit verified request fields')
            report('checking_mapping_manifest')
            manifest=Path(cfg['mapping_manifest']['path']);raw=manifest.read_bytes()
            if hashlib.sha256(raw).hexdigest()!=cfg['mapping_manifest']['sha256']:
                raise ValueError('Official mapping manifest fingerprint mismatch')
            official={}
            for entry in json.loads(raw):
                k=(entry['taxon'],entry['scaffold'])
                value=(entry['length'],entry['selection'])
                if k in official and official[k]!=value:raise ValueError('Conflicting official scaffold metadata')
                official[k]=value
            for entry in entries:
                if official.get((entry['taxon'],entry['scaffold']))!=(entry['length'],entry['selection']):
                    raise ValueError('Download selection differs from official mapped scaffold manifest')
            write_json(out/'mapped_selection_verified.json',dict(verified=now(),scaffolds=len(entries),mapping_manifest=cfg['mapping_manifest'],snapshot_sha256=identity['snapshot_sha256'],browser_cart_read=False,browser_cart_mutated=False))
        elif cfg.get('selection_source','cart')=='cart':
            report('checking_cart')
            text,url=web.request('get',web.base_url+'?'+urlencode(ctl['query']));live=table_records(web,text,url)
            selections=set()
            for row in live:
                for form in Page('<form>'+row.get(ctl['selection_column'],'')+'</form>').forms:
                    selections.update(c['value'] for c in form['choices'] if c['name']==ctl['selection_field'])
            if not expected<=selections and not (out/'download_verified.json').exists() and not (out/'full_scaffolds.fna').exists():raise ValueError('Frozen scaffold selection is missing from the live cart')
        else:raise ValueError('Unknown scaffold selection source')
        batches=out/'batches';batches.mkdir(exist_ok=True);limit=ctl['max_export_scaffolds'];report('downloading')
        def fetch(missing):
            if cfg.get('export_python'):
                return fetch_isolated(cfg,missing)
            if not hasattr(local,'web'):
                local.web=configure(ImgWeb(cfg['base_url'],Path(cfg['cookie_file']),tuple(cfg['timeout']),cfg['max_hops'],queries,cfg['request_interval']),cfg)
            if messages:
                return export_existing(local.web,ctl,missing,cfg.get('export_request_fields'),messages)
            if cfg.get('export_request_fields'):
                return export_existing(local.web,ctl,missing,cfg['export_request_fields'])
            return export_existing(local.web,ctl,missing)
        def publish(batch,path,result=None):
            if result is None:result=read_export_result(path,batch,messages)
            skipped=validate_missing(list(getattr(result,'unavailable',{}).values()),batch,messages)
            available=[e for e in batch if (str(e['taxon']),e['scaffold']) not in skipped]
            if set(result)!={(str(e['taxon']),e['scaffold']) for e in available}:
                raise ValueError('Export does not account for every requested scaffold')
            temporary=path.with_suffix('.partial')
            with temporary.open('w') as f:
                for e in available:
                    seq=result[(e['taxon'],e['scaffold'])];f.write('>'+e['taxon']+'|'+e['scaffold']+'\n')
                    for i in range(0,len(seq),80):f.write(seq[i:i+80]+'\n')
                f.flush();os.fsync(f.fileno())
            verify_saved(temporary,available)
            write_json(Path(str(path)+'.unavailable.json'),list(skipped.values()))
            temporary.replace(path)
            for e in available:
                shared.put(e['taxon'],e['scaffold'],e['length'],result[(e['taxon'],e['scaffold'])],cfg['base_url']+'?section=ScaffoldCart&page=index')
            if skipped:
                publish_report(cfg['missing_fasta_report'],skipped.values())
                publish_report(out/'unavailable_scaffolds.tsv',skipped.values())
                unavailable.update(skipped)
            state['downloaded_scaffolds']+=len(available)
            state['unavailable_scaffolds']=len(unavailable)
            state['processed_scaffolds']=state['downloaded_scaffolds']+len(unavailable)
            report('downloading')
        pending={};scheduled=0;limited=False
        def drain(one=False):
            failure=None
            for future in as_completed(pending):
                batch,path,result,missing=pending[future]
                try:
                    fetched=future.result();result.update(fetched)
                    result.unavailable.update(getattr(fetched,'unavailable',{}))
                    publish(batch,path,result)
                    state['newly_downloaded_scaffolds']+=len(fetched);report('downloading')
                except Exception as error:
                    if failure is None:failure=error
                    for other in pending:other.cancel()
                if one and failure is None:
                    pending.pop(future);return
            pending.clear()
            if failure is not None:raise failure
        for start in range(0,len(entries),limit):
            batch=entries[start:start+limit];path=batches/('%06d.fna'%start)
            if path.exists():
                saved=read_export_result(path,batch,messages);state['reused_transfer_scaffolds']+=len(saved);publish(batch,path,saved);continue
            result=ScaffoldSequences();missing=[]
            for e in batch:
                seq=shared.get(e['taxon'],e['scaffold'],e['length'])
                if seq is None:missing.append(e)
                else:result[(e['taxon'],e['scaffold'])]=seq;state['reused_shared_scaffolds']+=1
            if not missing:publish(batch,path,result);continue
            if cfg.get('max_batches_this_run') is not None and scheduled>=cfg['max_batches_this_run']:
                limited=True;break
            if export_started is None:export_started=time.monotonic()
            pending[pool.submit(fetch,missing)]=(batch,path,result,missing);scheduled+=1
            if len(pending)>=workers:drain(one=True)
        if pending:drain()
        if limited:
            report('paused_after_configured_batch_limit');return state
        final=out/'full_scaffolds.fna';tmp=out/'full_scaffolds.fna.partial'
        with tmp.open('wb') as f:
            for path in sorted(batches.glob('*.fna')):f.write(path.read_bytes())
            f.flush();os.fsync(f.fileno())
        available_entries=[e for e in entries if (str(e['taxon']),e['scaffold']) not in unavailable]
        hashes=verify_saved(tmp,available_entries);tmp.replace(final)
        with (out/'scaffolds.tsv').open('w') as f:
            cols=['taxon','scaffold','length','genome_name','fasta_record_id','sequence_sha256'];w=csv.DictWriter(f,fieldnames=cols,delimiter='\t');w.writeheader()
            for e in available_entries:
                key=e['taxon']+'|'+e['scaffold'];w.writerow({**{k:e[k] for k in cols[:4]},'fasta_record_id':key,'sequence_sha256':hashes[key]})
            f.flush();os.fsync(f.fileno())
        validation=dict(validated=now(),requested_scaffolds=len(entries),scaffolds=len(hashes),unavailable_scaffolds=len(unavailable),nucleotides=sum(e['length'] for e in available_entries),all_snapshot_ids_and_full_lengths_verified=not unavailable,all_returned_ids_and_full_lengths_verified=True,all_snapshot_ids_accounted_for=len(hashes)+len(unavailable)==len(entries),fasta_sha256=hashlib.sha256(final.read_bytes()).hexdigest())
        if unavailable:validation['unavailable_report_sha256']=hashlib.sha256((out/'unavailable_scaffolds.tsv').read_bytes()).hexdigest()
        write_json(out/'download_verified.json',validation);report('download_verified')
        if cfg['clear_downloaded_entries']:
            report('clearing_saved_entries')
            # A prior removal may have succeeded despite a lost response. Re-read
            # membership and remove only still-present, durably verified entries.
            text,url=web.request('get',web.base_url+'?'+urlencode(ctl['query']));before=set()
            for row in table_records(web,text,url):
                for form in Page('<form>'+row.get(ctl['selection_column'],'')+'</form>').forms:
                    before.update(c['value'] for c in form['choices'] if c['name']==ctl['selection_field'])
            remove_cart_selections(web,ctl,expected&before)
            text,url=web.request('get',web.base_url+'?'+urlencode(ctl['query']));remaining=table_records(web,text,url);current=set()
            for row in remaining:
                for form in Page('<form>'+row.get(ctl['selection_column'],'')+'</form>').forms:
                    current.update(c['value'] for c in form['choices'] if c['name']==ctl['selection_field'])
            if expected&current:raise ValueError('Some saved entries remain in the cart')
            if not before-expected<=current:raise ValueError('Unrelated cart entries changed during cleanup')
            state.update(removed_scaffolds=len(expected),cart_remaining_entries=len(remaining));write_json(out/'cart_cleanup_verified.json',dict(verified=now(),removed_scaffolds=len(expected),removed_this_attempt=len(expected&before),reported_unavailable_scaffolds=len(unavailable),remaining_entries=len(remaining),additional_entries_preserved=len(current-expected)))
        report('complete');return state


def main():
    p=ArgumentParser(source_id=__file__,description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.config.read_text())
    try:download(cfg)
    except BlockingIOError:raise SystemExit('Another download worker holds this job lock') from None
    except Exception as error:
        status=Path(cfg['output'])/'status.json'
        state=json.loads(status.read_text()) if status.exists() else {}
        state.update(stage='stopped_on_problem',updated=now(),failure=getattr(error,'reason',type(error).__name__))
        if hasattr(error,'detail'):state['failure_detail']=error.detail
        elif isinstance(error,ValueError):state['failure_detail']=str(error)
        write_json(status,state);print(json.dumps(state),flush=True);raise SystemExit(1) from None

if __name__=='__main__':main()
