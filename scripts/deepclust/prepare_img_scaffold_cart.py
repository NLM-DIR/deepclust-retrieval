#!/usr/bin/env python3
"""Map explicit IMG proteins and add an exact target of uncached scaffolds."""
import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import time
from itertools import islice
from urllib.parse import urlencode

from img_scaffold_web import ImgWeb, Page, check_gene_identity, scaffold_links
from img_scaffold_cart import prepare_cart, table_records
from retrieve_img_online_contigs import cached_sequence
from nucleotide_common import fasta_records, now, write_json, Unresolved
from img_parallel_mapping import ParallelMapper
from img_request_retry import configure, retry_delays, TRANSIENT
from img_contig_cache import ContigCache


def cart_members(web, selected):
    controls=web.settings['scaffold_cart']
    text,url=web.request('get',web.base_url+'?'+urlencode(controls['query']))
    live=set()
    for r in table_records(web,text,url):
        choices=[c for f in Page('<form>'+r.get(controls['selection_column'],'')+'</form>').forms
                 for c in f['choices'] if c['name']==controls['selection_field']]
        if len(choices)!=1:raise ValueError('Cart row has no unambiguous selection identity')
        parts=choices[0]['value'].split()
        if len(parts)!=3 or parts[1]!='assembled':raise ValueError('Unexpected cart identity format')
        key=parts[0]+'|'+parts[2]
        if key not in selected:raise ValueError('Live cart has an entry outside this job; stopping without mutation')
        if int(str(r[controls['length_column']]).replace(',',''))!=selected[key]['length']:
            raise ValueError('Live cart length disagrees with saved official mapping')
        live.add(key)
    return live


def upload_verified(web, selected, waiting, delays, retry_report):
    """Retry uncertain uploads only after reconciling exact live membership."""
    for attempt,delay in enumerate((None,*delays)):
        if delay is not None:
            retry_report(attempt,delay)
            time.sleep(delay)
        try:
            if attempt:
                live=cart_members(web,selected)
                pending=[e for e in waiting if e['taxon']+'|'+e['scaffold'] not in live]
                if not pending:return
            else:pending=waiting
            prepare_cart(web,None,pending)
            return
        except Unresolved as error:
            if error.reason not in TRANSIENT | {'scaffold_not_in_cart'} or attempt==len(delays):raise


def run(cfg):
    out = Path(cfg['output']); out.mkdir(parents=True, exist_ok=True)
    lock = (out/'worker.lock').open('a'); fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    state = dict(started=now(), target_scaffolds=cfg['target_scaffolds'],
                 checked_proteins=0, skipped_cached_scaffolds=0, identified_scaffolds=0, added_scaffolds=0)
    def report(stage):
        state.update(stage=stage, updated=now()); write_json(out/'status.json', state)
        print(json.dumps(state), flush=True)
    mapper, db, evidence, sequence_cache = None, None, None, None
    try:
        workers = cfg['mapping_workers']
        if not cfg.get('mapping_cache'):
            raise ValueError('An explicit permanent mapping_cache path is required')
        sequence_cache=ContigCache(cfg['scaffold_cache_database'],cfg['scaffold_cache_objects'],cfg['cache_timeout_seconds'])
        request = dict(config=cfg,input_sha256=hashlib.sha256(Path(cfg['input']).read_bytes()).hexdigest())
        resumed = (out/'request.json').exists()
        if resumed:
            previous = json.loads((out/'request.json').read_text())
            if not cfg.get('resume_checkpoint'):
                raise ValueError('Explicit resume checkpoint is required for an existing job')
            if previous['input_sha256'] != request['input_sha256'] or previous['config']['target_scaffolds'] != cfg['target_scaffolds']:
                raise ValueError('Resume input or scaffold target differs from the original request')
            state = json.loads(Path(cfg['resume_checkpoint']).read_text())
            for key in ('failure','failure_detail','failed_at'):
                state.pop(key,None)
            state.update(mapping_workers=workers,resumed=now())
            with (out/'resume_requests.jsonl').open('a') as f:
                f.write(json.dumps(dict(request,resumed=now()))+'\n')
        else:
            write_json(out/'request.json', request)
            state['mapping_workers'] = workers
        settings = json.loads(Path(cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
        web = configure(ImgWeb(cfg['base_url'], Path(cfg['cookie_file']), tuple(cfg['timeout']),
                     cfg['max_hops'], settings, cfg['request_interval']),cfg)
        versions, selected, waiting = {}, {}, []
        if resumed:
            with (out/'protein_to_scaffold.jsonl').open() as f:
                for line in f:
                    r = json.loads(line); key = r['taxon']+'|'+r['scaffold']
                    entry = dict(taxon=r['taxon'],scaffold=r['scaffold'],length=r['length'],
                        url=r['scaffold_source'],protein=r['protein'],native=r['native'])
                    if key in selected and selected[key]['length'] != entry['length']:
                        raise ValueError('Saved mappings have inconsistent scaffold lengths')
                    selected[key] = entry
        live = cart_members(web,selected)
        waiting = [e for k,e in selected.items() if k not in live]
        state.update(identified_scaffolds=len(selected),added_scaffolds=len(live))
        known = set()
        for name in cfg['cached_result_fastas']:
            with Path(name).open() as f:
                known.update(h.split()[0] for h,s in fasta_records(f))
        db = sqlite3.connect(Path(cfg['cache_database']).resolve().as_uri()+'?mode=ro', uri=True)
        db.row_factory = sqlite3.Row
        evidence = (out/'protein_to_scaffold.jsonl').open('a')
        def upload():
            if not waiting: return
            write_json(out/'verified_scaffolds.json', list(selected.values()))
            report('uploading_scaffolds')
            def retry_report(attempt,delay):
                state.update(cart_retry_attempt=attempt,retry_delay_seconds=delay)
                report('waiting_cart_retry')
            upload_verified(web,selected,waiting,retry_delays(cfg,'cart_retry_delays_seconds'),retry_report)
            state['added_scaffolds'] += len(waiting)
            state.pop('cart_retry_attempt',None);state.pop('retry_delay_seconds',None)
            waiting.clear(); report('batch_added')
        # Reconcile/retry saved pending uploads before mapping additional inputs.
        if waiting:
            upload()
        report('mapping')
        mapper = ParallelMapper(cfg,settings,workers)
        if cfg.get('mapping_backfill_input'):
            with Path(cfg['mapping_backfill_input']).open() as f:
                recovery=csv.DictReader(f,delimiter='\t')
                state['mapping_backfill_completed']=0
                while True:
                    rows=list(islice(recovery,workers))
                    if not rows:break
                    state['current_protein']=rows[0]['protein'];report('backfilling_permanent_mappings')
                    mapper.map_rows(rows)
                    state['mapping_backfill_completed']+=len(rows)
                    report('backfilling_permanent_mappings')
        with Path(cfg['input']).open() as f:
            reader = csv.DictReader(f, delimiter='\t')
            for _ in range(state['checked_proteins']):
                if next(reader,None) is None:
                    raise ValueError('Resume checkpoint exceeds input length')
            while len(selected) < cfg['target_scaffolds']:
                rows = list(islice(reader,workers))
                if not rows: break
                state['current_protein'] = rows[0]['protein']; report('mapping')
                results = mapper.map_rows(rows)
                for result in results:
                    row=result['row']; state['current_protein']=row['protein']
                    state['mapping_cache_hits']=state.get('mapping_cache_hits',0)+int(result.get('mapping_cache_hit',False))
                    for link in result['links']:
                        key = row['taxon']+'|'+link['scaffold']
                        if key in selected or key in known: continue
                        entry = dict(link,taxon=row['taxon'],protein=row['protein'],native=row['native'])
                        if sequence_cache.get(entry['taxon'],entry['scaffold'],entry['length']) is not None or cached_sequence(db,versions,entry) is not None:
                            known.add(key); state['skipped_cached_scaffolds'] += 1; continue
                        selected[key] = entry; waiting.append(entry)
                        evidence.write(json.dumps(dict(**row,scaffold=link['scaffold'],length=link['length'],mapping_source=result['source'],scaffold_source=link['url']))+'\n')
                        evidence.flush(); os.fsync(evidence.fileno())
                        state['identified_scaffolds'] = len(selected)
                        if len(selected) == cfg['target_scaffolds']: break
                    state['checked_proteins'] += 1
                    # Publish each consumed input offset after its mappings are durable.
                    report('mapped')
                    if len(selected) == cfg['target_scaffolds']: break
                if len(waiting) >= cfg['upload_batch_size'] or len(selected) == cfg['target_scaffolds']: upload()
        if len(selected) != cfg['target_scaffolds']:
            raise ValueError('Input exhausted before identifying the requested number of distinct uncached scaffolds')
        # Verify live membership of every requested scaffold, without another upload.
        prepare_cart(web, None, list(selected.values()), upload=False)
        write_json(out/'completion.json',dict(**state,completed=now(),exact_live_cart_membership_verified=True))
        report('complete')
    except Exception as error:
        state['failure'] = error.reason if isinstance(error,Unresolved) else type(error).__name__
        if isinstance(error,Unresolved):state['failure_detail']=error.detail
        if isinstance(error,ValueError): state['failure_detail'] = str(error)
        report('stopped_on_problem'); raise SystemExit(1) from None
    finally:
        if mapper is not None: mapper.close()
        if evidence is not None: evidence.close()
        if db is not None: db.close()
        if sequence_cache is not None:sequence_cache.close()
        lock.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
