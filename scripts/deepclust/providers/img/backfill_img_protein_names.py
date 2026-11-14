#!/usr/bin/env python3
"""Politely backfill official names for cached IMG identities with durable resume."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import sqlite3
import time
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed
from urllib.parse import urlencode

from scripts.deepclust.providers.img.img_batch_mapping import validated_links
from scripts.deepclust.providers.img.img_html_table import table_records
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.providers.img.img_request_retry import configure
from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb, safe_url
from scripts.deepclust.common.nucleotide_common import Unresolved, now, write_json


def fetch_names(web, controls, rows):
    fields=list(controls['query'].items())
    for row in rows:
        value=row['native'] if row['native'].isdigit() else row['taxon']+' assembled '+row['native']
        fields.append((controls['protein_parameter'],value))
    text,url=web.request('get',web.base_url+'?'+urlencode(fields))
    records=table_records(web,text,url)
    annotations={}; rejected={}; valid=[]
    wanted={(r['taxon'],r['native']) for r in rows}
    columns=controls['columns']
    for record in records:
        identity=str(record.get(columns['protein'],'')).split()
        taxon=str(record.get(columns['taxon'],''))
        # IMG may return a numeric gene with an empty taxon hyperlink instead
        # of a taxon ID. Report this input; never attach a name by guessing taxon.
        if len(identity)==1 and identity[0].isdigit() and not taxon.isdigit():
            matches=[key for key in wanted if key[1]==identity[0]]
            if not matches:
                raise Unresolved('batch_mapping_invalid','Unexpected numeric protein in annotation table')
            for key in matches:rejected[key]='taxon_not_returned'
            continue
        valid.append(record)
    validated_links(valid,rows,controls,url,unmapped={},annotations=annotations)
    return annotations,safe_url(url),rejected


def fetch_batch(cfg,settings,rows):
    # A process main thread is required for ImgWeb's hard SIGALRM deadline.
    web=configure(ImgWeb(cfg['base_url'],Path(cfg['cookie_file']),tuple(cfg['timeout']),
        cfg['max_hops'],settings,cfg['request_interval']),cfg)
    try:return fetch_names(web,settings['batch_mapping'],rows)
    finally:web.session.close()


def run(cfg):
    for key in ('batch_size','request_interval','batch_pause_seconds'):
        if not isinstance(cfg[key],(int,float)) or cfg[key]<=0:
            raise ValueError(key+' must be positive')
    if not isinstance(cfg['batch_size'],int):raise ValueError('batch_size must be an integer')
    if not isinstance(cfg['workers'],int) or cfg['workers']<1:raise ValueError('workers must be a positive integer')
    out=Path(cfg['output']);out.mkdir(parents=True,exist_ok=True)
    with (out/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        settings=json.loads(Path(cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
        controls=settings['batch_mapping']
        if not controls['columns'].get('gene_name'):
            raise ValueError('Source settings must include the official GeneName field')
        request=dict(configuration=cfg,source_settings_sha256=hashlib.sha256(Path(cfg['source_settings']).read_bytes()).hexdigest())
        receipt=out/'request.json'
        if receipt.exists() and json.loads(receipt.read_text())!=request:
            previous=json.loads(receipt.read_text())
            old=json.loads(json.dumps(previous));new=json.loads(json.dumps(request))
            old['configuration'].pop('workers',None);new['configuration'].pop('workers',None)
            if old!=new:raise ValueError('Resume requires unchanged inputs and source settings; only workers may change')
            with (out/'configuration_changes.jsonl').open('a') as handle:
                handle.write(json.dumps(dict(updated=now(),previous=previous,current=request))+'\n')
            write_json(receipt,request)
        cache=MappingCache(cfg['mapping_cache'],cfg['mapping_cache_timeout_seconds'])
        state=sqlite3.connect(out/'state.sqlite');state.row_factory=sqlite3.Row
        state.execute('CREATE TABLE IF NOT EXISTS tasks(taxon TEXT,native TEXT,protein TEXT,status TEXT,reason TEXT,PRIMARY KEY(taxon,native))')
        state.execute('CREATE INDEX IF NOT EXISTS task_status ON tasks(status,taxon,native)')
        if not receipt.exists():
            placeholders=','.join('?' for _ in cfg['providers'])
            rows=cache.db.execute('SELECT taxon,native,MIN(protein) FROM relationships '
                f'WHERE provider IN ({placeholders}) GROUP BY taxon,native',cfg['providers']).fetchall()
            if any(not r['taxon'] or not r['taxon'].isdigit() or not r['native'] or any(c.isspace() for c in r['native']) for r in rows):
                raise ValueError('Cached identity needs taxon/native resolution before annotation retrieval')
            with state:state.executemany('INSERT OR IGNORE INTO tasks VALUES (?,?,?,"pending","")',[tuple(r) for r in rows])
            write_json(receipt,request)
        def report(status,**extra):
            counts=dict(state.execute('SELECT status,count(*) FROM tasks GROUP BY status').fetchall())
            result=dict(status=status,updated=now(),requested=sum(counts.values()),outcomes=counts,workers=cfg['workers'],**extra)
            write_json(out/'status.json',result);print(json.dumps(result),flush=True)
            return result
        report('running')
        try:
            with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=multiprocessing.get_context('fork')) as pool:
                while True:
                    rows=[dict(r) for r in state.execute('SELECT taxon,native,protein FROM tasks WHERE status="pending" ORDER BY taxon,native LIMIT ?',(cfg['batch_size']*cfg['workers'],))]
                    if not rows:break
                    pending=[]
                    with state:
                        for row in rows:
                            if cache.annotation(row['taxon'],row['native']):
                                state.execute('UPDATE tasks SET status="cached" WHERE taxon=? AND native=?',(row['taxon'],row['native']))
                            else:pending.append(row)
                    if not pending:continue
                    batches=[pending[i:i+cfg['batch_size']] for i in range(0,len(pending),cfg['batch_size'])]
                    report('requesting',batch_proteins=len(pending),parallel_batches=len(batches),first_protein=pending[0]['protein'])
                    futures={pool.submit(fetch_batch,cfg,settings,batch):batch for batch in batches}
                    errors=[]
                    for future in as_completed(futures):
                        try:names,source,rejected=future.result()
                        except Exception as error:
                            errors.append(error);continue
                        batch=futures[future]
                        # Only this coordinator writes SQLite; workers own HTTP sessions.
                        # Persist annotations before task checkpoints. No parent changes.
                        for row in batch:
                            key=(row['taxon'],row['native'])
                            if key in names:
                                cache.store_annotation(*key,names[key],source,
                                    dict(kind='official_expanded_table_response',taxon=key[0],native=key[1]))
                        with state:
                            for row in batch:
                                key=(row['taxon'],row['native']);status='found' if key in names else 'missing'
                                state.execute('UPDATE tasks SET status=?,reason=? WHERE taxon=? AND native=?',
                                    (status,'' if status=='found' else rejected.get(key,'name_not_returned'),*key))
                        report('running')
                    if errors:raise errors[0]
                    time.sleep(cfg['batch_pause_seconds'])
            with (out/'unresolved_names.tsv').open('w') as handle:
                writer=csv.writer(handle,delimiter='\t',lineterminator='\n')
                writer.writerow(['taxon','native','protein','reason'])
                writer.writerows(state.execute('SELECT taxon,native,protein,reason FROM tasks WHERE status="missing" ORDER BY taxon,native'))
            result=report('complete');write_json(out/'summary.json',result)
        except BaseException as error:
            report('paused_on_error',reason=error.reason if isinstance(error,Unresolved) else type(error).__name__)
            raise
        finally:
            state.close();cache.close()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
