#!/usr/bin/env python3
"""Politely backfill official names for cached IMG identities with durable resume."""
import argparse
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import sqlite3
import time
from urllib.parse import urlencode

from img_batch_mapping import validated_links
from img_html_table import table_records
from img_mapping_cache import MappingCache
from img_request_retry import configure
from img_scaffold_web import ImgWeb, safe_url
from nucleotide_common import Unresolved, now, write_json


def fetch_names(web, controls, rows):
    fields=list(controls['query'].items())
    for row in rows:
        value=row['native'] if row['native'].isdigit() else row['taxon']+' assembled '+row['native']
        fields.append((controls['protein_parameter'],value))
    text,url=web.request('get',web.base_url+'?'+urlencode(fields))
    records=table_records(web,text,url)
    annotations={}
    validated_links(records,rows,controls,url,unmapped={},annotations=annotations)
    return annotations,safe_url(url)


def run(cfg):
    for key in ('batch_size','request_interval','batch_pause_seconds'):
        if not isinstance(cfg[key],(int,float)) or cfg[key]<=0:
            raise ValueError(key+' must be positive')
    if not isinstance(cfg['batch_size'],int):raise ValueError('batch_size must be an integer')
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
            raise ValueError('Resume requires unchanged configuration and source settings')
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
        web=configure(ImgWeb(cfg['base_url'],Path(cfg['cookie_file']),tuple(cfg['timeout']),
            cfg['max_hops'],settings,cfg['request_interval']),cfg)
        def report(status,**extra):
            counts=dict(state.execute('SELECT status,count(*) FROM tasks GROUP BY status').fetchall())
            result=dict(status=status,updated=now(),requested=sum(counts.values()),outcomes=counts,**extra)
            write_json(out/'status.json',result);print(json.dumps(result),flush=True)
            return result
        report('running')
        try:
            while True:
                rows=[dict(r) for r in state.execute('SELECT taxon,native,protein FROM tasks WHERE status="pending" ORDER BY taxon,native LIMIT ?',(cfg['batch_size'],))]
                if not rows:break
                pending=[]
                with state:
                    for row in rows:
                        if cache.annotation(row['taxon'],row['native']):
                            state.execute('UPDATE tasks SET status="cached" WHERE taxon=? AND native=?',(row['taxon'],row['native']))
                        else:pending.append(row)
                if not pending:continue
                report('requesting',batch_proteins=len(pending),first_protein=pending[0]['protein'])
                names,source=fetch_names(web,controls,pending)
                # No scaffold mapping/sequence is changed by this annotation backfill.
                for row in pending:
                    key=(row['taxon'],row['native'])
                    if key in names:
                        cache.store_annotation(*key,names[key],source,
                            dict(kind='official_expanded_table_response',taxon=key[0],native=key[1]))
                with state:
                    for row in pending:
                        key=(row['taxon'],row['native']);status='found' if key in names else 'missing'
                        state.execute('UPDATE tasks SET status=?,reason=? WHERE taxon=? AND native=?',
                            (status,'' if status=='found' else 'name_not_returned',*key))
                report('running')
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
            web.session.close();state.close();cache.close()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
