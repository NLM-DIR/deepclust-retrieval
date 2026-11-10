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
from urllib.parse import urlencode

from img_scaffold_web import ImgWeb, Page, check_gene_identity, scaffold_links
from img_scaffold_cart import prepare_cart, table_records
from retrieve_img_online_contigs import cached_sequence
from nucleotide_common import fasta_records, now, write_json, Unresolved


def run(cfg):
    out = Path(cfg['output']); out.mkdir(parents=True, exist_ok=True)
    lock = (out/'worker.lock').open('a'); fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    state = dict(started=now(), target_scaffolds=cfg['target_scaffolds'],
                 checked_proteins=0, skipped_cached_scaffolds=0, identified_scaffolds=0, added_scaffolds=0)
    def report(stage):
        state.update(stage=stage, updated=now()); write_json(out/'status.json', state)
        print(json.dumps(state), flush=True)
    try:
        if (out/'request.json').exists():
            raise ValueError('Refusing an implicit restart of an existing job')
        write_json(out/'request.json', dict(config=cfg,
            input_sha256=hashlib.sha256(Path(cfg['input']).read_bytes()).hexdigest()))
        settings = json.loads(Path(cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
        web = ImgWeb(cfg['base_url'], Path(cfg['cookie_file']), tuple(cfg['timeout']),
                     cfg['max_hops'], settings, cfg['request_interval'])
        text,url = web.request('get', web.base_url+'?'+urlencode(settings['scaffold_cart']['query']))
        if table_records(web,text,url):
            raise ValueError('Expected the previously cleared Scaffold Cart to be empty')
        known = set()
        for name in cfg['cached_result_fastas']:
            with Path(name).open() as f:
                known.update(h.split()[0] for h,s in fasta_records(f))
        db = sqlite3.connect(Path(cfg['cache_database']).resolve().as_uri()+'?mode=ro', uri=True)
        db.row_factory = sqlite3.Row
        versions, selected, waiting = {}, {}, []
        evidence = (out/'protein_to_scaffold.jsonl').open('a')
        def upload():
            if not waiting: return
            write_json(out/'verified_scaffolds.json', list(selected.values()))
            report('uploading_scaffolds')
            prepare_cart(web, None, waiting)
            state['added_scaffolds'] += len(waiting)
            waiting.clear(); report('batch_added')
        report('mapping')
        with Path(cfg['input']).open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                state['current_protein'] = row['protein']; report('mapping')
                template = settings['numeric_gene_query'] if row['native'].isdigit() else settings['metagenome_gene_query']
                query = {k:str(v).format(taxon=row['taxon'],gene=row['native']) for k,v in template.items()}
                text,url = web.request('get', web.base_url+'?'+urlencode(query))
                page = Page(text); check_gene_identity(page,row['native'])
                for link in scaffold_links(page,url,row['taxon']):
                    if not link['length'] or link['length'] <= 0:
                        raise ValueError('Official mapping omitted full scaffold length')
                    key = row['taxon']+'|'+link['scaffold']
                    if key in selected or key in known: continue
                    entry = dict(link,taxon=row['taxon'],protein=row['protein'],native=row['native'])
                    if cached_sequence(db,versions,entry) is not None:
                        known.add(key); state['skipped_cached_scaffolds'] += 1; continue
                    selected[key] = entry; waiting.append(entry)
                    evidence.write(json.dumps(dict(**row,scaffold=link['scaffold'],length=link['length'],mapping_source=url,scaffold_source=link['url']))+'\n')
                    evidence.flush(); os.fsync(evidence.fileno())
                    state['identified_scaffolds'] = len(selected)
                    if len(selected) == cfg['target_scaffolds']: break
                state['checked_proteins'] += 1
                if len(waiting) >= cfg['upload_batch_size'] or len(selected) == cfg['target_scaffolds']: upload()
                if len(selected) == cfg['target_scaffolds']: break
        if len(selected) != cfg['target_scaffolds']:
            raise ValueError('Input exhausted before identifying the requested number of distinct uncached scaffolds')
        # Verify live membership of every requested scaffold, without another upload.
        prepare_cart(web, None, list(selected.values()), upload=False)
        write_json(out/'completion.json',dict(**state,completed=now(),exact_live_cart_membership_verified=True))
        report('complete')
    except Exception as error:
        state['failure'] = error.reason if isinstance(error,Unresolved) else type(error).__name__
        if isinstance(error,ValueError): state['failure_detail'] = str(error)
        report('stopped_on_problem'); raise SystemExit(1) from None


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
