#!/usr/bin/env python3
"""Retrieve IMG hits in batches through the live Gene/Scaffold Cart forms."""

from collections import Counter, defaultdict
import csv
import fcntl
import json
from pathlib import Path
import sqlite3
import time
from types import SimpleNamespace

from img_gene_cart import map_genes, remove_cart_selections
from img_project_cache import ProjectCache, digest_file
from img_scaffold_cache import ScaffoldCache
from img_scaffold_cart import export_cart
from img_scaffold_retrieval import run as export_hits
from img_scaffold_web import ImgWeb
from nucleotide_common import Unresolved, now, write_json
from script_config import ArgumentParser, default_value, source_setting


def snapshot(args, db, stage, **extra):
    counts = dict(db.execute('SELECT status,COUNT(*) FROM tasks GROUP BY status'))
    result = dict(updated=now(),stage=stage,requested_proteins=sum(counts.values()),
                  found_proteins=counts.get('cached',0)+counts.get('downloaded',0),
                  full_contigs=db.execute('SELECT COUNT(*) FROM contigs').fetchone()[0],counts=counts,**extra)
    write_json(args.output/'status.json',result)
    print(json.dumps(result),flush=True)
    return result


def seed(args, db, cache):
    if db.execute('SELECT COUNT(*) FROM tasks').fetchone()[0]:
        return
    existing = {(t,g) for t,g in cache.db.execute('SELECT DISTINCT taxon,gene FROM links WHERE release=?',(args.release,))}
    bulk = ProjectCache(args.cache,readonly=True)
    with args.prepared_mapping.open() as handle, db:
        for row in csv.DictReader(handle,delimiter='\t'):
            protein=row[args.protein_column];native=row['img_native_gene'];project=row['img_project']
            taxon=project[4:] if project.startswith('IMG_') and project[4:].isdigit() else None
            status='pending' if taxon or native.isdigit() else 'taxon_required'
            if (taxon,native) in existing:
                status='cached'
                for record in cache.get(args.release,taxon,native):
                    db.execute('INSERT OR IGNORE INTO contigs VALUES (?,?,?)',(taxon,record['nucleotide_id'],len(record['sequence'])))
            elif row['img_status']=='found' and bulk.db.execute(
                'SELECT 1 FROM genes WHERE project_key=? AND gene_id=? LIMIT 1',(project,native)).fetchone():
                status='cached'
                db.execute('INSERT OR IGNORE INTO contigs VALUES (?,?,?)',(taxon,row['img_contig_id'],int(row['img_contig_length'])))
            priority=0 if row.get('sseqid')==protein else 1
            score=float(row.get('bitscore') or 0)
            db.execute('INSERT OR IGNORE INTO tasks VALUES (?,?,?,?,?,?,?,?)',
                       (protein,native,taxon,status,'',priority,score,now()))
    bulk.db.close()


def process(args, db, cache):
    processed=0
    failures=0
    while not args.max_proteins or processed<args.max_proteins:
        size=min(args.batch_size,args.max_proteins-processed) if args.max_proteins else args.batch_size
        projects=[r[0] for r in db.execute("SELECT taxon FROM tasks WHERE status='pending' GROUP BY taxon ORDER BY MIN(priority),MAX(score) DESC,COUNT(*) DESC LIMIT ?",(args.max_projects_per_batch,))]
        present=[p for p in projects if p is not None]
        condition=('taxon IN ('+','.join('?' for _ in present)+')') if present else '0'
        if None in projects:condition+=' OR taxon IS NULL'
        tasks=db.execute("SELECT protein,native,taxon FROM tasks WHERE status='pending' AND ("+condition+") ORDER BY priority,score DESC,protein LIMIT ?",(*present,size)).fetchall()
        if not tasks:
            break
        web=ImgWeb(args.base_url,args.cookie_file,args.timeout,args.max_hops,
                   source_setting('img_scaffold_retrieval.py','queries'),args.request_interval)
        def observe(event):
            with (args.output/'http_events.jsonl').open('a') as handle:
                handle.write(json.dumps(dict(updated=now(),**event))+'\n')
        web.observer=observe
        keys=[(taxon,native) for _,native,taxon in tasks]
        known={};need=[]
        for key in keys:
            records=cache.metadata(args.release,*key)
            if records:
                known[key]=records
            else:
                need.append(key)
        try:
            if need:
                snapshot(args,db,'mapping_gene_batch',batch_proteins=len(tasks),metadata_requests=len(need))
                mappings,missing,added=map_genes(web,need)
                for mapping in mappings:
                    cache.remember_mapping(args.release,mapping)
                cache.db.commit()
                for key in need:
                    known[key]=cache.metadata(args.release,*key)
                # Remove only gene rows newly added by this batch, after the
                # official mapping is durable. Preexisting cart entries survive.
                remove_cart_selections(web,web.settings['gene_cart'],added)
            by_scaffold=defaultdict(list);meta={}
            with db:
                for protein,native,taxon in tasks:
                    records=known.get((taxon,native),[])
                    if not records:
                        db.execute("UPDATE tasks SET status='gene_not_returned_by_current_IMG_cart',detail=?,updated=? WHERE protein=?",
                                   ('Exact requested identifier was not returned by the current Gene Cart metadata table',now(),protein))
                        continue
                    for record in records:
                        key=(record['taxon'],record['scaffold'])
                        by_scaffold[key].append((protein,native,record))
                        meta[key]=record
            if by_scaffold:
                snapshot(args,db,'exporting_scaffold_batch',batch_proteins=len(tasks),batch_scaffolds=len(by_scaffold))
                # A batch can span taxa. Both carts use the exact taxon-qualified
                # identifiers returned by the official metadata table.
                records=export_cart(web,None,list(meta.values()),cleanup=True)
                for record in records:
                    key=(record['taxon'],record['scaffold'])
                    genes={native for _,native,_ in by_scaffold[key]}
                    evidence=dict(record['evidence'],mapping_method='IMG_GeneCart_batch_native_gene_scaffold_columns')
                    cache.put(args.release,record['taxon'],record['scaffold'],record['sequence'],
                              record['length'],genes,record['source'],evidence)
                    db.execute('INSERT OR IGNORE INTO contigs VALUES (?,?,?)',
                               (record['taxon'],record['scaffold'],record['length']))
                with db:
                    for protein,native,taxon in tasks:
                        metadata=known.get((taxon,native),[])
                        if metadata:
                            db.execute("UPDATE tasks SET status='downloaded',detail='',updated=? WHERE protein=?",(now(),protein))
            processed+=len(tasks)
            failures=0
            snapshot(args,db,'batch_complete',batch_processed=len(tasks),processed_this_run=processed)
        except Unresolved as error:
            snapshot(args,db,'waiting_for_access_or_service',reason=error.reason,detail=error.detail)
            if error.reason in ('network_error','service_unavailable') and failures<args.network_retries:
                failures+=1
                time.sleep(args.retry_seconds)
                continue
            return False
    snapshot(args,db,'retrieval_pass_finished')
    return True


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    for name in ('blast','prepared-mapping','cache','catalogue','output','cookie-file'):
        parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--release',required=True)
    parser.add_argument('--protein-column',default=default_value(__file__,'protein_column'))
    for name in ('batch_size','max_proteins','max_hops','max_projects_per_batch','network_retries'):
        parser.add_argument('--'+name.replace('_','-'),type=int,default=default_value(__file__,name))
    for name in ('timeout','request_interval','progress_seconds','retry_seconds'):
        parser.add_argument('--'+name.replace('_','-'),type=float,default=default_value(__file__,name))
    parser.add_argument('--base-url',default=source_setting(__file__,'base_url'))
    parser.add_argument('--resume',action='store_true')
    args=parser.parse_args()
    if args.batch_size<=0 or args.timeout<=0 or args.max_proteins<0:
        parser.error('Invalid batch/limit/timeout')
    args.output.mkdir(parents=True,exist_ok=True)
    identity=dict(input_sha256=digest_file(args.blast),prepared_sha256=digest_file(args.prepared_mapping),
                  release=args.release,cache=str(args.cache.resolve()),protein_column=args.protein_column)
    prepared=json.loads((args.prepared_mapping.parent/'request.json').read_text())
    if prepared['input_sha256']!=identity['input_sha256']:
        raise ValueError('Prepared identifier table belongs to a different original BLAST input')
    manifest=args.output/'request.json'
    with (args.output/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if manifest.exists() and (not args.resume or json.loads(manifest.read_text())!=identity):
            raise ValueError('--resume requires the same request identity')
        write_json(manifest,identity)
        db=sqlite3.connect(args.output/'state.sqlite',timeout=120)
        db.execute('PRAGMA journal_mode=WAL')
        db.execute('CREATE TABLE IF NOT EXISTS tasks(protein TEXT PRIMARY KEY,native TEXT,taxon TEXT,status TEXT,detail TEXT,priority INTEGER,score REAL,updated TEXT)')
        db.execute('CREATE TABLE IF NOT EXISTS contigs(taxon TEXT,scaffold TEXT,length INTEGER,PRIMARY KEY(taxon,scaffold))')
        cache=ScaffoldCache(args.cache)
        try:
            snapshot(args,db,'seeding')
            seed(args,db,cache)
            snapshot(args,db,'seeded')
            complete=process(args,db,cache)
            if complete:
                options=SimpleNamespace(**vars(args))
                for k,v in dict(mode='retrieve',accessions=None,headerless=False,fields=None,project=None,
                    project_column=None,taxon_id=None,taxon_column=None,taxon_map=None,nucleotide_version=None,
                    mapping=None,gff=None,fasta=None,fasta_url=None,source_url=None,offline=True,
                    output=args.output/'export',resume=(args.output/'export/request.json').exists()).items():setattr(options,k,v)
                export_hits(options)
                snapshot(args,db,'finished_with_unresolved' if db.execute("SELECT 1 FROM tasks WHERE status NOT IN ('cached','downloaded') LIMIT 1").fetchone() else 'complete')
        finally:
            cache.db.close();db.close()


if __name__=='__main__':
    main()
