#!/usr/bin/env python3
"""Prepare a permanent MGV catalogue and retrieve full viral records by protein ID."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import time

csv.field_size_limit(2**30)

from scripts.deepclust.providers.img.img_project_cache import ProjectCache,digest_file
from scripts.deepclust.common.nucleotide_common import MGV_BASE,make_catalogue_index,Client,catalogue_record,now,write_json


RELEASE=source_setting(__file__, 'RELEASE')
FILES=source_setting(__file__, 'FILES')


def report(root,**values):
    row=dict(updated=now(),**values);write_json(root/'status.json',row);print(json.dumps(row),flush=True)


def adopt(cache,project,source,url,name,index=None):
    """Keep an independent hard link to already downloaded, verified-source bytes."""
    source=Path(source);size=source.stat().st_size;sha=digest_file(source)
    target=cache.root/'objects'/sha
    if not target.exists():
        try:os.link(source,target)
        except OSError:
            temp=Path(str(target)+'.partial');shutil.copyfile(source,temp)
            if digest_file(temp)!=sha:raise ValueError('Local catalogue adoption checksum mismatch')
            temp.replace(target)
    elif digest_file(target)!=sha:raise ValueError('Existing catalogue object is corrupt')
    version=hashlib.sha256((url+'::'+str(size)).encode()).hexdigest()
    cache.db.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',
                     (project,version,url,name,'nucleotide',size,None,sha,str(target),'complete',url,time.time()))
    cache.db.commit();cache.link(project,version,target,name,'nucleotide');cache.verified.add(version)
    if index:
        destination=Path(str(target)+'.index.sqlite')
        if not destination.exists():
            try:os.link(index,destination)
            except OSError:shutil.copyfile(index,destination)
    return version,target


def build_database(root,paths):
    final=root/'catalogue.sqlite';partial=Path(str(final)+'.partial')
    identity={name:dict(path=str(path),sha256=digest_file(path)) for name,path in paths.items()}
    if final.exists():
        with sqlite3.connect(final.as_uri()+'?mode=ro',uri=True) as db:
            old=json.loads(db.execute("SELECT value FROM receipt WHERE key='source'").fetchone()[0])
            if old!=identity:raise ValueError('MGV metadata version changed')
            return db.execute('SELECT COUNT(*) FROM proteins').fetchone()[0]
    if partial.exists():partial.unlink()
    db=sqlite3.connect(partial);db.execute('PRAGMA journal_mode=OFF');db.execute('PRAGMA synchronous=OFF')
    db.execute('PRAGMA cache_size=-1048576')
    db.execute('CREATE TABLE proteins(protein_id TEXT PRIMARY KEY,pc_id TEXT) WITHOUT ROWID')
    db.execute('CREATE TABLE metadata(kind TEXT,contig_id TEXT,payload TEXT,PRIMARY KEY(kind,contig_id)) WITHOUT ROWID')
    db.execute('CREATE TABLE receipt(key TEXT PRIMARY KEY,value TEXT)')
    number=0;batch=[];last=time.monotonic()
    with paths['mgv_pc_info.tsv'].open() as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            for protein in row['gene_ids'].split(','):
                if not re.fullmatch(r'MGV-GENOME-\d+_\d+',protein):raise ValueError('Unexpected MGV protein identifier: '+protein)
                batch.append((protein,row['pc_id']))
                if len(batch)>=50000:
                    db.executemany('INSERT INTO proteins VALUES (?,?)',batch);number+=len(batch);batch=[]
                    if time.monotonic()-last>=60:
                        report(root,stage='indexing_proteins',proteins=number);last=time.monotonic()
    if batch:db.executemany('INSERT INTO proteins VALUES (?,?)',batch);number+=len(batch)
    for name in ['mgv_contig_info.tsv','mgv_sample_info.tsv','mgv_host_assignments.tsv']:
        kind=name.removesuffix('.tsv').removeprefix('mgv_')
        with paths[name].open() as handle:
            for row in csv.DictReader(handle,delimiter='\t'):
                db.execute('INSERT INTO metadata VALUES (?,?,?)',(kind,row['contig_id'],json.dumps(row)))
    db.execute("INSERT INTO receipt VALUES ('source',?)",(json.dumps(identity),));db.commit();db.close()
    with partial.open('rb') as handle:os.fsync(handle.fileno())
    partial.replace(final);return number


def prepare(args):
    args.cache.mkdir(parents=True,exist_ok=True)
    cache=ProjectCache(args.cache);project=cache.project(RELEASE,metadata=dict(release=RELEASE,source_url=MGV_BASE))
    catalogue=args.cache/'catalogue';catalogue.mkdir(exist_ok=True);paths={}
    for name,size in FILES.items():
        report(args.cache,stage='downloading_metadata',file=name,expected_bytes=size)
        version,path,reused=cache.fetch(project,MGV_BASE+name,MGV_BASE+name,name,'metadata',size)
        link=catalogue/name
        if not link.exists():link.symlink_to(path)
        paths[name]=path
    url=MGV_BASE+'mgv_contigs.fna';report(args.cache,stage='preparing_nucleotide_catalogue')
    if args.adopt_fasta:
        version,fasta=adopt(cache,project,args.adopt_fasta,url,'mgv_contigs.fna',args.adopt_index)
    else:version,fasta,_=cache.fetch(project,url,url,'mgv_contigs.fna','nucleotide',source_setting(__file__,'NUCLEOTIDE_BYTES'))
    fasta,index=make_catalogue_index(Client(args.cache),fasta.as_uri())
    genomes=index.execute('SELECT COUNT(*) FROM records').fetchone()[0];index.close()
    if genomes!=source_setting(__file__,'VIRAL_RECORDS'):raise ValueError('MGV nucleotide catalogue record count mismatch')
    proteins=build_database(args.cache,paths)
    if proteins!=source_setting(__file__,'PROTEIN_RECORDS'):raise ValueError('MGV protein catalogue record count mismatch')
    result=dict(release=RELEASE,source_url=MGV_BASE,fasta=str(fasta),index=str(fasta)+'.index.sqlite',
                database=str(args.cache/'catalogue.sqlite'),nucleotide_version=version,
                nucleotide_sha256=digest_file(fasta),proteins=proteins,viral_records=genomes,completed=now())
    write_json(args.cache/'ready.json',result);report(args.cache,stage='ready',**result);cache.db.close()


def extract(args):
    from scripts.deepclust.providers.img.img_cached_contigs import input_rows
    ready=json.loads((args.cache/'ready.json').read_text())
    if args.output.exists() and any(args.output.iterdir()):raise FileExistsError('Choose an empty output directory')
    args.output.mkdir(parents=True,exist_ok=True)
    db=sqlite3.connect(Path(ready['database']).as_uri()+'?mode=ro',uri=True)
    index=sqlite3.connect(Path(ready['index']).as_uri()+'?mode=ro',uri=True)
    fields,column,rows=input_rows(args)
    extra=['mgv_status','mgv_contig_id','mgv_record_id','mgv_length','mgv_sha256','mgv_prophage','mgv_sequence_kind','mgv_release']
    if set(fields)&set(extra):raise ValueError('Input columns conflict with MGV output columns')
    seen=set();found=set();written={};memo={};input_count=0
    with (args.output/'full_viral_records.fna').open('w') as fasta,(args.output/'protein_to_contig.tsv').open('w') as output:
        writer=csv.DictWriter(output,fieldnames=fields+extra,delimiter='\t',lineterminator='\n');writer.writeheader()
        for original in rows:
            input_count+=1;protein=original[column];seen.add(protein)
            if protein not in memo:
                row=dict(mgv_status='protein_not_in_release',mgv_release=RELEASE)
                if db.execute('SELECT 1 FROM proteins WHERE protein_id=?',(protein,)).fetchone():
                    contig=protein.rsplit('_',1)[0]
                    item=db.execute("SELECT payload FROM metadata WHERE kind='contig_info' AND contig_id=?",(contig,)).fetchone()
                    info=json.loads(item[0])
                    if args.require_original_scaffold and info['prophage'].lower()=='yes':
                        row.update(mgv_status='original_host_scaffold_not_in_catalogue',mgv_contig_id=contig,mgv_prophage=info['prophage'])
                    else:
                        header,sequence=catalogue_record(Path(ready['fasta']),index,contig)
                        if len(sequence)!=int(info['length']):raise ValueError('MGV catalogue length differs from metadata')
                        sha=hashlib.sha256(sequence.upper().encode()).hexdigest();record_id=RELEASE+'|'+contig
                        if contig not in written:
                            fasta.write('>'+record_id+' original_header='+header+'\n')
                            for offset in range(0,len(sequence),80):fasta.write(sequence[offset:offset+80]+'\n')
                            written[contig]=sha
                        row.update(mgv_status='found',mgv_contig_id=contig,mgv_record_id=record_id,mgv_length=len(sequence),
                                   mgv_sha256=sha,mgv_prophage=info['prophage'],mgv_sequence_kind='full_catalogue_viral_record')
                        found.add(protein)
                memo[protein]=row
            writer.writerow(dict(original,**memo[protein]))
    db.close();index.close()
    result=dict(release=RELEASE,input_rows=input_count,requested_proteins=len(seen),found_proteins=len(found),
                not_found_proteins=len(seen)-len(found),viral_records=len(written),cache_only=True,
                status='complete' if seen==found else 'finished_with_unresolved')
    write_json(args.output/'summary.json',result);print(json.dumps(result,indent=2),flush=True)


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('prepare');p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--adopt-fasta',type=Path);p.add_argument('--adopt-index',type=Path)
    p=sub.add_parser('extract');p.add_argument('--cache',type=Path,required=True)
    g=p.add_mutually_exclusive_group(required=True);g.add_argument('--accessions',type=Path);g.add_argument('--blast',type=Path)
    p.add_argument('--protein-column',default=default_value(__file__, 'protein_column'));p.add_argument('--headerless',action='store_true');p.add_argument('--fields')
    p.add_argument('--output',type=Path,required=True);p.add_argument('--require-original-scaffold',action='store_true')
    args=parser.parse_args()
    if args.command=='prepare':
        import fcntl
        args.cache.mkdir(parents=True,exist_ok=True)
        with (args.cache/'prepare.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            try:prepare(args)
            except Exception as error:
                report(args.cache,stage='error',error=repr(error));raise
    else:extract(args)


if __name__=='__main__':main()
