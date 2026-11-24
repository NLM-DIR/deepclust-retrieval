#!/usr/bin/env python3
"""Resolve legacy Metaclust JGI scaffold IDs to their original assembly files."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting, configuration_arguments
import argparse
import csv
import fcntl
import hashlib
import json
from pathlib import Path
from scripts.deepclust.paths import script_path
import re
import sqlite3
import subprocess
import sys
import time
from types import SimpleNamespace
import urllib.parse

import requests

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.manage_img_restoration import authenticate, connection
from scripts.deepclust.providers.metaclust.metaclust_genbank import export_hits
from scripts.deepclust.common.nucleotide_common import Client, Runner, catalogue_record, make_catalogue_index, now, write_json




def parse_id(protein):
    match = re.fullmatch(r'metaclust_all_([A-Za-z0-9_.-]+)_(\d+)\.scaffolds\.fasta_([^/]+)_(\d+)',protein)
    if match:
        return dict(portal=match[1],assembly_number=match[2],contig_id=match[3],gene_number=match[4])
    return None


def report(root, **values):
    row = dict(updated=now(),**values)
    write_json(root/'jgi_status.json',row)
    print(json.dumps(row),flush=True)


def audit(args):
    client = Client(args.cache/'http')
    cache = ProjectCache(args.project_cache)
    groups = {}
    with (args.root/'metaclust/proteins.tsv').open() as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            parsed = parse_id(row['protein_id'])
            if parsed:
                group = groups.setdefault((parsed['portal'],parsed['assembly_number']),[])
                group.append(dict(protein_id=row['protein_id'],**parsed))
    inventory_root = args.cache/'jgi_inventories'
    inventory_root.mkdir(exist_ok=True)
    files = {}
    results = []
    for index,((portal,number),proteins) in enumerate(sorted(groups.items(),key=lambda item:-len(item[1])),1):
        saved = inventory_root/(portal+'_'+number+'.json')
        try:
            if saved.exists():
                record = json.loads(saved.read_text())
            else:
                legacy = 'https://genome.jgi.doe.gov/portal/pages/dynamicOrganismDownload.jsf?'+urllib.parse.urlencode(dict(organism=portal))
                response = client.request(legacy)
                query = urllib.parse.parse_qs(urllib.parse.urlparse(response.url).query).get('q',[''])[0]
                response.close()
                if not re.fullmatch(r'JGI_ID:`\d+`',query):
                    raise ValueError('Legacy portal did not resolve to an exact JGI project ID')
                url = 'https://files.jgi.doe.gov/search/?'+urllib.parse.urlencode(dict(q=query,t='advanced',api_version='2',x=50))
                inventory = client.json(url)
                if inventory.get('next_page'):
                    raise ValueError('Paginated inventory requires refinement')
                expected = number+'.scaffolds.fasta'
                candidates = [(o,f) for o in inventory.get('organisms',[]) for f in o.get('files',[])
                              if f['file_name']==expected]
                if not candidates:
                    # Legacy portal labels can redirect to a different project.
                    # The encoded original assembly filename is stronger evidence.
                    url = 'https://files.jgi.doe.gov/search/?'+urllib.parse.urlencode(dict(q=expected,api_version='2',x=50))
                    inventory = client.json(url)
                    if inventory.get('next_page'):
                        raise ValueError('Original filename search is paginated')
                    candidates = [(o,f) for o in inventory.get('organisms',[]) for f in o.get('files',[])
                                  if f['file_name']==expected]
                if len(candidates)>1 and len({(f['file_size'],f['md5sum']) for _,f in candidates})==1:
                    candidates = sorted(candidates,key=lambda pair:pair[1]['file_status']!='RESTORED')[:1]
                if len(candidates)!=1:
                    raise ValueError('Exact original scaffold FASTA missing or ambiguous: '+expected)
                organism,file = candidates[0]
                record = dict(portal=portal,assembly_number=number,legacy_url=legacy,inventory_url=url,
                              organism_id=organism['id'],top_hit=organism['top_hit']['_id'],file=file,checked=now())
                write_json(saved,record)
            file = record['file']
            project = cache.project('Metaclust_JGI_'+portal,
                                    metadata=dict(source='Metaclust',portal=portal,assembly_number=number))
            entry = files.setdefault(file['_id'],dict(file_id=file['_id'],file_name=file['file_name'],
                file_status=file['file_status'],role='nucleotide',bytes=file['file_size'],md5=file['md5sum'],
                project_key=project,organism_id=record['organism_id'],top_hit=record['top_hit'],proteins=[]))
            entry['proteins'].extend(proteins)
            results.append(dict(portal=portal,assembly_number=number,status='verified_original_file',
                                file_id=file['_id'],proteins=len(proteins)))
        except Exception as error:
            results.append(dict(portal=portal,assembly_number=number,status='unresolved_original_file',
                                proteins=len(proteins),error=repr(error)))
        report(args.root/'metaclust',stage='auditing_original_projects',projects_checked=index,projects_total=len(groups),
               verified_files=len(files),uncompressed_bytes=sum(f['bytes'] for f in files.values()))
    queue = args.root/'metaclust/jgi_queue'
    queue.mkdir(exist_ok=True)
    write_json(queue/'download_plan.json',dict(files=list(files.values()),projects=results,updated=now()))
    write_json(args.root/'metaclust/jgi_audit.complete.json',dict(projects=results,files=list(files.values()),updated=now()))
    report(args.root/'metaclust',stage='audit_complete',projects=len(groups),files=len(files),
           uncompressed_bytes=sum(f['bytes'] for f in files.values()),
           ready_bytes=sum(f['bytes'] for f in files.values() if f['file_status']=='RESTORED'))
    cache.db.close()


def cache_file(args, cache, file):
    deadline = time.monotonic()+args.max_wait_hours*3600
    while True:
        try:
            return cache.fetch(file['project_key'],file['file_id'],
                'https://files-download.jgi.doe.gov/download_files/'+file['file_id']+'/',
                file['file_name'],'nucleotide',file['bytes'],file['md5'],
                auth_headers=authenticate(args.token_file),acquisition_mode=args.acquisition_mode)
        except requests.HTTPError as error:
            if error.response.status_code not in [401,403,429,500,502,503,504]:
                raise
            report(args.root/'metaclust',stage='waiting_for_token_or_service',file=file['file_name'],http=error.response.status_code)
        except (requests.ConnectionError,requests.Timeout):
            report(args.root/'metaclust',stage='waiting_for_network',file=file['file_name'])
        if time.monotonic()>=deadline:
            raise TimeoutError('JGI token/network wait limit exceeded')
        time.sleep(60)


def extract_file(args, file, path, version):
    fasta,index = make_catalogue_index(Client(args.cache),path.as_uri())
    try:
        # Coordinate with the GenBank worker only while publishing task updates.
        with (args.root/'metaclust/worker.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            runner = Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.cache),'metaclust')
            runner.seed()
            for protein in file['proteins']:
                accession = protein['protein_id']
                old = runner.db.execute('SELECT status FROM tasks WHERE protein=?',(accession,)).fetchone()
                if old and old[0]=='downloaded':
                    continue
                try:
                    header,sequence = catalogue_record(fasta,index,protein['contig_id'])
                    record = runner.store(dict(nucleotide_id=file['project_key']+'|'+header.split()[0],
                        header=file['project_key']+'|'+header,sequence=sequence,
                        original_contig_id=protein['contig_id'],source_url='https://files-download.jgi.doe.gov/download_files/'+file['file_id']+'/',
                        evidence='Metaclust_documented_original_JGI_scaffold_header',sequence_kind='full_original_source_scaffold',
                        source_version=version,source_file_id=file['file_id'],source_md5=file['md5']))
                    runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                                      ('downloaded','',json.dumps([record]),accession))
                except Exception as error:
                    runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                                      ('original_scaffold_not_found',repr(error),'[]',accession))
            runner.db.commit()
            runner.export()
            export_hits(runner)
            runner.snapshot(running=False)
            runner.db.close()
    finally:
        index.close()


def retrieve(args):
    queue_root = args.root/'metaclust/jgi_queue'
    # The common restoration manager persists intent/request IDs before POST,
    # polls only registered requests, and reloads the protected credential.
    cmd = [sys.executable,'-u',str(script_path('manage_img_restoration.py')),
           'restore','--root',str(queue_root),'--token-file',str(args.token_file),
           '--watch','--max-wait-hours',str(args.max_wait_hours),'--acquisition-mode',args.acquisition_mode]
    cmd.extend(configuration_arguments(args))
    previous = queue_root/'restoration_worker.launch.json'
    active = False
    if previous.exists():
        old = json.loads(previous.read_text())
        proc = Path('/proc')/str(old['pid'])
        if proc.exists():
            active = (proc/'cmdline').read_bytes().split(b'\0')[:-1]==[x.encode() for x in old['command']]
    if not active:
        with (queue_root/'restoration_worker.log').open('ab') as log:
            process = subprocess.Popen(cmd,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        write_json(previous,dict(pid=process.pid,command=cmd))
    queue = connection(queue_root)
    cache = ProjectCache(args.project_cache)
    deadline = time.monotonic()+args.max_wait_hours*3600
    while time.monotonic()<deadline:
        for identifier,metadata,state,version in queue.execute("SELECT file_id,metadata,state,version FROM files WHERE state IN ('ready','cached')").fetchall():
            file = json.loads(metadata)
            done_dir = args.root/'metaclust/jgi_extracted'
            done_dir.mkdir(exist_ok=True)
            done = done_dir/(identifier+'.extracted.json')
            # The same cached source can serve multiple future hit files.
            request_key = hashlib.sha256(json.dumps(file['proteins'],sort_keys=True).encode()).hexdigest()
            if done.exists() and json.loads(done.read_text()).get('request_key')==request_key:
                continue
            try:
                report(args.root/'metaclust',stage='downloading_original_scaffolds',file=file['file_name'],bytes=file['bytes'])
                version,path,reused = cache_file(args,cache,file)
                queue.execute("UPDATE files SET state='cached',version=?,updated=? WHERE file_id=?",(version,time.time(),identifier))
                queue.commit()
                extract_file(args,file,path,version)
                write_json(done,dict(request_key=request_key,source_version=version,updated=now()))
                time.sleep(30)
            except Exception as error:
                queue.execute("UPDATE files SET state='download_error',error=?,updated=? WHERE file_id=?",(repr(error),time.time(),identifier))
                queue.commit()
        counts = dict(queue.execute('SELECT state,COUNT(*) FROM files GROUP BY state'))
        report(args.root/'metaclust',stage='waiting_for_restoration',files=counts)
        if counts and not any(counts.get(x,0) for x in ['ready','awaiting_restoration']):
            report(args.root/'metaclust',stage='source_pass_finished',files=counts)
            return
        time.sleep(60)


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--project-cache',type=Path,required=True)
    parser.add_argument('--token-file',type=Path,required=True)
    parser.add_argument('--max-wait-hours',type=float,default=default_value(__file__, 'max_wait_hours'))
    parser.add_argument('--audit-only',action='store_true')
    parser.add_argument('--acquisition-mode',choices=['scaffold_only','whole_project'],
                        default=default_value(__file__, 'acquisition_mode'))
    args = parser.parse_args()
    if not args.audit_only and args.acquisition_mode!='whole_project':
        parser.error('Whole-project JGI assembly downloads are disabled in scaffold_only mode; use selected scaffold retrieval')
    args.cache.mkdir(parents=True,exist_ok=True)
    with (args.cache/'jgi_pipeline.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        audit(args)
        if not args.audit_only:
            retrieve(args)


if __name__ == '__main__':
    main()
