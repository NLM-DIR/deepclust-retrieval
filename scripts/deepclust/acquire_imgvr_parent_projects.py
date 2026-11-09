#!/usr/bin/env python3
"""Acquire complete IMG projects for explicit IMG/VR parent-scaffold mappings."""
import argparse
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import time
from types import SimpleNamespace

import requests

from img_project_cache import ProjectCache
from img_cached_contigs import run as extract_cached
from manage_img_restoration import authenticate, connection, restore
from nucleotide_common import now, write_json


def select_files(data, project, taxon):
    """Accept exact project/taxon inventory and a complete bundle or GFF/FNA pair."""
    if data.get('next_page'):raise ValueError('Incomplete paginated inventory')
    candidates=[]
    for org in data.get('organisms',[]):
        if org.get('file_total',len(org.get('files',[])))>len(org.get('files',[])):raise ValueError('Truncated organism inventory')
        for f in org.get('files',[]):
            img=f.get('metadata',{}).get('img',{})
            gold={str(img[k]) for k in ['analysis_project_id','gold_analysis_project_id','gold_id'] if img.get(k) is not None and str(img[k]).startswith('Ga')}
            if gold!={project}:continue
            if img.get('taxon_oid') is not None and str(img['taxon_oid'])!=taxon:continue
            name=f['file_name'].lower()
            role=('bundle' if img.get('file_type')=='download_bundle' or name==taxon+'.tar.gz' else
                  'gff' if name.endswith(('.gff','.gff.gz')) and 'unassembled' not in name else
                  'nucleotide' if (name.endswith(('.fna','.fna.gz')) or name=='final.contigs.fasta') and not any(x in name for x in ['genes.','cds.','unassembled']) else None)
            if role:
                if not f.get('md5sum') or not f.get('file_size'):raise ValueError('Source size/checksum missing')
                candidates.append(dict(file_id=f['_id'],file_name=f['file_name'],role=role,bytes=int(f['file_size']),md5=f['md5sum'],file_status=f['file_status'],project_key='IMG_'+taxon,projects=[project],organism_id=org['id'],top_hit=org['top_hit']['_id']))
    choose=lambda fs:min(fs,key=lambda f:(f['file_status']!='RESTORED',not ('.assembled.' in f['file_name'] or f['file_name'].endswith('_functional_annotation.gff')),f['bytes'],f['file_id']))
    bundles=[f for f in candidates if f['role']=='bundle'];pairs={r:[f for f in candidates if f['role']==r] for r in ['gff','nucleotide']}
    if any(f['file_status']=='RESTORED' for f in bundles):return [choose(bundles)]
    if all(pairs.values()) and all(any(f['file_status']=='RESTORED' for f in group) for group in pairs.values()):return [choose(pairs[r]) for r in pairs]
    if bundles:return [choose(bundles)]
    if all(pairs.values()):return [choose(pairs[r]) for r in pairs]
    raise ValueError('No exact complete annotation/assembly inventory')


def target_rows(path, classes):
    with path.open() as f:
        reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames
        selected=[r for r in reader if r['imgvr_identifier_class'] in classes and r['imgvr_sequence_kind']=='proviral_region' and r['imgvr_exported']=='1']
    targets={}
    for r in selected:
        project=r['imgvr_native_gene'].split('_',1)[0];taxon=r['imgvr_taxon']
        if not project.startswith('Ga') or not project[2:].isdigit() or not taxon.isdigit():raise ValueError('Unverified project/taxon identity')
        item=targets.setdefault(project,dict(taxon=taxon,proteins=set()))
        if item['taxon']!=taxon:raise ValueError('Ambiguous project taxon')
        item['proteins'].add(r['member_id'])
    return fields,selected,targets


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True);a=parser.parse_args();cfg=json.loads(a.config.read_text())
    work=Path(cfg['workdir']);work.mkdir(parents=True,exist_ok=True);cache_root=Path(cfg['cache']);token=Path(cfg['token_file'])
    lock=(work/'worker.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    try:
        identity=dict(config=cfg,input_sha256=hashlib.sha256(Path(cfg['input']).read_bytes()).hexdigest())
        if (work/'request.json').exists() and json.loads((work/'request.json').read_text())!=identity:raise ValueError('Job identity changed')
        write_json(work/'request.json',identity)
        fields,rows,targets=target_rows(Path(cfg['input']),set(cfg['identifier_classes']));hits=work/'exact_parent_hits.tsv'
        with hits.open('w') as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
        state=dict(started=now(),projects_requested=len(targets),proteins_requested=len({r['member_id'] for r in rows}),scaffolds_requested=len({(r['imgvr_taxon'],r['imgvr_original_scaffold']) for r in rows}),projects={})
        def report(stage):
            state.update(stage=stage,updated=now());write_json(work/'status.json',state);print(json.dumps(state),flush=True)
        cache=ProjectCache(cache_root);queue=connection(work);deadline=time.monotonic()+cfg['max_wait_hours']*3600
        def is_indexed(project):
            return bool(cache.db.execute("SELECT 1 FROM aliases a JOIN indexes i ON i.project_key=a.project_key JOIN files f ON f.version_key=i.nucleotide_version WHERE a.alias=? AND i.status='complete' AND f.state='complete' AND f.role='nucleotide' LIMIT 1",(project,)).fetchone())
        # Discover every target before waiting for restoration or transferring files.
        all_files={}
        for project,target in sorted(targets.items()):
            status=state['projects'].setdefault(project,dict(taxon=target['taxon'],proteins=len(target['proteins'])))
            if is_indexed(project):status['state']='already_indexed';continue
            path=work/(project+'.inventory.json');error=None
            for attempt in range(cfg['inventory_attempts']):
                try:
                    selected=None
                    if path.exists():
                        try:selected=select_files(json.loads(path.read_text()),project,target['taxon'])
                        except (ValueError,KeyError):pass
                    if selected is None:
                        response=requests.get(cfg['inventory_url'],params={'img_taxon_oid':target['taxon']},timeout=tuple(cfg['inventory_timeout']));response.raise_for_status();data=response.json()
                        selected=select_files(data,project,target['taxon']);write_json(path,data)
                    status.update(state='planned',files=selected,source_bytes=sum(x['bytes'] for x in selected));all_files.update((x['file_id'],x) for x in selected);error=None;break
                except (requests.RequestException,ValueError,KeyError) as e:
                    error=type(e).__name__+': '+str(e)
                    if attempt+1<cfg['inventory_attempts']:time.sleep(cfg['inventory_retry_seconds'])
            if error:status.update(state='inventory_unresolved',error=error)
            report('discovering_all_projects')
        files=list(all_files.values());write_json(work/'download_plan.json',dict(created=now(),files=files))
        for f in files:
            queue.execute('INSERT OR IGNORE INTO files VALUES (?,?,?,?,?,?)',(f['file_id'],json.dumps(f),'ready' if f['file_status']=='RESTORED' else 'awaiting_restoration','','',time.time()))
        queue.commit();state.update(selected_files=len(files),source_bytes=sum(f['bytes'] for f in files));report('queue_prepared')
        def extract():
            result=extract_cached(SimpleNamespace(blast=hits,accessions=None,protein_column='member_id',cache=cache_root,output=work/'host_scaffolds',headerless=False,fields=None,project=None,project_column='imgvr_taxon',nucleotide_version=None,verify_objects=False,resume=True))
            expected={(r['member_id'],r['imgvr_taxon'],r['imgvr_original_scaffold']) for r in rows};found=set()
            with (work/'host_scaffolds/protein_to_contig.tsv').open() as f:
                for r in csv.DictReader(f,delimiter='\t'):
                    if r['img_status']=='found' and (r['member_id'],r['imgvr_taxon'],r['img_contig_id']) in expected:found.add(r['member_id'])
            state['parent_extraction']=dict(exact_original_scaffold_proteins=len(found),requested_proteins=state['proteins_requested'],cache_gene_resolved_proteins=result['found_proteins'],scope='Exact original scaffold ID and taxon required; no AA/translation comparison')
        indexed_before={p for p in targets if is_indexed(p)};blocked_token=None
        while time.monotonic()<deadline:
            attempted_token=hashlib.sha256(token.read_bytes()).digest()
            if attempted_token==blocked_token:
                report('authentication_required');time.sleep(cfg['poll_seconds']);continue
            auth_failed=False;state.pop('authentication_error',None)
            try:
                auth=authenticate(token)
                session=requests.Session();session.headers.update(auth)
                restore(SimpleNamespace(root=work,token_file=token,watch=False,poll_seconds=cfg['poll_seconds'],max_wait_hours=cfg['max_wait_hours']),queue,session)
            except PermissionError as error:
                auth_failed=True;state['authentication_error']=str(error);report('authentication_required')
            except (requests.RequestException,RuntimeError) as error:
                state['restoration_error']=str(error);report('restoration_retry')
            for f in files:
                q=queue.execute('select state,updated from files where file_id=?',(f['file_id'],)).fetchone()
                if q[0] not in ['ready','retry_wait'] or q[0]=='retry_wait' and q[1]>time.time()-cfg['retry_seconds']:continue
                project=f['projects'][0];state['projects'][project]['state']='downloading';report('acquiring_ready_projects')
                try:
                    key=cache.project(project,targets[project]['taxon'])
                    version,path,reused=cache.fetch(key,f['file_id'],cfg['download_base_url']+f['file_id']+'/',f['file_name'],f['role'],f['bytes'],f['md5'],auth_headers=authenticate(token),acquisition_mode='whole_project',jgi_context=f)
                    queue.execute("update files set state='cached',version=?,error='',updated=? where file_id=?",(version,time.time(),f['file_id']));queue.commit()
                except requests.HTTPError as error:
                    code=error.response.status_code
                    if code in [401,403]:
                        auth_failed=True;state['projects'][project]['state']='authentication_required';state['authentication_error']='JGI file download rejected (HTTP '+str(code)+')';report('authentication_required');break
                    queue.execute("update files set state='retry_wait',error=?,updated=? where file_id=?",('HTTP '+str(code),time.time(),f['file_id']));queue.commit()
                except Exception as error:
                    queue.execute("update files set state='retry_wait',error=?,updated=? where file_id=?",(type(error).__name__+': '+str(error),time.time(),f['file_id']));queue.commit()
            for project,target in targets.items():
                entry=state['projects'][project]
                if entry['state'] in ['indexed','already_indexed','inventory_unresolved']:continue
                selected=entry.get('files',[]);saved=[queue.execute('select state,version from files where file_id=?',(f['file_id'],)).fetchone() for f in selected]
                if not selected or not all(q[0]=='cached' for q in saved):continue
                try:
                    key=cache.project(project,target['taxon']);versions={f['role']:q[1] for f,q in zip(selected,saved)};entry['state']='indexing';report('indexing')
                    if 'bundle' in versions:cache.unpack_bundle(key,versions['bundle'])
                    else:cache.index_project(key,versions['gff'],versions['nucleotide'])
                    if not is_indexed(project):raise ValueError('Full-project index validation failed')
                    entry['state']='indexed'
                except Exception as error:entry.update(state='index_error',error=type(error).__name__+': '+str(error))
            indexed={p for p in targets if is_indexed(p)}
            if indexed!=indexed_before:extract();indexed_before=indexed
            state['queue_files']=dict(queue.execute('select state,count(*) from files group by state'));state['indexed_projects']=len(indexed)
            remaining=queue.execute("select count(*) from files where state!='cached'").fetchone()[0]
            if not remaining:
                extract();report('complete' if len(indexed)==len(targets) else 'finished_with_unresolved');return
            if auth_failed:blocked_token=attempted_token
            report('authentication_required' if auth_failed else 'waiting_for_restoration_or_retries');time.sleep(cfg['poll_seconds'])
        report('waiting_timeout')
    finally:
        if 'queue' in locals():queue.close()
        if 'cache' in locals():cache.db.close()
        lock.close()

if __name__=='__main__':main()
