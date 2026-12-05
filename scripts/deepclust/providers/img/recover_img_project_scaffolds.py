#!/usr/bin/env python3
"""Recover explicit IMG scaffolds from checksum-pinned original project FASTAs."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import json
from pathlib import Path
import time
import requests

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.common.fasta_storage import open_source
from scripts.deepclust.providers.img.img_contig_cache import ContigCache
from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb, Page
from scripts.deepclust.providers.img.img_request_retry import configure
from scripts.deepclust.providers.img.manage_img_restoration import authenticate
from scripts.deepclust.common.nucleotide_common import now, write_json, validate_nucleotide


def metadata(web, entry, directory):
    identity=json.dumps([entry['taxon'],entry['scaffold']],separators=(',',':'))
    path=directory/(hashlib.sha256(identity.encode()).hexdigest()+'.json')
    if path.exists():
        record=json.loads(path.read_text())
        if (record['taxon'],record['scaffold'],record['length'])!=(entry['taxon'],entry['scaffold'],entry['length']):
            raise ValueError('Conflicting permanent scaffold metadata')
        return record
    body,url=web.request('get',entry['detail_url']);values={}
    for row in Page(body).rows:
        if len(row['cells'])==2 and row['cells'][0] in ('Scaffold ID','Original Scaffold ID','Sequence Length (bp)'):
            label,value=row['cells']
            if label in values and values[label]!=value:raise ValueError('Ambiguous scaffold detail field')
            values[label]=value
    if values.get('Scaffold ID')!=entry['scaffold'] or int(values.get('Sequence Length (bp)','0').replace(',',''))!=entry['length']:
        raise ValueError('Scaffold detail identity/length mismatch')
    original=values.get('Original Scaffold ID','')
    if not original or any(c.isspace() for c in original):raise ValueError('Missing or ambiguous official original scaffold ID')
    record=dict(taxon=entry['taxon'],scaffold=entry['scaffold'],length=entry['length'],original_id=original,source=url,checked=now())
    write_json(path,record);return record


def acquire(project,cfg):
    cache=ProjectCache(Path(cfg['cache']))
    try:
        f=project['file']
        for attempt,delay in enumerate((0,*cfg['retry_delays_seconds'])):
            if delay:time.sleep(delay)
            try:
                version,path,reused=cache.fetch(project['project_key'],f['file_id'],
                    cfg['download_base_url']+f['file_id']+'/',f['file_name'],'nucleotide',f['bytes'],f['md5'],
                    auth_headers=authenticate(Path(cfg['token_file'])),acquisition_mode='whole_project',jgi_context=f)
                return dict(taxon=project['taxon'],project_key=project['project_key'],file_id=f['file_id'],file_name=f['file_name'],version=version,path=str(path),reused=reused,bytes=f['bytes'],md5=f['md5'],verified=now())
            except requests.RequestException as error:
                status=getattr(getattr(error,'response',None),'status_code',None)
                if status in (401,403) or attempt==len(cfg['retry_delays_seconds']):raise
    finally:cache.db.close()


def extract(source, entries):
    """Scan only; retain/index no unrelated scaffold or gene records."""
    aliases={}
    for e in entries:
        for alias in {e['scaffold'],e['original_id']}:
            if alias in aliases and aliases[alias]['scaffold']!=e['scaffold']:raise ValueError('Ambiguous original scaffold alias')
            aliases[alias]=e
    found={};selected=None;parts=[];offset=0;header=None
    def finish(end):
        if selected is None:return
        seq=b''.join(parts).decode('ascii').upper();validate_nucleotide(seq)
        if len(seq)!=selected['length']:raise ValueError('Source record differs from official full scaffold length')
        key=selected['scaffold']
        if key in found:raise ValueError('Duplicate matching source record')
        found[key]=dict(sequence=seq,source_header=header,offset=offset,record_bytes=end-offset,metadata=selected)
    with open_source(source) as f:
        position=0
        for line in f:
            end=position+len(line)
            if line.startswith(b'>'):
                finish(position);header=line[1:].strip().decode('utf-8');token=header.split()[0]
                selected=aliases.get(token);parts=[];offset=position
            elif selected is not None:parts.append(line.strip())
            position=end
        finish(position)
    return found


def run(cfg):
    out=Path(cfg['output']);out.mkdir(parents=True,exist_ok=True)
    with (out/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        state=dict(started=now(),projects=len(cfg['projects']),requested_scaffolds=len(cfg['entries']),downloaded_projects=0,recovered_scaffolds=0)
        def report(stage,**values):
            state.update(stage=stage,updated=now(),**values);write_json(out/'status.json',state);print(json.dumps(state),flush=True)
        request=dict(config=cfg,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        if (out/'request.json').exists():
            previous=json.loads((out/'request.json').read_text())
            if previous['config']!=cfg:raise ValueError('Recovery input/source configuration changed')
            with (out/'resume_requests.jsonl').open('a') as f:f.write(json.dumps(dict(request,resumed=now()))+'\n')
        else:write_json(out/'request.json',request)
        settings=json.loads(Path(cfg['web']['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
        w=cfg['web'];web=configure(ImgWeb(w['base_url'],Path(w['cookie_file']),tuple(w['timeout']),w['max_hops'],settings,w['request_interval']),w)
        directory=Path(cfg['metadata_cache']);directory.mkdir(parents=True,exist_ok=True)
        pool=ThreadPoolExecutor(max_workers=cfg['download_workers']);futures=[pool.submit(acquire,p,cfg) for p in cfg['projects']]
        shared=None;cache=None
        try:
            report('downloading_projects_and_resolving_original_ids')
            mapped=[]
            for entry in cfg['entries']:
                mapped.append(metadata(web,entry,directory));report('downloading_projects_and_resolving_original_ids',mapped_original_ids=len(mapped))
            write_json(out/'official_scaffold_aliases.json',mapped)
            shared=ContigCache(cfg['sequence_database'],cfg['sequence_objects'],cfg['cache_timeout_seconds']);cache=ProjectCache(Path(cfg['cache']));records=[];sources=[]
            for future in futures:
                source=future.result();sources.append(source);write_json(out/'verified_sources.json',sources);report('extracting_requested_scaffolds',current_taxon=source['taxon'],downloaded_projects=len(sources))
                wanted=[e for e in mapped if e['taxon']==source['taxon']];found=extract(source['path'],wanted)
                for scaffold,r in found.items():
                    e=r['metadata'];source_url=cfg['download_base_url']+source['file_id']+'/'
                    object_sha=shared.put(e['taxon'],scaffold,e['length'],r['sequence'],source_url+'#'+r['source_header'].split()[0])
                    cache.db.execute('INSERT OR REPLACE INTO sequences VALUES (?,?,?,?,?,?)',(source['project_key'],source['version'],r['source_header'].split()[0],r['offset'],r['record_bytes'],e['length']))
                    records.append(dict(taxon=e['taxon'],scaffold=scaffold,length=e['length'],original_id=e['original_id'],source_header=r['source_header'],source_file_id=source['file_id'],source_version=source['version'],sequence_sha256=hashlib.sha256(r['sequence'].encode()).hexdigest(),object_sha256=object_sha,metadata_source=e['source']))
                cache.db.commit();write_json(out/'recovered_scaffolds.json',records);report('project_checked',recovered_scaffolds=len(records),current_taxon=source['taxon'])
            with (out/'recovered_full_scaffolds.fna').open('w') as f:
                for e in records:
                    seq=shared.get(e['taxon'],e['scaffold'],e['length']);f.write('>'+e['taxon']+'|'+e['scaffold']+'\n')
                    for pos in range(0,len(seq),80):f.write(seq[pos:pos+80]+'\n')
            done={(e['taxon'],e['scaffold']) for e in records};missing=[dict(e,reason='Neither exact canonical nor official original ID found in verified source FASTA') for e in mapped if (e['taxon'],e['scaffold']) not in done]
            write_json(out/'unresolved_scaffolds.json',missing);write_json(out/'completion.json',dict(completed=now(),requested_scaffolds=len(mapped),recovered_scaffolds=len(records),unresolved_scaffolds=len(missing),verified_sources=sources,all_requested_scaffolds_accounted_for=len(records)+len(missing)==len(mapped)))
            report('complete' if not missing else 'finished_with_unresolved',unresolved_scaffolds=len(missing))
        except Exception as error:
            report('stopped_on_problem',failure=type(error).__name__,http_status=getattr(getattr(error,'response',None),'status_code',None));raise
        finally:
            web.session.close();pool.shutdown(wait=True,cancel_futures=True)
            if shared:shared.close()
            if cache:cache.db.close()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();run(json.loads(a.config.read_text()))
