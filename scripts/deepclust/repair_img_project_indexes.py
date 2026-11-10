#!/usr/bin/env python3
"""Acquire an explicit compatible IMG repair plan, index it, and re-export hits."""
import fcntl
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

from img_project_cache import ProjectCache
from img_cached_contigs import run as extract
from manage_img_restoration import authenticate
from nucleotide_common import now, write_json
from script_config import ArgumentParser


def main():
    p=ArgumentParser(source_id=__file__,description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args()
    cfg=json.loads(a.config.read_text());work=Path(cfg['workdir']);work.mkdir(parents=True,exist_ok=True)
    with (work/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        identity=dict(config=cfg,plan_sha256=hashlib.sha256(Path(cfg['plan']).read_bytes()).hexdigest(),input_sha256=hashlib.sha256(Path(cfg['input']).read_bytes()).hexdigest())
        if (work/'request.json').exists() and json.loads((work/'request.json').read_text())!=identity:raise ValueError('Repair job identity changed')
        write_json(work/'request.json',identity)
        plan=json.loads(Path(cfg['plan']).read_text());state=dict(started=now(),projects={item['project']:dict(state='queued',files=[f['file_name'] for f in item['files']]) for item in plan},stage='acquiring')
        def report():
            state['updated']=now();write_json(work/'status.json',state);print(json.dumps(state),flush=True)
        def acquire(item):
            cache=None
            try:
                cache=ProjectCache(Path(cfg['cache']))
                key=cache.project(item['project'],item['taxon']);versions={}
                for f in item['files']:
                    if f['file_status']!='RESTORED':
                        return dict(state='restoration_required',files=item['files'])
                    # fetch() verifies and reuses identical cached source versions.
                    v,_,_=cache.fetch(key,f['file_id'],cfg['download_base_url']+f['file_id']+'/',f['file_name'],f['role'],f['bytes'],f['md5'],auth_headers=authenticate(Path(cfg['token_file'])),acquisition_mode='whole_project',jgi_context=f)
                    versions[f['role']]=v
                return dict(state='acquired',project_key=key,versions=versions)
            except Exception as e:
                return dict(state='acquisition_error',error=type(e).__name__+': '+str(e))
            finally:
                if cache is not None:cache.db.close()
        report()
        with ThreadPoolExecutor(max_workers=cfg['download_workers']) as pool:
            futures={pool.submit(acquire,item):item for item in plan}
            for future in as_completed(futures):
                item=futures[future];state['projects'][item['project']]=future.result();report()
        state['stage']='indexing';report();cache=ProjectCache(Path(cfg['cache']))
        try:
            for project,entry in state['projects'].items():
                if entry['state']!='acquired':continue
                try:
                    versions=entry['versions'];key=entry['project_key']
                    if 'bundle' in versions:cache.unpack_bundle(key,versions['bundle'])
                    else:cache.index_project(key,versions['gff'],versions['nucleotide'])
                    if not cache.has_compatible_index(project):raise ValueError('No compatible index after repair')
                    entry['state']='indexed'
                except Exception as e:entry.update(state='index_error',error=type(e).__name__+': '+str(e))
                report()
        finally:cache.db.close()
        state['stage']='exporting';report()
        state['extraction']=extract(SimpleNamespace(blast=Path(cfg['input']),accessions=None,protein_column=cfg['protein_column'],cache=Path(cfg['cache']),output=work/'retrieved',headerless=False,fields=None,project=None,project_column=None,nucleotide_version=None,verify_objects=False,resume=True))
        state['stage']='complete' if all(e['state']=='indexed' for e in state['projects'].values()) else 'finished_with_unresolved';report()

if __name__=='__main__':main()
