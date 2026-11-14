#!/usr/bin/env python3
"""Acquire explicit IMG sources and retrieve only requested proteins’ full contigs."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import fcntl
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.retrieve_img_requested_contigs import retrieve as extract
from scripts.deepclust.providers.img.manage_img_restoration import authenticate
from scripts.deepclust.common.nucleotide_common import now, write_json
from scripts.deepclust.common.script_config import ArgumentParser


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
        state['stage']='preparing_sources';report();cache=ProjectCache(Path(cfg['cache']))
        try:
            for project,entry in state['projects'].items():
                if entry['state']!='acquired':continue
                try:
                    versions=entry['versions'];key=entry['project_key']
                    entry['sources']=cache.prepare_sources(key,versions)
                    entry['state']='sources_cached'
                except Exception as e:entry.update(state='source_error',error=type(e).__name__+': '+str(e))
                report()
        finally:cache.db.close()
        state['stage']='exporting';report()
        pairs=[dict(project=project,**entry['sources']) if entry['state']=='sources_cached' else dict(project=project,unavailable_reason=entry.get('error',entry['state'])) for project,entry in state['projects'].items()]
        write_json(work/'source_pairs.json',pairs)
        state['extraction']=extract(dict(input=cfg['input'],protein_column=cfg['protein_column'],cache=cfg['cache'],output=str(work/'retrieved'),source_pairs=str(work/'source_pairs.json'),refresh_source_pairs=True))
        state['stage']='complete' if state['extraction']['unresolved_mapping_rows']==0 else 'finished_with_unresolved';report()


if __name__=='__main__':main()
