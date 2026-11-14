#!/usr/bin/env python3
"""Cache explicitly selected NovelFams Zenodo assets with published MD5 checks."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from concurrent.futures import ThreadPoolExecutor,as_completed
import fcntl
import json
from pathlib import Path

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.common.nucleotide_common import now,write_json
from scripts.deepclust.common.script_config import ArgumentParser


def select_files(inventory,names):
    available={f['key']:f for f in inventory['files']}
    if len(available)!=len(inventory['files']):raise ValueError('Duplicate archive filenames')
    if len(names)!=len(set(names)):raise ValueError('Duplicate requested filenames')
    result=[]
    for name in names:
        if Path(name).name!=name:raise ValueError('Unsafe asset name')
        item=available[name]
        if not item['checksum'].startswith('md5:'):raise ValueError('Published MD5 required')
        result.append(dict(name=name,bytes=item['size'],md5=item['checksum'][4:],url=item['links']['self']))
    return result


def run(args):
    args.cache.mkdir(parents=True,exist_ok=True)
    with (args.cache/'metadata_download.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        inventory=json.loads(args.inventory.read_text())
        if str(inventory['id'])!=args.record:raise ValueError('Zenodo record identity mismatch')
        selected=select_files(inventory,args.files)
        identity=dict(record=args.record,files=selected)
        plan=args.cache/'catalogue/metadata_plan.json';plan.parent.mkdir(exist_ok=True)
        if plan.exists() and json.loads(plan.read_text())!=identity:raise ValueError('Asset plan changed; use a separate cache release')
        write_json(plan,identity)
        # Initialize SQLite once before independent downloader connections start.
        cache=ProjectCache(args.cache);project=cache.project('NovelFams_'+args.record);cache.db.close()
        assets=args.cache/'assets';assets.mkdir(exist_ok=True);complete=[]
        def fetch(item):
            cache=ProjectCache(args.cache)
            try:
                version,path,reused=cache.fetch(project,args.record+':'+item['name'],item['url'],item['name'],'metadata',item['bytes'],item['md5'])
                link=assets/item['name']
                if link.exists():
                    if link.resolve()!=path.resolve():raise ValueError('Named asset points to different source')
                else:link.symlink_to(path.resolve())
                return dict(**item,version=version,path=str(path),reused=reused)
            finally:cache.db.close()
        def report(stage):
            status=dict(updated=now(),stage=stage,record=args.record,files_complete=len(complete),files_total=len(selected),bytes_complete=sum(x['bytes'] for x in complete),bytes_total=sum(x['bytes'] for x in selected))
            write_json(args.cache/'metadata_status.json',status);print(json.dumps(status),flush=True)
        report('downloading')
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures={pool.submit(fetch,f):f for f in selected}
            for future in as_completed(futures):complete.append(future.result());report('downloading')
        result=dict(completed=now(),record=args.record,files=sorted(complete,key=lambda f:f['name']),bytes=sum(f['bytes'] for f in complete))
        write_json(args.cache/'metadata_ready.json',result);report('ready');return result


def main():
    p=ArgumentParser(source_id=__file__,description=__doc__)
    for name in ['cache','inventory']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--record',required=True);p.add_argument('--files',nargs='+',required=True);p.add_argument('--workers',type=int,required=True)
    args=p.parse_args()
    if args.workers<1:p.error('Workers must be positive')
    try:run(args)
    except BaseException as error:
        write_json(args.cache/'metadata_status.json',dict(updated=now(),stage='failed',error=str(error)));raise


if __name__=='__main__':main()
