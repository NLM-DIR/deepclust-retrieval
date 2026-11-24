"""Refresh a shared TOPAZ MAG-file inventory using observed OSF folder links."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import fcntl
import json
from pathlib import Path
import time

import requests


def merge_inventory(path, name=None, value=None):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with Path(str(path)+'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        saved=json.loads(path.read_text()) if path.exists() else {}
        if name is not None:
            saved[name]=value
            temporary=Path(str(path)+'.partial')
            temporary.write_text(json.dumps(saved))
            temporary.replace(path)
        return saved


def fetch(entry,cfg):
    name=entry['attributes']['name'];url=entry['relationships']['files']['links']['related']['href'];rows=[];visited=set()
    while url:
        if url in visited:raise ValueError('OSF pagination loop')
        visited.add(url)
        for index,delay in enumerate([0]+cfg['retry_delays_seconds']):
            if delay:time.sleep(delay)
            try:
                r=requests.get(url,timeout=tuple(cfg['timeout']));r.raise_for_status();data=r.json();break
            except requests.RequestException:
                if index==len(cfg['retry_delays_seconds']):raise
        rows.extend(data['data']);url=data['links'].get('next')
    return name,dict(folder=entry,files=rows)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--config',type=Path,required=True)
    cfg=json.loads(parser.parse_args().config.read_text())
    entries=json.loads(Path(cfg['folder_catalogue']).read_text())
    prefixes=cfg['assembly_groups']
    selected=[r for r in entries if any(r['attributes']['name'].startswith('TOPAZ_'+p+'_') for p in prefixes)]
    selected_names={r['attributes']['name'] for r in selected}
    path=Path(cfg['output']);saved=merge_inventory(path)
    with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
        jobs={pool.submit(fetch,r,cfg):r['attributes']['name'] for r in selected if r['attributes']['name'] not in saved}
        for future in as_completed(jobs):
            try:name,value=future.result();saved=merge_inventory(path,name,value)
            except Exception as error:print('ERROR',jobs[future],repr(error),flush=True);continue
            print('Inventories',len(selected_names.intersection(saved)),'/',len(selected_names),flush=True)
    saved=merge_inventory(path)
    annotations=[f for value in saved.values() for f in value['files'] if f['attributes']['name'].endswith('.nr.gff3.gz')]
    print(json.dumps(dict(candidate_MAGs=len(selected_names),selected_inventories=len(selected_names.intersection(saved)),
        total_cached_inventories=len(saved),annotation_files=len(annotations),annotation_bytes=sum(f['attributes']['size'] for f in annotations))),flush=True)


if __name__=='__main__':main()
