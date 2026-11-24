"""Refresh a shared TOPAZ MAG-file inventory using observed OSF folder links."""
import argparse,json,time,requests
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
parser=argparse.ArgumentParser();parser.add_argument('--config',type=Path,required=True);args=parser.parse_args()
cfg=json.loads(args.config.read_text())
all_entries=json.loads(Path(cfg['folder_catalogue']).read_text())
prefixes=cfg['assembly_groups'];selected=[r for r in all_entries if any(r['attributes']['name'].startswith('TOPAZ_'+p+'_') for p in prefixes)]
path=Path(cfg['output']);saved=json.loads(path.read_text()) if path.exists() else {}
def fetch(entry):
 name=entry['attributes']['name'];url=entry['relationships']['files']['links']['related']['href'];rows=[];visited=set()
 while url:
  if url in visited:raise ValueError('OSF pagination loop')
  visited.add(url)
  for index,delay in enumerate([0]+cfg['retry_delays_seconds']):
   if delay:time.sleep(delay)
   try:
    r=requests.get(url,timeout=tuple(cfg['timeout']));r.raise_for_status();d=r.json();break
   except requests.RequestException:
    if index==len(cfg['retry_delays_seconds']):raise
  rows.extend(d['data']);url=d['links'].get('next')
 return name,dict(folder=entry,files=rows)
with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
 jobs={pool.submit(fetch,r):r['attributes']['name'] for r in selected if r['attributes']['name'] not in saved}
 for f in as_completed(jobs):
  try:name,value=f.result();saved[name]=value
  except Exception as e:print('ERROR',jobs[f],repr(e),flush=True);continue
  if True:
   tmp=path.with_suffix('.partial');tmp.write_text(json.dumps(saved));tmp.replace(path)
   print('Inventories',len(saved),'/',len(selected),flush=True)
path.write_text(json.dumps(saved))
annotations=[f for v in saved.values() for f in v['files'] if f['attributes']['name'].endswith('.nr.gff3.gz')]
print(json.dumps(dict(candidate_MAGs=len(selected),inventories=len(saved),annotation_files=len(annotations),annotation_bytes=sum(f['attributes']['size'] for f in annotations))),flush=True)
