#!/usr/bin/env python3
"""Incrementally map BFVD protein accessions to nucleotide accessions via public IPG."""
import argparse,collections,concurrent.futures,csv,gzip,io,json,os,sqlite3,threading,time,urllib.error,urllib.parse,urllib.request
from pathlib import Path
p=argparse.ArgumentParser()
for name in ('input','inactive-journal','database','progress','ipg-url','email'):p.add_argument('--'+name,required=True)
for name in ('batch-size','concurrency','timeout','retry-delay','poll-seconds'):p.add_argument('--'+name,type=int,required=True)
a=p.parse_args()
if not 1<=a.batch_size<=100 or min(a.concurrency,a.timeout,a.retry_delay,a.poll_seconds)<1:raise ValueError('invalid settings')
db=sqlite3.connect(a.database,timeout=60);db.execute('PRAGMA journal_mode=WAL');db.executescript('''
CREATE TABLE IF NOT EXISTS bfvd_protein (uniprot TEXT NOT NULL, protein TEXT NOT NULL, origin TEXT NOT NULL, PRIMARY KEY(uniprot,protein,origin));
CREATE TABLE IF NOT EXISTS proteins (protein TEXT PRIMARY KEY, group_id TEXT, status TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS ipg_groups (group_id TEXT PRIMARY KEY, status TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS nucleotides (group_id TEXT NOT NULL, nucleotide TEXT NOT NULL, PRIMARY KEY(group_id,nucleotide));
CREATE TABLE IF NOT EXISTS runtime (key TEXT PRIMARY KEY,value TEXT NOT NULL);
''')
fp=Path(a.input).stat();fingerprint=json.dumps({'input':a.input,'size':fp.st_size,'mtime_ns':fp.st_mtime_ns,'inactive_journal':a.inactive_journal,'ipg_url':a.ipg_url},sort_keys=True)
z=db.execute("SELECT value FROM runtime WHERE key='configuration'").fetchone()
if z and z[0]!=fingerprint:raise RuntimeError('Existing database source differs')
if not z:
 db.execute("INSERT INTO runtime VALUES ('configuration',?)",(fingerprint,))
 with gzip.open(a.input,'rt',newline='') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if r['resolution_method'] not in ('direct_sha256','uniprot_entry_accession','sha256_without_x'):continue
   group=r['ipg_id'] if r['resolution_method']=='direct_sha256' else (r['without_x_ipg_id'] if r['resolution_method']=='sha256_without_x' else '')
   for prot in filter(None,r['resolved_genbank_accessions'].split(';')):
    db.execute('INSERT OR IGNORE INTO bfvd_protein VALUES (?,?,?)',(r['uniprot_accession'],prot,r['resolution_method']))
    db.execute('INSERT OR IGNORE INTO proteins VALUES (?,?,?)',(prot,group or None,'known_group' if group else 'pending'))
    if group:
     db.execute("UPDATE proteins SET group_id=?,status='known_group' WHERE protein=? AND group_id IS NULL",(group,prot))
     db.execute("INSERT OR IGNORE INTO ipg_groups VALUES (?,'pending')",(group,))
 db.commit();print('Loaded active mappings',flush=True)
lock=threading.Lock();next_request=0.;cooldown=0.
def fetch(ids):
 global next_request,cooldown
 params=urllib.parse.urlencode({'db':'ipg','id':','.join(ids),'rettype':'ipg','retmode':'text','email':a.email});url=a.ipg_url+'?'+params;attempt=0
 while True:
  attempt+=1
  try:
   while True:
    with lock:
     now=time.monotonic();delay=max(0,next_request-now,cooldown-now)
     if not delay:next_request=now+0.4
    if not delay:break
    time.sleep(delay)
   req=urllib.request.Request(url,headers={'User-Agent':'BFVD-IPG-nucleotide-accessions/1.0 contact '+a.email})
   with urllib.request.urlopen(req,timeout=a.timeout) as r:content=r.read().decode()
   reader=csv.DictReader(io.StringIO(content),delimiter='\t')
   if not reader.fieldnames or not {'Id','Protein','Nucleotide Accession'}.issubset(reader.fieldnames):raise ValueError('Unexpected IPG response')
   rows=list(reader)
   malformed=[r for r in rows if r.get('Id') is None or r.get('Protein') is None or r.get('Nucleotide Accession') is None]
   if malformed:
    print('Incomplete IPG row; isolating',len(ids),'requested IDs',flush=True)
    if len(ids)>1:
     return [row for one_id in ids for row in fetch([one_id])]
    return [{'Id':'','Protein':ids[0],'Nucleotide Accession':'','_error':'malformed_ipg_response'}]
   return rows
  except (urllib.error.URLError,TimeoutError,OSError,ValueError) as e:
   delay=a.retry_delay
   if isinstance(e,urllib.error.HTTPError) and e.code==429:
    try:delay=max(delay,int(e.headers.get('Retry-After','0')))
    except ValueError:pass
    with lock:cooldown=max(cooldown,time.monotonic()+delay)
   print('IPG request retry',type(e).__name__,getattr(e,'code',''),'delay',delay,flush=True);time.sleep(delay)
def insert_groups(rows,requested_groups=()):
 seen=set();counts=collections.Counter()
 for r in rows:
  if r.get('_error'):continue
  group=r.get('Id','').strip();nuc=r.get('Nucleotide Accession','').strip()
  if not group or not group.isdigit():raise ValueError('Invalid IPG group')
  seen.add(group)
  if nuc and nuc!='N/A':db.execute('INSERT OR IGNORE INTO nucleotides VALUES (?,?)',(group,nuc));counts[group]+=1
 for group in seen:
  db.execute("INSERT INTO ipg_groups VALUES (?,?) ON CONFLICT(group_id) DO UPDATE SET status=excluded.status",(group,'mapped' if counts[group] else 'no_nucleotide'))
 errors={r['Protein'] for r in rows if r.get('_error')}
 for group in set(requested_groups)-seen:db.execute("UPDATE ipg_groups SET status=? WHERE group_id=?",('malformed_ipg_response' if group in errors else 'public_group_not_returned',group))
def fetch_proteins(batch):
 rows=fetch(batch);found=collections.defaultdict(set)
 for r in rows:
  if r['Protein'] in batch and r.get('Id','').isdigit():found[r['Protein']].add(r['Id'])
 # Fallback to a single accession if a batch did not identify its group.
 fallback={}
 for prot in set(batch)-set(found):
  one=fetch([prot]);groups={r['Id'] for r in one if r.get('Id','').isdigit()}
  fallback[prot]=(one,groups)
 return rows,found,fallback
def run_batches(pool,kind):
 while True:
  if kind=='group':items=[r[0] for r in db.execute("SELECT group_id FROM ipg_groups WHERE status='pending' LIMIT ?",(a.batch_size*a.concurrency,))]
  else:items=[r[0] for r in db.execute("SELECT protein FROM proteins WHERE status='pending' LIMIT ?",(a.batch_size*a.concurrency,))]
  if not items:return
  batches=[items[i:i+a.batch_size] for i in range(0,len(items),a.batch_size)];futs={pool.submit(fetch if kind=='group' else fetch_proteins,b):b for b in batches}
  for future in concurrent.futures.as_completed(futs):
   batch=futs[future];result=future.result()
   if kind=='group':insert_groups(result,batch)
   else:
    rows,found,fallback=result;insert_groups(rows)
    for prot in batch:
     groups=found.get(prot,set())
     if not groups:
      one,groups=fallback[prot];insert_groups(one)
     if len(groups)==1:
      g=next(iter(groups));db.execute("UPDATE proteins SET group_id=?,status='resolved' WHERE protein=?",(g,prot))
     else:
      malformed=any(r.get('_error') for r in fallback.get(prot,([],set()))[0])
      db.execute('UPDATE proteins SET status=? WHERE protein=?',('malformed_ipg_response' if malformed else ('no_ipg_group' if not groups else 'ambiguous_ipg_group'),prot))
   db.commit()
  snapshot();print(kind,'batch complete',len(items),flush=True)
def ingest():
 path=Path(a.inactive_journal)
 if not path.exists():return
 z=db.execute("SELECT value FROM runtime WHERE key='inactive_offset'").fetchone();offset=int(z[0]) if z else 0
 with path.open('rb') as f:
  f.seek(offset)
  while True:
   pos=f.tell();line=f.readline()
   if not line or not line.endswith(b'\n'):f.seek(pos);break
   x=json.loads(line)
   if x.get('method')=='inactive_unisave_accession':
    for prot in filter(None,x.get('protein_accessions','').split(';')):
     db.execute("INSERT OR IGNORE INTO bfvd_protein VALUES (?,?,'inactive_unisave_accession')",(x['accession'],prot))
     db.execute("INSERT OR IGNORE INTO proteins VALUES (?,NULL,'pending')",(prot,))
  db.execute("INSERT INTO runtime VALUES ('inactive_offset',?) ON CONFLICT(key) DO UPDATE SET value=excluded.value",(str(f.tell()),))
 db.commit()
def snapshot():
 obj={'uniprot_protein_pairs':db.execute('select count(*) from bfvd_protein').fetchone()[0],'unique_genbank_proteins':db.execute('select count(*) from proteins').fetchone()[0],'protein_status':dict(db.execute('select status,count(*) from proteins group by status')),'ipg_group_status':dict(db.execute('select status,count(*) from ipg_groups group by status')),'distinct_ipg_nucleotide_links':db.execute('select count(*) from nucleotides').fetchone()[0],'distinct_nucleotide_accessions':db.execute('select count(distinct nucleotide) from nucleotides').fetchone()[0],'updated_unix':time.time()}
 tmp=Path(a.progress+'.partial');tmp.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n');os.replace(tmp,a.progress)
with concurrent.futures.ThreadPoolExecutor(max_workers=a.concurrency) as pool:
 while True:
  ingest();run_batches(pool,'group');run_batches(pool,'protein');snapshot();time.sleep(a.poll_seconds)
