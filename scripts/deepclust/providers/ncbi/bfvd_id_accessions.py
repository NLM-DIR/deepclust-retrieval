#!/usr/bin/env python3
"""Resolve protein coded_by nucleotide accessions via internal ID2 in batches."""
import argparse,concurrent.futures,json,os,re,sqlite3,subprocess,time
from pathlib import Path
p=argparse.ArgumentParser()
for n in ('source-db','inactive-journal','database','progress','idfetch','config'):p.add_argument('--'+n,required=True)
for n in ('batch-size','concurrency','timeout','retry-delay','poll-seconds'):p.add_argument('--'+n,type=int,required=True)
a=p.parse_args()
if min(a.batch_size,a.concurrency,a.timeout,a.retry_delay,a.poll_seconds)<1:raise ValueError('invalid settings')
db=sqlite3.connect(a.database,timeout=60);db.execute('PRAGMA journal_mode=WAL');db.executescript('''
CREATE TABLE IF NOT EXISTS bfvd_protein (uniprot TEXT NOT NULL,protein TEXT NOT NULL,origin TEXT NOT NULL,PRIMARY KEY(uniprot,protein,origin));
CREATE TABLE IF NOT EXISTS proteins (protein TEXT PRIMARY KEY,status TEXT NOT NULL,detail TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS nucleotide_links (protein TEXT NOT NULL,nucleotide TEXT NOT NULL,coded_by TEXT NOT NULL,PRIMARY KEY(protein,nucleotide,coded_by));
CREATE TABLE IF NOT EXISTS runtime (key TEXT PRIMARY KEY,value TEXT NOT NULL);
''')
cfg=json.dumps({'source_db':a.source_db,'inactive_journal':a.inactive_journal,'idfetch':a.idfetch,'config':a.config},sort_keys=True)
x=db.execute("select value from runtime where key='config'").fetchone()
if x and x[0]!=cfg:raise RuntimeError('Configuration differs from existing database')
if not x:
 db.execute("insert into runtime values('config',?)",(cfg,));source=sqlite3.connect('file:'+a.source_db+'?mode=ro',uri=True)
 for u,prot,origin in source.execute('select uniprot,protein,origin from bfvd_protein'):
  db.execute('insert or ignore into bfvd_protein values (?,?,?)',(u,prot,origin));db.execute("insert or ignore into proteins values (?,'pending','')",(prot,))
 source.close();db.commit();print('Loaded mapped BFVD protein accessions',flush=True)
accpat=re.compile(r'(?<![A-Za-z0-9_])([A-Z][A-Z0-9_]*\d+\.\d+):')
versionpat=re.compile(r'^VERSION\s+(\S+)',re.M)
codepat=re.compile(r'/coded_by="([\s\S]*?)"')
def run(batch):
 cmd=[a.idfetch,'-idfile','/dev/stdin','-bulk-retrieval','-chunksize',str(a.batch_size),'-t','4','-c','1','-display-gi','false','-conffile',a.config];attempt=0
 while True:
  attempt+=1
  try:
   r=subprocess.run(cmd,input='\n'.join(batch)+'\n',capture_output=True,text=True,timeout=a.timeout)
   if r.returncode:raise RuntimeError('idfetch exit '+str(r.returncode)+': '+r.stderr[-300:])
   records={}
   for record in r.stdout.split('\n//'):
    v=versionpat.search(record)
    if not v:continue
    prot=v.group(1)
    if prot not in batch or prot in records:raise ValueError('Unexpected or duplicate protein record')
    links=[];expressions=[]
    for m in codepat.finditer(record):
     expression=''.join(m.group(1).split());expressions.append(expression)
     links.extend((n,expression) for n in accpat.findall(expression))
    records[prot]=(list(dict.fromkeys(links)),expressions)
   return records
  except (OSError,subprocess.TimeoutExpired,RuntimeError,ValueError) as e:
   print('ID request retry',type(e).__name__,str(e),flush=True);time.sleep(a.retry_delay)
def ingest():
 path=Path(a.inactive_journal)
 if not path.exists():return
 row=db.execute("select value from runtime where key='inactive_offset'").fetchone();off=int(row[0]) if row else 0
 with path.open('rb') as f:
  f.seek(off)
  while True:
   pos=f.tell();line=f.readline()
   if not line or not line.endswith(b'\n'):f.seek(pos);break
   z=json.loads(line)
   if z.get('method')=='inactive_unisave_accession':
    for prot in filter(None,z.get('protein_accessions','').split(';')):
     db.execute("insert or ignore into bfvd_protein values (?,?,'inactive_unisave_accession')",(z['accession'],prot));db.execute("insert or ignore into proteins values (?,'pending','')",(prot,))
  db.execute("insert into runtime values ('inactive_offset',?) on conflict(key) do update set value=excluded.value",(str(f.tell()),))
 db.commit()
def snapshot():
 r={'protein_states':dict(db.execute('select status,count(*) from proteins group by status')),'bfvd_protein_pairs':db.execute('select count(*) from bfvd_protein').fetchone()[0],'distinct_nucleotide_accessions':db.execute('select count(distinct nucleotide) from nucleotide_links').fetchone()[0],'protein_nucleotide_links':db.execute('select count(*) from nucleotide_links').fetchone()[0],'updated_unix':time.time()}
 tmp=Path(a.progress+'.partial');tmp.write_text(json.dumps(r,indent=2,sort_keys=True)+'\n');os.replace(tmp,a.progress)
with concurrent.futures.ThreadPoolExecutor(max_workers=a.concurrency) as pool:
 while True:
  ingest()
  while True:
   ids=[r[0] for r in db.execute("select protein from proteins where status='pending' limit ?",(a.batch_size*a.concurrency,))]
   if not ids:break
   chunks=[ids[i:i+a.batch_size] for i in range(0,len(ids),a.batch_size)];futures={pool.submit(run,chunk):chunk for chunk in chunks}
   for future in concurrent.futures.as_completed(futures):
    batch=futures[future];records=future.result()
    for prot in batch:
     if prot not in records:db.execute("update proteins set status='not_returned',detail='ID returned no exact-version record' where protein=?",(prot,));continue
     links,expressions=records[prot]
     for nuc,expr in links:db.execute('insert or ignore into nucleotide_links values (?,?,?)',(prot,nuc,expr))
     status='mapped' if links else ('unparsed_coded_by' if expressions else 'no_coded_by')
     db.execute('update proteins set status=?,detail=? where protein=?',(status,';'.join(expressions) if not links else '',prot))
    db.commit()
   snapshot();print('completed',len(ids),'protein lookups',flush=True)
  snapshot();time.sleep(a.poll_seconds)
