#!/usr/bin/env python3
"""Map BFVD protein accessions to nucleotide accessions using ID and GLink."""
import argparse,concurrent.futures,csv,gzip,json,os,re,shlex,sqlite3,subprocess,time
import urllib.error
from pathlib import Path
from glink import fetch_links
p=argparse.ArgumentParser()
for n in ('source-db','inactive-journal','database','progress','output','unresolved','sql-client','connection-script','id-server','id-database','glink-url','user'):p.add_argument('--'+n,required=True)
for n in ('batch-size','concurrency','timeout','retry-delay','poll-seconds'):p.add_argument('--'+n,type=int,required=True)
a=p.parse_args()
if min(a.batch_size,a.concurrency,a.timeout,a.retry_delay,a.poll_seconds)<1:raise ValueError('Invalid settings')
if not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*',a.id_database):raise ValueError('Invalid ID database identifier')
m=re.search(r'(?<!\w)-P\s+([^\n|]+)',Path(a.connection_script).read_text())
if not m:raise RuntimeError('Connection script does not contain credential')
pw=shlex.split(m.group(1))[0]
db=sqlite3.connect(a.database,timeout=60)
cfg=json.dumps({k:getattr(a,k) for k in ('source_db','inactive_journal','id_server','id_database','glink_url','user')},sort_keys=True)
if db.execute("select 1 from sqlite_master where type='table' and name='runtime'").fetchone():
 x=db.execute("select value from runtime where key='config'").fetchone()
 if x and x[0]!=cfg:raise RuntimeError('Configuration differs from existing database; use a GLink run database, not an IQ run database')
db.execute('PRAGMA journal_mode=WAL');db.executescript('''
CREATE TABLE IF NOT EXISTS bfvd_protein (uniprot TEXT NOT NULL,protein TEXT NOT NULL,origin TEXT NOT NULL,PRIMARY KEY(uniprot,protein,origin));
CREATE TABLE IF NOT EXISTS proteins (protein TEXT PRIMARY KEY,status TEXT NOT NULL,detail TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS glink_links (protein TEXT NOT NULL,protein_gi TEXT NOT NULL,nucleotide_gi TEXT NOT NULL,nucleotide TEXT NOT NULL,pseudo TEXT NOT NULL,start1 TEXT NOT NULL,start2 TEXT NOT NULL,stop1 TEXT NOT NULL,stop2 TEXT NOT NULL,PRIMARY KEY(protein,protein_gi,nucleotide_gi,nucleotide,pseudo,start1,start2,stop1,stop2));
CREATE TABLE IF NOT EXISTS runtime (key TEXT PRIMARY KEY,value TEXT NOT NULL);
''')
x=db.execute("select value from runtime where key='config'").fetchone()
if x and x[0]!=cfg:raise RuntimeError('Configuration differs from existing database')
if not x:
 db.execute("insert into runtime values('config',?)",(cfg,));src=sqlite3.connect('file:'+a.source_db+'?mode=ro',uri=True)
 for u,prot,origin in src.execute('select uniprot,protein,origin from bfvd_protein'):
  db.execute('insert or ignore into bfvd_protein values (?,?,?)',(u,prot,origin));db.execute("insert or ignore into proteins values (?,'pending','')",(prot,))
 src.close();db.commit();print('Loaded BFVD protein accessions',flush=True)
pattern=re.compile(r'^[A-Z][A-Z0-9_]*[0-9]\.[0-9]+$')
def query(server,database,sql):
 args=[a.sql_client,'-S',server,'-U',a.user,'-P',pw]
 if database:args+=['-D',database]
 n=0
 while True:
  n+=1
  try:
   r=subprocess.run(args,input=sql+'\ngo -m bcp\n',text=True,capture_output=True,timeout=a.timeout)
   if r.returncode or r.stderr.strip():raise RuntimeError('SQL failed; '+r.stderr[:300])
   if 'Msg ' in r.stdout or 'SQL Anywhere Error' in r.stdout:raise RuntimeError('SQL server returned error')
   return [x.rstrip('|').split('|') for x in r.stdout.splitlines() if x.strip()]
  except (OSError,RuntimeError,subprocess.TimeoutExpired) as e:
   print('SQL retry',server,n,type(e).__name__,str(e),flush=True);time.sleep(a.retry_delay)
def run(batch):
 invalid=[x for x in batch if not pattern.fullmatch(x)]
 if invalid:raise ValueError('Invalid protein accession(s): '+','.join(invalid))
 wanted=set(batch);bases=sorted({x.rsplit('.',1)[0] for x in batch})
 q="select s.OSLT,g.sequence_version,s.gi from "+a.id_database+"..SeqId s,"+a.id_database+"..GI g where s.OSLT in ("+','.join("'"+b+"'" for b in bases)+") and s.gi=g.gi"
 rows=query(a.id_server,a.id_database,q);bygi={};found=set();missing_version=set()
 for z in rows:
  if len(z)!=3 or not z[2].isdigit():raise ValueError('Unexpected protein GI response')
  if not z[1]:missing_version.add(z[0]);continue
  if not z[1].isdigit():raise ValueError('Invalid protein sequence version')
  prot=z[0]+'.'+z[1]
  if prot in wanted:bygi.setdefault(z[2],set()).add(prot);found.add(prot)
 if not bygi:return found,[],set(),missing_version
 # GLink positions are preserved exactly, without assuming coordinate base.
 while True:
  try:
   raw_links=fetch_links(a.glink_url,'protein','nuccore',bygi,a.timeout)
   break
  except urllib.error.HTTPError as e:
   if e.code != 429 and e.code < 500:raise
   print('GLink HTTP',e.code,'retrying',flush=True);time.sleep(a.retry_delay)
  except (OSError,TimeoutError) as e:
   print('GLink temporary request failure; retrying:',type(e).__name__,flush=True);time.sleep(a.retry_delay)
 links=[(n,pgi,'',fstart,tstart,fstop,tstop) for pgi,n,fstart,fstop,tstart,tstop in raw_links]
 nucs={z[0] for z in links}
 nucrefs={}
 if nucs:
  for pos in range(0,len(nucs),500):
   chunk=sorted(nucs)[pos:pos+500];q='select s.gi,s.OSLT,g.sequence_version from '+a.id_database+'..SeqId s,'+a.id_database+'..GI g where s.gi in ('+','.join(chunk)+') and s.gi=g.gi and s.is_primary>0'
   for z in query(a.id_server,a.id_database,q):
    if len(z)!=3 or z[0] not in nucs:raise ValueError('Unexpected nucleotide GI response')
    if not z[2]:continue
    if not z[2].isdigit():raise ValueError('Invalid nucleotide sequence version')
    nucrefs.setdefault(z[0],set()).add(z[1]+'.'+z[2])
 out=[];unresolved=set()
 for n,pgi,pseudo,s1,s2,e1,e2 in links:
  refs=nucrefs.get(n,set())
  for prot in bygi[pgi]:
   if not refs:unresolved.add(prot);out.append((prot,pgi,n,'',pseudo,s1,s2,e1,e2))
   else:
    for ref in refs:out.append((prot,pgi,n,ref,pseudo,s1,s2,e1,e2))
 return found,out,unresolved,missing_version
def ingest():
 p=Path(a.inactive_journal)
 if not p.exists():return
 z=db.execute("select value from runtime where key='inactive_offset'").fetchone();off=int(z[0]) if z else 0
 with p.open('rb') as f:
  f.seek(off)
  while True:
   pos=f.tell();line=f.readline()
   if not line or not line.endswith(b'\n'):f.seek(pos);break
   x=json.loads(line)
   if x.get('method')=='inactive_unisave_accession':
    for prot in filter(None,x.get('protein_accessions','').split(';')):
     db.execute("insert or ignore into bfvd_protein values (?,?,'inactive_unisave_accession')",(x['accession'],prot));db.execute("insert or ignore into proteins values (?,'pending','')",(prot,))
  db.execute("insert into runtime values('inactive_offset',?) on conflict(key) do update set value=excluded.value",(str(f.tell()),))
 db.commit()
def snapshot():
 r={'protein_states':dict(db.execute('select status,count(*) from proteins group by status')),'bfvd_protein_pairs':db.execute('select count(*) from bfvd_protein').fetchone()[0],'glink_link_rows':db.execute('select count(*) from glink_links').fetchone()[0],'distinct_nucleotide_accessions':db.execute("select count(distinct nucleotide) from glink_links where nucleotide<>''").fetchone()[0],'updated_unix':time.time()};tmp=Path(a.progress+'.partial');tmp.write_text(json.dumps(r,indent=2,sort_keys=True)+'\n');os.replace(tmp,a.progress)
with concurrent.futures.ThreadPoolExecutor(max_workers=a.concurrency) as pool:
 while True:
  ingest()
  while True:
   ids=[r[0] for r in db.execute("select protein from proteins where status='pending' limit ?",(a.batch_size*a.concurrency,))]
   if not ids:break
   batches=[ids[i:i+a.batch_size] for i in range(0,len(ids),a.batch_size)];futures={pool.submit(run,b):b for b in batches}
   for f in concurrent.futures.as_completed(futures):
    batch=futures[f];found,links,unresolved,missing_version=f.result();protlinks={x[0] for x in links}
    db.executemany('insert or ignore into glink_links values (?,?,?,?,?,?,?,?,?)',links)
    for prot in batch:
     status=('id_version_missing' if prot.rsplit('.',1)[0] in missing_version else 'id_not_returned') if prot not in found else ('glink_no_link' if prot not in protlinks else ('glink_nucleotide_gi_unresolved' if prot in unresolved else 'mapped'))
     db.execute('update proteins set status=? where protein=?',(status,prot))
    db.commit()
   snapshot();print('completed',len(ids),'GLink protein lookups',flush=True)
  snapshot()
  for path in (Path(a.output),Path(a.unresolved)):
   if path.exists() or Path(str(path)+'.partial').exists():raise RuntimeError('Export output already exists: '+str(path))
  with gzip.open(a.output+'.partial','wt',newline='') as f:
   writer=csv.writer(f,delimiter='\t');writer.writerow(['bfvd_uniprot_accession','genbank_protein_accession','nucleotide_accession'])
   for row in db.execute("select distinct b.uniprot,b.protein,l.nucleotide from bfvd_protein b join glink_links l on l.protein=b.protein where l.nucleotide<>'' order by b.uniprot,b.protein,l.nucleotide"):writer.writerow(row)
  with gzip.open(a.unresolved+'.partial','wt',newline='') as f:
   writer=csv.writer(f,delimiter='\t');writer.writerow(['genbank_protein_accession','reason'])
   for row in db.execute("select protein,status from proteins where status<>'mapped' order by protein"):writer.writerow(row)
  os.replace(a.output+'.partial',a.output);os.replace(a.unresolved+'.partial',a.unresolved)
  print('Finished accession-only exports',flush=True);break
