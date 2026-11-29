#!/usr/bin/env python3
"""Build GenBank protein accession-to-A20 table for the supplied BFVD hashes."""
import argparse,collections,collections.abc,concurrent.futures,csv,ctypes,gzip,json,os,re,shlex,sqlite3,sys,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
p=argparse.ArgumentParser()
for n in ('hashes','source-mapping','database','progress','native','repo','driver','six','ipg-config'):p.add_argument('--'+n,required=True)
for n in ('batch-size','concurrency','workers','timeout','retry-delay'):p.add_argument('--'+n,type=int,required=True)
a=p.parse_args()
if min(a.batch_size,a.concurrency,a.workers,a.timeout,a.retry_delay)<1:raise ValueError('Invalid runtime settings')
for n in ('Mapping','MutableMapping','Sequence','MutableSet','Set','Iterable','Callable'):
 if not hasattr(collections,n):setattr(collections,n,getattr(collections.abc,n))
sys.path[:0]=[a.repo,a.driver,a.six]
from cassandra.cluster import Cluster
from cassandra.auth import PlainTextAuthProvider
from cassandra.concurrent import execute_concurrent_with_args
def ident(p):
 s=Path(p).stat();return {'path':p,'size':s.st_size,'mtime_ns':s.st_mtime_ns}
fingerprint=json.dumps({'hashes':ident(a.hashes),'source_mapping':ident(a.source_mapping),'native':ident(a.native)},sort_keys=True)
if Path(a.hashes).stat().st_size%32:raise RuntimeError('Input is not a binary SHA-256 table')
total=Path(a.hashes).stat().st_size//32
db=sqlite3.connect(a.database,timeout=60);db.execute('PRAGMA journal_mode=WAL');db.executescript('''
CREATE TABLE IF NOT EXISTS hash_checks(hash BLOB PRIMARY KEY, ipg INTEGER, status TEXT NOT NULL, representative TEXT, source_codes TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS genbank_sha256(protein_accession TEXT NOT NULL,sha256 BLOB NOT NULL,src_db INTEGER NOT NULL,gb_state INTEGER NOT NULL,ipg INTEGER NOT NULL,PRIMARY KEY(protein_accession,sha256,src_db,gb_state,ipg)) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS genbank_accession_sha256(protein_accession TEXT NOT NULL,sha256 BLOB NOT NULL,PRIMARY KEY(protein_accession,sha256)) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS unclassified_accessions(protein_accession TEXT NOT NULL,sha256 BLOB NOT NULL,src_db INTEGER NOT NULL,gb_state INTEGER NOT NULL,ipg INTEGER NOT NULL,PRIMARY KEY(protein_accession,sha256,src_db,gb_state,ipg)) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS runtime(key TEXT PRIMARY KEY,value TEXT NOT NULL);
''')
if 'lookup_method' not in {r[1] for r in db.execute('pragma table_info(hash_checks)')}:
 db.execute("alter table hash_checks add column lookup_method TEXT NOT NULL DEFAULT 'earlier_worker'")
 db.commit()
db.execute('drop view if exists genbank_to_sha256')
db.execute('create view genbank_to_sha256 as select protein_accession,lower(hex(sha256)) as sha256 from genbank_sha256 union select protein_accession,lower(hex(sha256)) as sha256 from genbank_accession_sha256')
db.commit()
x=db.execute("select value from runtime where key='fingerprint'").fetchone()
if x and x[0]!=fingerprint:raise RuntimeError('Input files changed since checkpoint')
if not x:
 db.execute("insert into runtime values('fingerprint',?)",(fingerprint,));db.execute("insert into runtime values('next_index','0')");db.commit()
resume=int(db.execute("select value from runtime where key='next_index'").fetchone()[0]);count=collections.Counter()
for status,n in db.execute('select status,count(*) from hash_checks group by status'):count[status]=n
m=re.search(r'-h\s+(\S+)\s+-u\s+(\S+)\s+-p\s+(\S+)',Path(a.ipg_config).read_text())
if not m:raise RuntimeError('Cannot read IPG connection settings')
cluster=Cluster([m[1]],auth_provider=PlainTextAuthProvider(m[2],m[3]),connect_timeout=15);session=cluster.connect('ipg_storage');session.default_timeout=a.timeout
info=session.prepare('select ipg from ipg_info where hash=?');report=session.prepare('select accession from ipg_report where ipg=? and src_db=? allow filtering')
insdc={5,6,13,16,17,18};other_known={0,1,2,3,4,7,8,9,10,11,12,14,15,19,20}
def concurrent(query,params):
 while True:
  try:
   result=execute_concurrent_with_args(session,query,params,concurrency=a.concurrency,raise_on_first_error=False)
   failures=[type(v).__name__ for ok,v in result if not ok]
   if failures:raise RuntimeError('IPG lookups failed: '+','.join(failures[:5]))
   return [list(v) for _,v in result]
  except Exception as e:
   print('IPG batch retry',type(e).__name__,str(e)[:200],flush=True);time.sleep(a.retry_delay)
def prepare_batch(batch):
 result=concurrent(info,[(h,) for h in batch]);matched=[];out=[];allpairs=[]
 for h,records in zip(batch,result):
  if not records:out.append((h,None,'no_live_ipg_hash',None,''));continue
  if len(records)!=1:out.append((h,None,'multiple_ipg_hash_rows',None,''));continue
  r=records[0];matched.append((h,r.ipg,None))
 params=[(r[1],code) for r in matched for code in sorted(insdc)]
 groups=concurrent(report,params) if params else []
 for i,(h,ipg,representative) in enumerate(matched):
  records=groups[i*len(insdc):(i+1)*len(insdc)]
  pairs={(r.accession,h) for group in records for r in group if r.accession}
  allpairs.extend(pairs)
  status='mapped' if pairs else 'no_insdc_accession_returned'
  out.append((h,ipg,status,representative,''))
 return out,allpairs
def write_batch(result):
 global count
 out,allpairs=result
 if allpairs:db.executemany('insert or ignore into genbank_accession_sha256 values (?,?)',allpairs)
 db.executemany('insert or ignore into hash_checks (hash,ipg,status,representative,source_codes,lookup_method) values (?,?,?,?,?,?)',[(h,ipg,status,representative,codes,'hash_key_lookup_only') for h,ipg,status,representative,codes in out])
 for row in out:count[row[2]]+=1
def progress(phase,index):
 d={'phase':phase,'modeled_unique_hashes_total':total,'modeled_hashes_completed':index,'hash_status_counts':dict(count),'updated_unix':time.time()};tmp=Path(a.progress+'.partial');tmp.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n');os.replace(tmp,a.progress)
print('Resuming modeled hashes at',resume,'of',total,'with',a.workers,'parallel batches and',a.concurrency,'lookups per batch',flush=True)
with open(a.hashes,'rb') as f, ThreadPoolExecutor(max_workers=a.workers) as pool:
 f.seek(resume*32);index=resume;pending=collections.deque()
 def submit_next():
  raw=f.read(a.batch_size*32)
  if not raw:return False
  batch=[raw[i:i+32] for i in range(0,len(raw),32)]
  if any(len(x)!=32 for x in batch):raise RuntimeError('Incomplete binary hash input')
  pending.append((len(batch),pool.submit(prepare_batch,batch)));return True
 for _ in range(a.workers):
  if not submit_next():break
 while pending:
  size,future=pending.popleft();write_batch(future.result());index+=size;db.execute("update runtime set value=? where key='next_index'",(str(index),));db.commit()
  if index%1000<a.batch_size:progress('modeled_hashes',index);print('Modeled hashes processed',index,'/',total,'statuses',dict(count),flush=True)
  submit_next()
progress('additional_uniprot_hashes',total)
extra=set()
with gzip.open(a.source_mapping,'rt',newline='') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  v=r.get('uniprot_sha256','')
  if v:extra.add(bytes.fromhex(v))
extra=sorted(extra);done=0
for i in range(0,len(extra),a.batch_size):
 batch=[h for h in extra[i:i+a.batch_size] if not db.execute('select 1 from hash_checks where hash=?',(h,)).fetchone()]
 if batch:write_batch(prepare_batch(batch));db.commit();done+=len(batch)
 print('Additional full-UniProt hashes checked',i+len(extra[i:i+a.batch_size]),'/',len(extra),flush=True)
progress('complete',total);print('Complete; additional hashes not previously seen',done,flush=True);cluster.shutdown();db.close()
