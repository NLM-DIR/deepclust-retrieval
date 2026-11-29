#!/usr/bin/env python3
"""Build GenBank protein accession-to-A20 table for the supplied BFVD hashes."""
import argparse,collections,collections.abc,csv,ctypes,gzip,json,os,re,shlex,sqlite3,sys,time
from pathlib import Path
p=argparse.ArgumentParser()
for n in ('hashes','source-mapping','database','progress','native','repo','driver','six','ipg-config'):p.add_argument('--'+n,required=True)
for n in ('batch-size','concurrency','timeout','retry-delay'):p.add_argument('--'+n,type=int,required=True)
a=p.parse_args()
if min(a.batch_size,a.concurrency,a.timeout,a.retry_delay)<1:raise ValueError('Invalid runtime settings')
for n in ('Mapping','MutableMapping','Sequence','MutableSet','Set','Iterable','Callable'):
 if not hasattr(collections,n):setattr(collections,n,getattr(collections.abc,n))
sys.path[:0]=[a.repo,a.driver,a.six]
import pyarrow as pa
from scripts.deepclust.hashing.hash_all_deepclust import load_native,hashes
from scripts.deepclust.hashing.protein_alphabets import translation_table
from cassandra.cluster import Cluster
from cassandra.auth import PlainTextAuthProvider
from cassandra.concurrent import execute_concurrent_with_args
lib=load_native(a.native);alphabet=ctypes.create_string_buffer(translation_table(10))
def ident(p):
 s=Path(p).stat();return {'path':p,'size':s.st_size,'mtime_ns':s.st_mtime_ns}
fingerprint=json.dumps({'hashes':ident(a.hashes),'source_mapping':ident(a.source_mapping),'native':ident(a.native)},sort_keys=True)
if Path(a.hashes).stat().st_size%32:raise RuntimeError('Input is not a binary SHA-256 table')
total=Path(a.hashes).stat().st_size//32
db=sqlite3.connect(a.database,timeout=60);db.execute('PRAGMA journal_mode=WAL');db.executescript('''
CREATE TABLE IF NOT EXISTS hash_checks(hash BLOB PRIMARY KEY, ipg INTEGER, status TEXT NOT NULL, representative TEXT, source_codes TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS genbank_sha256(protein_accession TEXT NOT NULL,sha256 BLOB NOT NULL,src_db INTEGER NOT NULL,gb_state INTEGER NOT NULL,ipg INTEGER NOT NULL,PRIMARY KEY(protein_accession,sha256,src_db,gb_state,ipg)) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS unclassified_accessions(protein_accession TEXT NOT NULL,sha256 BLOB NOT NULL,src_db INTEGER NOT NULL,gb_state INTEGER NOT NULL,ipg INTEGER NOT NULL,PRIMARY KEY(protein_accession,sha256,src_db,gb_state,ipg)) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS runtime(key TEXT PRIMARY KEY,value TEXT NOT NULL);
''')
x=db.execute("select value from runtime where key='fingerprint'").fetchone()
if x and x[0]!=fingerprint:raise RuntimeError('Input files changed since checkpoint')
if not x:
 db.execute("insert into runtime values('fingerprint',?)",(fingerprint,));db.execute("insert into runtime values('next_index','0')");db.commit()
resume=int(db.execute("select value from runtime where key='next_index'").fetchone()[0]);count=collections.Counter()
for status,n in db.execute('select status,count(*) from hash_checks group by status'):count[status]=n
m=re.search(r'-h\s+(\S+)\s+-u\s+(\S+)\s+-p\s+(\S+)',Path(a.ipg_config).read_text())
if not m:raise RuntimeError('Cannot read IPG connection settings')
cluster=Cluster([m[1]],auth_provider=PlainTextAuthProvider(m[2],m[3]),connect_timeout=15);session=cluster.connect('ipg_storage');session.default_timeout=a.timeout
info=session.prepare('select accession,ipg,length,sequence from ipg_info where hash=?');report=session.prepare('select accession,src_db,gb_state from ipg_report where ipg=?')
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
def run_batch(batch):
 global count
 result=concurrent(info,[(h,) for h in batch]);matched=[];out=[]
 for h,records in zip(batch,result):
  if not records:out.append((h,None,'no_live_ipg_hash',None,''));continue
  if len(records)!=1:out.append((h,None,'multiple_ipg_hash_rows',None,''));continue
  r=records[0]
  try:
   seq=bytes(r.sequence).decode('ascii');actual,_=hashes(lib,pa.array([seq],type=pa.string()),alphabet)
  except Exception as e:out.append((h,r.ipg,'stored_sequence_validation_error',r.accession,''));continue
  if actual!=h or len(seq)!=r.length:out.append((h,r.ipg,'stored_sequence_mismatch',r.accession,''));continue
  matched.append((h,r.ipg,r.accession))
 groups=concurrent(report,[(r[1],) for r in matched]) if matched else []
 for (h,ipg,representative),records in zip(matched,groups):
  counts=collections.Counter();pairs=set();unknown=set()
  for r in records:
   code=r.src_db if r.src_db is not None else -1;state=r.gb_state if r.gb_state is not None else -1;acc=r.accession or ''
   counts[code]+=1
   if not acc:continue
   if code in insdc:pairs.add((acc,h,code,state,ipg))
   elif code not in other_known:unknown.add((acc,h,code,state,ipg))
  if pairs:db.executemany('insert or ignore into genbank_sha256 values (?,?,?,?,?)',pairs)
  if unknown:db.executemany('insert or ignore into unclassified_accessions values (?,?,?,?,?)',unknown)
  status='mapped' if pairs else ('no_group_rows' if not records else 'no_insdc_protein_in_group')
  out.append((h,ipg,status,representative,json.dumps(dict(counts),sort_keys=True)))
 db.executemany('insert or ignore into hash_checks values (?,?,?,?,?)',out)
 for row in out:count[row[2]]+=1
def progress(phase,index):
 d={'phase':phase,'modeled_unique_hashes_total':total,'modeled_hashes_completed':index,'hash_status_counts':dict(count),'updated_unix':time.time()};tmp=Path(a.progress+'.partial');tmp.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n');os.replace(tmp,a.progress)
print('Resuming modeled hashes at',resume,'of',total,'with',a.concurrency,'concurrent lookups',flush=True)
with open(a.hashes,'rb') as f:
 f.seek(resume*32);index=resume
 while index<total:
  raw=f.read(a.batch_size*32);batch=[raw[i:i+32] for i in range(0,len(raw),32)]
  if not batch or any(len(x)!=32 for x in batch):raise RuntimeError('Incomplete binary hash input')
  run_batch(batch);index+=len(batch);db.execute("update runtime set value=? where key='next_index'",(str(index),));db.commit()
  if index%1000<a.batch_size:progress('modeled_hashes',index);print('Modeled hashes processed',index,'/',total,'statuses',dict(count),flush=True)
progress('additional_uniprot_hashes',total)
extra=set()
with gzip.open(a.source_mapping,'rt',newline='') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  v=r.get('uniprot_sha256','')
  if v:extra.add(bytes.fromhex(v))
extra=sorted(extra);done=0
for i in range(0,len(extra),a.batch_size):
 batch=[h for h in extra[i:i+a.batch_size] if not db.execute('select 1 from hash_checks where hash=?',(h,)).fetchone()]
 if batch:run_batch(batch);db.commit();done+=len(batch)
 print('Additional full-UniProt hashes checked',i+len(extra[i:i+a.batch_size]),'/',len(extra),flush=True)
progress('complete',total);print('Complete; additional hashes not previously seen',done,flush=True);cluster.shutdown();db.close()
