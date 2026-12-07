#!/usr/bin/env python3
"""Retrieve selected LOGAN clusters via indexed remote zstd frames."""
if __package__ in (None,''):
 import sys
 from pathlib import Path
 sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
import argparse,bisect,hashlib,io,json,sqlite3,time
from pathlib import Path
import requests,zstandard
from scripts.deepclust.indexing.probe_parquet_ids import fetch


def digest(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()


def plan(index_path,keys,total):
 rows=[]
 with Path(index_path).open() as f:
  for line in f:
   fields=line.rstrip('\n').split('\t')
   if len(fields)!=2:raise ValueError('Invalid LOGAN frame index')
   rows.append((fields[0],int(fields[1])))
 if rows and rows[-1][0]=='~~~~EOF~~~~':
  if rows[-1][1]!=total:raise ValueError('Invalid LOGAN EOF offset')
  rows.pop()
 names=[a for a,b in rows];offsets=[b for a,b in rows]
 if not rows or names!=sorted(names) or len(set(names))!=len(names) or offsets[0]!=0 or offsets!=sorted(offsets) or offsets[-1]>=total:raise ValueError('Invalid index ordering/offsets')
 frames={}
 for key in keys:
  i=bisect.bisect_right(names,key)-1
  if i<0:raise ValueError('Cluster sorts before first indexed frame: '+key)
  frames.setdefault(i,[]).append(key)
 return [(offsets[i],(offsets[i+1] if i+1<len(rows) else total)-1,selected) for i,selected in sorted(frames.items())]


def fasta_records(handle):
 header=None;seq=[]
 for line in handle:
  line=line.rstrip('\r\n')
  if line.startswith('>'):
   if header is not None:yield header,''.join(seq)
   header=line[1:];seq=[]
  elif header is not None:seq.append(line.strip())
  elif line.strip():raise ValueError('Sequence before FASTA header')
 if header is not None:yield header,''.join(seq)


def run(config_path):
 cfg=json.loads(Path(config_path).read_text());out=Path(cfg['output']);out.mkdir(parents=True,exist_ok=True)
 hits=Path(cfg['hits']);keys=sorted({line.split('\t')[1] for line in hits.read_text().splitlines() if line.strip()})
 if not keys:raise ValueError('No cluster representatives')
 identity={'hits_sha256':digest(hits),'indexes':{name:digest(x['index']) for name,x in cfg['sources'].items()},'sources':cfg['sources'],'keys':len(keys)}
 db=sqlite3.connect(out/'retrieval.sqlite');db.execute('PRAGMA journal_mode=DELETE');db.execute('CREATE TABLE IF NOT EXISTS metadata(key TEXT PRIMARY KEY,value TEXT NOT NULL)');db.execute('CREATE TABLE IF NOT EXISTS frames(source TEXT,start INTEGER,end INTEGER,PRIMARY KEY(source,start))');db.execute('CREATE TABLE IF NOT EXISTS members(cluster TEXT,id TEXT,PRIMARY KEY(cluster,id)) WITHOUT ROWID');db.execute('CREATE TABLE IF NOT EXISTS proteins(cluster TEXT,id TEXT,header TEXT,sequence TEXT,PRIMARY KEY(cluster,id)) WITHOUT ROWID')
 old=db.execute("SELECT value FROM metadata WHERE key='identity'").fetchone();encoded=json.dumps(identity,sort_keys=True)
 if old and old[0]!=encoded:raise ValueError('Input or source identity differs from prior retrieval')
 db.execute("INSERT OR IGNORE INTO metadata VALUES ('identity',?)",(encoded,));db.commit();start_time=time.monotonic()
 for name in ('membership','proteins'):
  src=cfg['sources'][name];frames=plan(src['index'],keys,src['bytes']);print(name,'frames',len(frames),'bytes',sum(e-s+1 for s,e,k in frames),flush=True)
  net={'url':src['url'],'attempts':cfg['attempts'],'timeout_seconds':cfg['timeout_seconds'],'backoff_seconds':cfg['backoff_seconds']}
  with requests.Session() as sess:
   _,current=fetch(sess,net,0,0,total=src['bytes'])
   if current['etag']!=src['etag']:raise ValueError('Source ETag changed: '+name)
   for n,(start,end,selected) in enumerate(frames,1):
    if db.execute('SELECT 1 FROM frames WHERE source=? AND start=?',(name,start)).fetchone():continue
    body,_=fetch(sess,net,start,end,total=src['bytes'],identity=current);wanted=set(selected)
    with db:
     with zstandard.ZstdDecompressor().stream_reader(io.BytesIO(body),read_across_frames=True) as z:
      with io.TextIOWrapper(z,encoding='utf-8') as stream:
       if name=='membership':
        for line in stream:
         fields=line.split()
         if len(fields)!=2:raise ValueError('Malformed membership row')
         cluster,member=fields
         if cluster in wanted:db.execute('INSERT OR IGNORE INTO members VALUES (?,?)',(cluster,member))
       else:
        for header,sequence in fasta_records(stream):
         fields=header.split();labels=[x[3:] for x in fields if x.startswith('CL:')]
         if len(labels)!=1:raise ValueError('Invalid protein cluster label')
         cluster=labels[0]
         if cluster in wanted:
          if not sequence:raise ValueError('Empty protein sequence')
          old=db.execute('SELECT sequence FROM proteins WHERE cluster=? AND id=?',(cluster,fields[0])).fetchone()
          if old and old[0]!=sequence:raise ValueError('Conflicting sequences for '+fields[0])
          db.execute('INSERT OR IGNORE INTO proteins VALUES (?,?,?,?)',(cluster,fields[0],header,sequence))
     db.execute('INSERT INTO frames VALUES (?,?,?)',(name,start,end))
    print(name,'completed',n,'/',len(frames),'elapsed_s',round(time.monotonic()-start_time,1),flush=True)
 missing_clusters=[k for k in keys if not db.execute('SELECT 1 FROM members WHERE cluster=? LIMIT 1',(k,)).fetchone()]
 missing=db.execute('SELECT COUNT(*) FROM members m LEFT JOIN proteins p ON p.cluster=m.cluster AND p.id=m.id WHERE p.id IS NULL').fetchone()[0]
 extra=db.execute('SELECT COUNT(*) FROM proteins p LEFT JOIN members m ON p.cluster=m.cluster AND p.id=m.id WHERE m.id IS NULL').fetchone()[0]
 if missing_clusters or missing or extra:raise ValueError(f'Incomplete mapping: missing clusters={len(missing_clusters)}, missing proteins={missing}, unlisted proteins={extra}')
 fasta=out/'selected_members.faa';mapping=out/'selected_members.tsv';partial_fasta=out/'selected_members.faa.partial';partial_mapping=out/'selected_members.tsv.partial'
 if any(p.exists() for p in (fasta,mapping,partial_fasta,partial_mapping)):raise FileExistsError('Final or partial output exists')
 count=0
 with partial_fasta.open('x') as fa,partial_mapping.open('x') as tsv:
  tsv.write('cluster\tmember\n')
  for cluster,member,header,sequence in db.execute('SELECT cluster,id,header,sequence FROM proteins ORDER BY cluster,id'):
   fa.write('>'+header+'\n'+sequence+'\n');tsv.write(cluster+'\t'+member+'\n');count+=1
 partial_fasta.replace(fasta);partial_mapping.replace(mapping)
 receipt={'status':'complete','clusters':len(keys),'members':count,'missing_clusters':0,'missing_proteins':0,'unlisted_proteins':0,'inputs':identity,'outputs':{'fasta':{'path':str(fasta),'sha256':digest(fasta)},'mapping':{'path':str(mapping),'sha256':digest(mapping)}},'seconds':round(time.monotonic()-start_time,1)}
 (out/'retrieval_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');db.close();print('COMPLETE',len(keys),'clusters',count,'members',flush=True)


if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);run(p.parse_args().config)
