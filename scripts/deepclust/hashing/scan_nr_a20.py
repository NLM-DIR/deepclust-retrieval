#!/usr/bin/env python3
"""Stream NR FASTA through the existing A20 helper and retain every defline accession."""
import argparse, gzip, json, os, re, subprocess
from pathlib import Path

p=argparse.ArgumentParser();p.add_argument('--volumes',required=True,type=Path);p.add_argument('--output',required=True,type=Path);p.add_argument('--blastdbcmd',required=True);p.add_argument('--helper',required=True);p.add_argument('--task',required=True,type=int);p.add_argument('--per-task',required=True,type=int);p.add_argument('--entry',required=True);p.add_argument('--snapshot',required=True,type=Path);a=p.parse_args()
volumes=json.loads(a.volumes.read_text()); selected=volumes[(a.task-1)*a.per_task:a.task*a.per_task]
if not selected: raise ValueError('No volumes for task')
a.output.mkdir(exist_ok=True)
final=a.output/f'nr_a20_{a.task:03d}.tsv.gz';partial=a.output/(final.name+'.partial');receipt=a.output/f'nr_a20_{a.task:03d}.json'
if final.exists() or partial.exists() or receipt.exists():raise FileExistsError('Task output already exists')
snapshot=json.loads(a.snapshot.read_text())
def check_volume(vol):
 for f in snapshot[vol]:
  st=Path(f['path']).stat()
  if st.st_size!=f['size'] or st.st_mtime_ns!=f['mtime_ns']:raise ValueError('NR volume changed: '+f['path'])
records=aliases=0; identity=bytes(range(256)).hex()
with gzip.open(partial,'wt',encoding='ascii',newline='') as out:
 for vol in selected:
  check_volume(vol)
  metadata=json.loads(subprocess.check_output([a.blastdbcmd,'-db',vol,'-dbtype','prot','-metadata'],universal_newlines=True)) if a.entry=='all' else None
  counts=a.output/f'helper_{a.task:03d}.json'
  if counts.exists():raise FileExistsError(counts)
  seq=subprocess.Popen([a.blastdbcmd,'-db',vol,'-dbtype','prot','-entry',a.entry,'-outfmt','%f'],stdout=subprocess.PIPE)
  helper=subprocess.Popen([a.helper,identity,str(counts)],stdin=seq.stdout,stdout=subprocess.PIPE,universal_newlines=True,encoding='ascii');seq.stdout.close()
  defs=subprocess.Popen([a.blastdbcmd,'-db',vol,'-dbtype','prot','-entry',a.entry,'-outfmt','%o\t%a'],stdout=subprocess.PIPE,universal_newlines=True,encoding='ascii')
  rows=iter(defs.stdout); row=next(rows,None); n=0
  for h in helper.stdout:
   digest=h.strip()
   if not re.fullmatch('[0-9a-f]{64}',digest): raise ValueError('Invalid hash')
   if row is None or int(row.split('\t',1)[0])!=n:raise ValueError('Defline/OID mismatch in '+vol+' OID '+str(n))
   while row is not None:
    oid,acc=row.rstrip('\n').split('\t',1)
    if int(oid)!=n:break
    if not acc or acc=='N/A' or '\t' in acc:raise ValueError('Invalid accession')
    out.write(digest+'\t'+acc+'\n');aliases+=1;row=next(rows,None)
   n+=1
  codes=[x.wait() for x in (helper,seq,defs)]
  if row is not None or any(codes):raise RuntimeError('Incomplete stream for '+vol+': '+str(codes))
  if json.loads(counts.read_text())['sequences']!=n:raise ValueError('Hash count mismatch')
  if metadata is not None and metadata['number-of-sequences']!=n:raise ValueError('NR volume sequence count mismatch')
  check_volume(vol)
  counts.unlink();records+=n
  print(json.dumps({'volume':vol,'sequence_records':n,'records_total':records,'accessions_total':aliases}),flush=True)
os.replace(partial,final)
receipt.write_text(json.dumps({'status':'complete','volumes':selected,'sequence_records':records,'accession_rows':aliases,'output':str(final),'bytes':final.stat().st_size})+'\n')
