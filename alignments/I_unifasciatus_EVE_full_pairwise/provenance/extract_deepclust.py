"""Extract selected proteins from their original BLAST volumes; explicit config."""
import json,csv,sys,importlib.util,hashlib
from pathlib import Path
from Bio import SeqIO
c=json.loads(Path(sys.argv[1]).read_text());full=Path(c['full_run']);o=Path(c['output']);m=json.loads((full/'manifest.json').read_text())
rows=list(csv.DictReader((full/'diamond.with_headers.tsv').open(),delimiter='\t'));wanted={r['sseqid']:int(r['slen']) for r in rows};seqs={};provenance={}
for f in c['verified_fasta_sources']:
 for r in SeqIO.parse(f,'fasta'):
  if r.id in wanted:
   s=str(r.seq);assert len(s)==wanted[r.id]
   if r.id in seqs:assert seqs[r.id]==s
   seqs[r.id]=s;provenance[r.id]={'fasta':f}
spec=importlib.util.spec_from_file_location('reader',c['volume_reader']);vmod=importlib.util.module_from_spec(spec);spec.loader.exec_module(vmod)
for i,vol in enumerate(m['volumes']):
 with (full/('shard_%02d'%i)/'hits.tsv').open() as h: ids={r[1] for r in csv.reader(h,delimiter='\t')}&(set(wanted)-set(seqs))
 if not ids:continue
 v=vmod.Volume(vol['prefix'])
 try:
  for a in ids:
   oid=v.find(a)
   if oid is None:
    at=v.phr.find(a.encode())
    while at>=0:
     lo,hi=0,v.count
     while lo<hi:
      mid=(lo+hi)//2
      if v.u32(v.headers+4*(mid+1))<=at:lo=mid+1
      else:hi=mid
     if v.title(lo)==a:oid=lo;break
     at=v.phr.find(a.encode(),at+1)
   assert oid is not None,a
   assert v.title(oid)==a;s=v.sequence(oid);assert len(s)==wanted[a]
   seqs[a]=s;provenance[a]={'volume':vol['prefix'],'oid':oid}
 finally:v.close()
 print('retrieved',len(seqs),'/',len(wanted),flush=True)
assert set(seqs)==set(wanted),set(wanted)-set(seqs)
f=o/'deepclust_proteins.faa'
with f.open('w') as h:
 for a,s in sorted(seqs.items()):h.write('>'+a+'\n'+s+'\n')
(o/'sequence_extraction.json').write_text(json.dumps({'status':'complete','proteins':len(seqs),'fasta_sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'sources':provenance},indent=2)+'\n')
