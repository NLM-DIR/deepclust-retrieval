"""One experiment: stream project proteins against one user-supplied protein."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import requests
from scripts.deepclust.providers.img.manage_img_restoration import authenticate
p=argparse.ArgumentParser();p.add_argument('--config',type=Path,required=True);a=p.parse_args();c=json.loads(a.config.read_text());out=Path(c['output']);started=time.monotonic()
reference=out/'reference';scratch=out/'scratch';scratch.mkdir(exist_ok=True)
subprocess.run([c['diamond'],'makedb','--in',c['query'],'--db',str(reference)],check=True)
command=[c['diamond'],'blastp','--db',str(reference),'--query','-','--out',str(out/'hits.tsv.partial'),
 c['sensitivity'],'--evalue',str(c['evalue']),'--threads',str(c['threads']),'--max-target-seqs','0',
 '--block-size',str(c['block_size']),'--tmpdir',str(scratch),'--outfmt','6',*c['columns']]
print(json.dumps(dict(command=command)),flush=True)
proc=subprocess.Popen(command,stdin=subprocess.PIPE);md5=hashlib.md5();size=0;records=0;previous=b'\n'
try:
 with requests.get(c['url'],headers=authenticate(Path(c['token_file'])),stream=True,timeout=tuple(c['timeout'])) as r:
  r.raise_for_status()
  for block in r.iter_content(1024*1024):
   md5.update(block);size+=len(block);records+=(previous+block).count(b'\n>');previous=block[-1:]
   proc.stdin.write(block)
 proc.stdin.close();rc=proc.wait()
 if rc:raise RuntimeError('DIAMOND exited '+str(rc))
 if size!=c['source_bytes'] or md5.hexdigest()!=c['source_md5']:raise RuntimeError('Stream source checksum mismatch')
 (out/'hits.tsv.partial').replace(out/'hits.tsv')
 with (out/'hits.tsv').open() as f:hits=sum(1 for _ in f)
 report=dict(source_file=c['source_file'],bytes=size,md5=md5.hexdigest(),proteins_streamed=records,
  hit_rows=hits,seconds=time.monotonic()-started,command=command,columns=c['columns'],full_source_FASTA_retained=False,
  interpretation='Similarity experiment only; does not establish original nucleotide mapping',
  direction='JGI project proteins as queries; supplied 78-aa protein as single-sequence reference')
 (out/'complete.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
except BaseException:
 proc.terminate();proc.wait();raise
