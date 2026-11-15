"""One-time shard-19 suffix probe. Original run and tables are never modified."""
import sys,json,pathlib,time,subprocess,hashlib,socket,gzip,statistics,datetime
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
cfg=json.loads(pathlib.Path(sys.argv[1]).read_text());out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True)
assert socket.getfqdn()==cfg['source_host']
assert not (out/'complete.json').exists() and not (out/'hits.tbl').exists()
start=time.monotonic();source=pathlib.Path(cfg['source']['path']);st=source.stat();assert (st.st_size,st.st_mtime_ns)==(cfg['source']['bytes'],cfg['source']['mtime_ns'])
original=json.loads((pathlib.Path(cfg['source_run'])/f"shard_{cfg['task']:03d}.status.json").read_text())
cmd=list(cfg['source_search_command']);model=pathlib.Path(cmd[-2])
for suffix,digest in original['model_storage']['verified_sha256'].items():
 p=model.parent/suffix;assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
pf=pq.ParquetFile(source,pre_buffer=False)
for option,name in [('--tblout','hits.tbl'),('--domtblout','domains.tbl')]:cmd[cmd.index(option)+1]=str(out/name)
run=dict(stage='running',started=datetime.datetime.now().astimezone().isoformat(),host=socket.getfqdn(),start_accession=cfg['start_accession'],requested_proteins=cfg['first_phase_proteins'],command=cmd,configuration=str(pathlib.Path(sys.argv[1]).resolve()),preparation_seconds=time.monotonic()-start)
(out/'status.json').write_text(json.dumps(run,indent=2)+'\n');scan_start=time.monotonic();count=excluded=0;lengths=[];digest=hashlib.sha256();last_report=scan_start;cursor=None
with (out/'stderr.log').open('wb') as err,gzip.open(out/'input_ids.tsv.gz','wt') as ids:
 ids.write('protein_id\tcluster_id\tlength\n')
 proc=subprocess.Popen(['/usr/bin/time','-v','-o',str(out/'resources.txt')]+cmd,stdin=subprocess.PIPE,stdout=subprocess.DEVNULL,stderr=err)
 try:
  stop=False
  for gidx,(group,keys) in enumerate(cfg['candidates']):
   table=pf.read_row_group(group,columns=['f0','f1','f2'],use_threads=False);table=table.filter(pc.is_in(table['f2'],value_set=pa.array(keys)));start_row=cfg['checkpoint']['filtered_row_index'] if gidx==0 else 0
   vals=table.slice(start_row).to_pydict()
   for j,(protein,sequence,cluster) in enumerate(zip(vals['f0'],vals['f1'],vals['f2']),start_row):
    assert protein is not None and sequence is not None and cluster is not None
    if count==0 and excluded==0:assert protein==cfg['start_accession']
    if len(sequence)>cfg['length_limit']:excluded+=1;continue
    data=('>'+protein+' cluster_id='+cluster+'\n'+sequence+'\n').encode();proc.stdin.write(data);digest.update(data);ids.write(f'{protein}\t{cluster}\t{len(sequence)}\n');count+=1;lengths.append(len(sequence));last_accession=protein;cursor=dict(candidate_index_relative=gidx,parquet_row_group=group,next_filtered_row=j+1)
    if time.monotonic()-last_report>=30:
     run.update(proteins_sent=count,elapsed_seconds=time.monotonic()-scan_start,last_accession=protein);(out/'status.json').write_text(json.dumps(run,indent=2)+'\n');last_report=time.monotonic()
    if cfg['first_phase_proteins'] is not None and count==cfg['first_phase_proteins']:stop=True;break
   if stop:break
  proc.stdin.close();returncode=proc.wait();elapsed=time.monotonic()-scan_start
  assert returncode==0,returncode
  assert cfg['first_phase_proteins'] is None or count==cfg['first_phase_proteins'],count
 except BaseException:
  if proc.poll() is None:proc.terminate();proc.wait()
  raise
for name in ['hits','domains']:
 p=out/(name+'.tbl');rows=0;ok=False;sha=hashlib.sha256()
 with p.open('rb') as f:
  for line in f:
   sha.update(line);ok=ok or line.strip()==b'# [ok]'
   rows+=bool(line.strip()) and not line.startswith(b'#')
 assert ok
 run[name+'_rows']=rows;run[name+'_sha256']=sha.hexdigest()
run.update(stage=('complete_suffix' if cfg['first_phase_proteins'] is None else 'complete_probe_awaiting_speed_decision'),completed=datetime.datetime.now().astimezone().isoformat(),proteins_sent=count,elapsed_seconds=elapsed,proteins=count,excluded_length=excluded,last_accession=last_accession,scan_seconds=elapsed,proteins_per_second=count/elapsed,input_stream_sha256=digest.hexdigest(),input_residues=sum(lengths),mean_protein_length=statistics.mean(lengths),median_protein_length=statistics.median(lengths),continuation_cursor=cursor,original_untouched=True)
(out/'complete.json').write_text(json.dumps(run,indent=2)+'\n');(out/'status.json').write_text(json.dumps(run,indent=2)+'\n');print(json.dumps(run,indent=2))
