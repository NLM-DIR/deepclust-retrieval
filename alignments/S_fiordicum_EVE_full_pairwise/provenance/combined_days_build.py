"""One-time two-day union, independent first-query alignments and motif filtering."""
import csv,json,hashlib,re,subprocess,sys
from pathlib import Path
from Bio import SeqIO,Phylo

def build_mgnify_extension(config_path):
 """Add supplied proteins to an existing master alignment and rebuild its tree."""
 from Bio.SeqRecord import SeqRecord
 c=json.loads(Path(config_path).read_text());o=Path(c['output']);o.mkdir(parents=True,exist_ok=True)
 old=list(SeqIO.parse(c['base_alignment'],'fasta'))
 query=next(r for r in old if 'role=query' in r.description)
 proteins=list(SeqIO.parse(c['mgnify_proteins'],'fasta'))
 prefix=c.get('protein_id_prefix','Mgnify_');source=c.get('protein_source','MGnify')
 if len({r.id for r in proteins})!=len(proteins):raise ValueError('Duplicate MGnify accessions')
 old_ids={r.id for r in old}
 if any(prefix+r.id in old_ids or r.id in old_ids for r in proteins):raise ValueError('Protein accession already in base alignment')
 query_path=o/'master.faa';target_path=o/'new_mgnify_proteins.faa'
 SeqIO.write([SeqRecord(query.seq,id=query.id,description='')],query_path,'fasta')
 SeqIO.write([SeqRecord(r.seq,id=prefix+r.id,description='') for r in proteins],target_path,'fasta')
 mm=c['mmseqs'];threads=str(c['threads']);query_db=o/'queryDB';target_db=o/'targetDB';result=o/'alnDB';msa=o/'msaDB'
 commands=[[mm,'createdb',str(query_path),str(query_db)],
  [mm,'createdb',str(target_path),str(target_db)],
  [mm,'search',str(query_db),str(target_db),str(result),str(o/'work'),'-e','1e100','--max-seqs',str(len(proteins)),'--prefilter-mode','2','-a','1','--threads',threads],
  [mm,'result2msa',str(query_db),str(target_db),str(result),str(msa),'--msa-format-mode','5','--filter-msa','0','--threads',threads],
  [mm,'unpackdb',str(msa),str(o/'a3m_out'),'--unpack-name-mode','0','--unpack-suffix','.a3m']]
 with (o/'mmseqs.log').open('w') as log:
  for command in commands:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
 added=list(SeqIO.parse(o/'a3m_out'/'0.a3m','fasta'))
 targets={prefix+r.id:str(r.seq).upper() for r in proteins}
 if not added or str(added[0].seq)!=str(query.seq) or {r.id for r in added[1:]}!=set(targets):raise ValueError('Alignment does not contain the requested targets')
 # S_EVE trees retain only proteins with the requested motif at master positions 116–119.
 query_columns=''.join(x for x in str(query.seq) if not x.islower())
 if query_columns[115:119]!='GDNQ':raise ValueError('Unexpected S_EVE master motif')
 second=[]
 if c.get('second_query_alignment'):
  second=[r for r in SeqIO.parse(c['second_query_alignment'],'fasta') if r.id==c['second_query_id']]
  if len(second)!=1 or second[0].id in old_ids:raise ValueError('Expected one distinct second-query alignment')
 decisions=[];rows=[]
 for r in old+added[1:]+second:
  projected=''.join(x for x in str(r.seq) if not x.islower())
  if len(projected)!=len(query_columns):raise ValueError('Alignment width mismatch: '+r.id)
  window=projected[115:119]
  keep=r.id==query.id or 'role=second_query' in r.description.split() or (second and r.id==second[0].id) or re.fullmatch(r'[^-]D[DN][^-]',window) is not None
  decisions.append((r.id,window,int(keep)))
  if keep:rows.append(r)
 with (o/'motif_decisions.tsv').open('w') as f:
  f.write('protein_id\taligned_positions_116_119\tretained\n')
  for identifier,window,keep in decisions:f.write(f'{identifier}\t{window}\t{keep}\n')
 with (o/'query_anchored.a3m').open('w') as a,(o/'fasttree_input.faa').open('w') as tree_input:
  for r in rows:
   sequence=str(r.seq);projected=''.join(x for x in sequence if not x.islower())
   if len(projected)!=len(query.seq):raise ValueError('Alignment width mismatch: '+r.id)
   if r.id in targets and sequence.replace('-','').upper() not in targets[r.id]:raise ValueError('Aligned segment mismatch: '+r.id)
   label=(r.id+' source='+source+' NEW=1' if r.id in targets else r.id+' role=second_query' if second and r.id==second[0].id else r.description)
   a.write('>'+label+'\n'+sequence+'\n');tree_input.write('>'+r.id+'\n'+projected+'\n')
 command=[c['fasttree'],'-nopr','-seed',str(c['seed']),str(o/'fasttree_input.faa')];commands.append(command)
 with (o/'query_anchored.tree.nwk').open('w') as result,(o/'tree.log').open('w') as log:subprocess.run(command,stdout=result,stderr=log,check=True)
 tree=Phylo.read(o/'query_anchored.tree.nwk','newick')
 if {t.name for t in tree.get_terminals()}!={r.id for r in rows}:raise ValueError('Tree and alignment identifiers differ')
 (o/'build_commands.json').write_text(json.dumps(commands,indent=2)+'\n')

if len(sys.argv)==3 and sys.argv[1]=='--mgnify':
 build_mgnify_extension(sys.argv[2]);sys.exit(0)

c=json.loads(Path(sys.argv[1]).read_text());o=Path(c['output']);prefix=c['prefix'];a=Path(c['first_directory']);b=Path(c['second_directory'])
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
canon=lambda x:x[3:] if x.startswith('NR_') else x[8:] if x.startswith('GenBank_') else x
read=lambda p:list(csv.DictReader(Path(p).open(),delimiter='\t'))
def table(name,rows):
 with (o/(prefix+'.'+name+'.tsv')).open('w') as f:
  w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
A={canon(r['protein_id']):r for r in read(a/'protein_source_membership.tsv')};B={canon(r['protein_id']):r for r in read(b/'protein_source_membership.tsv')}
assert len(A)==c['expected_first'] and len(B)==c['expected_second']
first={};sources={}
for filename in c['first_protein_fastas']:
 for r in SeqIO.parse(filename,'fasta'):
  key=canon(r.id)
  if key not in A:continue
  s=str(r.seq)
  if key in first:assert first[key]==s,key
  first[key]=s;sources[key]=filename
second={canon(r.id):str(r.seq) for r in SeqIO.parse(c['second_protein_fasta'],'fasta')};assert set(first)==set(A) and set(second)==set(B)
for key in A.keys()&B.keys():assert first[key]==second[key],key
q1=SeqIO.read(c['first_query'],'fasta');q2=SeqIO.read(c['second_query'],'fasta');q=str(q1.seq);q2s=str(q2.seq);assert q[c['motif_start']-1:c['motif_end']]==c['expected_query_motif']
meta={};seqs={}
for key in sorted(A.keys()|B.keys()):
 original=key in A;row=dict(A[key] if original else B[key]);tip=row['protein_id'];assert tip not in seqs
 row.update(new_day2=int(not original),present_day1=int(original),present_day2=int(key in B),membership_source='day1' if original else 'day2')
 for day,source in [('day1',A),('day2',B)]:
  for flag in 'RDCN':row[day+'_'+flag]=source.get(key,{}).get(flag,'0')
 meta[tip]=row;seqs[tip]=first[key] if original else second[key]
assert q1.id not in seqs and q2.id not in seqs and q1.id!=q2.id
inputfa=o/'alignment_targets.faa'
with inputfa.open('w') as h:
 for key,s in list(seqs.items())+[(q2.id,q2s)]:h.write('>'+key+'\n'+s+'\n')
commands=[]
def run(cmd,log):
 commands.append(cmd);(o/(prefix+'.commands.json')).write_text(json.dumps(commands,indent=2)+'\n')
 with (o/log).open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
db=o/'targets';run([c['diamond'],'makedb','--in',str(inputfa),'--db',str(db),'--threads',str(c['threads'])],'makedb.log')
fields='qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp scovhsp score qseq_gapped sseq_gapped'.split()
run([c['diamond'],'blastp','--query',c['first_query'],'--db',str(db),'--threads',str(c['threads']),'--ultra-sensitive','--swipe','--no-ranking','--evalue',str(c['evalue']),'--max-target-seqs','0','--max-hsps','0','--block-size',str(c['block_size']),'--index-chunks',str(c['index_chunks']),'--dbsize',str(c['full_database_letters']),'--tmpdir',str(o),'--out',str(o/'all_hsps.tsv'),'--outfmt','6',*fields],'diamond.log')
best={};rank=lambda r:(-float(r['bitscore']),-float(r['score']),float(r['evalue']),-int(r['length']))
with (o/'all_hsps.tsv').open() as h:
 for row in csv.DictReader(h,fieldnames=fields,delimiter='\t'):
  key=row['sseqid']
  if key not in best or rank(row)<rank(best[key]):best[key]=row
assert set(best)==set(seqs)|{q2.id},set(seqs)|{q2.id}-set(best)
projected={q1.id:q};decisions=[];kept=set();score_rows=[]
for key,r in best.items():
 target=q2s if key==q2.id else seqs[key];qs,qe,ss,se=map(int,[r['qstart'],r['qend'],r['sstart'],r['send']]);qg=r['qseq_gapped'];sg=r['sseq_gapped']
 assert len(qg)==len(sg) and qg.replace('-','')==q[qs-1:qe] and sg.replace('-','')==target[ss-1:se],key
 s='-'*(qs-1)+''.join(y.lower() if x=='-' else y for x,y in zip(qg,sg))+'-'*(len(q)-qe)
 plain=''.join(x for x in s if not x.islower());assert len(plain)==len(q)
 window=plain[c['motif_start']-1:c['motif_end']];match=bool(re.fullmatch(c['pattern_regex'],window));keep=match or key==q2.id
 projected[key]=s
 row=dict(meta.get(key,dict(protein_id=key,R='0',D='0',C='0',N='0',genbank_hit='0',display_taxonomy='',protein_name='',new_day2=0,present_day1=0,present_day2=1,membership_source='query',**{day+'_'+flag:'0' for day in ['day1','day2'] for flag in 'RDCN'})))
 row.update(role='second_query' if key==q2.id else 'protein',aligned_motif=window,motif_pass=int(match),retained=int(keep),filter_reason='query_exemption' if key==q2.id else 'motif_pass' if match else 'motif_absent_or_gapped')
 decisions.append(row);score_rows.append(dict(r,new_day2=row['new_day2'],retained=int(keep),role=row['role']))
 if keep:kept.add(key)
table('filter_decisions',decisions);table('scores',score_rows)
selected=kept|{q1.id};retained=[r for r in decisions if r['retained']];table('membership',retained)
with (o/(prefix+'.a3m')).open('w') as h:
 for key in [q1.id]+sorted(kept):
  if key==q1.id:note='role=query'
  elif key==q2.id:note='role=second_query motif_exempt=1'
  else:note='role=protein NEW='+str(meta[key]['new_day2'])+' membership_source='+meta[key]['membership_source']+' '+' '.join(k+('+' if meta[key][k]=='1' else '-') for k in 'RDCN')
  h.write('>'+key+' '+note+'\n'+projected[key]+'\n')
with (o/(prefix+'.full_proteins.faa')).open('w') as h:
 for key in [q1.id]+sorted(kept):h.write('>'+key+'\n'+(q if key==q1.id else q2s if key==q2.id else seqs[key])+'\n')
cmd=[c['fasttree'],'-nopr','-seed',str(c['seed'])];commands.append(cmd);(o/(prefix+'.commands.json')).write_text(json.dumps(commands,indent=2)+'\n')
stream=''.join('>'+key+'\n'+''.join(x for x in projected[key] if not x.islower())+'\n' for key in [q1.id]+sorted(kept))
res=subprocess.run(cmd,input=stream,text=True,capture_output=True,check=True);(o/(prefix+'.tree.nwk')).write_text(res.stdout);(o/(prefix+'.tree.log')).write_text(res.stderr)
tree=Phylo.read(o/(prefix+'.tree.nwk'),'newick');tree.ladderize();order=[x.name for x in tree.get_terminals()];assert len(order)==len(selected) and set(order)==selected
records={r.id:r for r in SeqIO.parse(o/(prefix+'.a3m'),'fasta')}
with (o/(prefix+'.a3m')).open('w') as h:
 for key in order:h.write('>'+records[key].description+'\n'+str(records[key].seq)+'\n')
family={}
for folder,members in [(b,B),(a,A)]:
 fam={x['accession']:x['family'] for x in read(folder/'ncbi_family_lineages.tsv')}
 for r in read(folder/'nr_overlap_and_lineage.tsv'):
  key=canon(r['tree_tip']);tip=(A[key] if key in A else B[key])['protein_id'];family[tip]=fam.get(r['accession'],'')
(o/'plot_data.json').write_text(json.dumps(dict(query1=q1.id,query2=q2.id,query_length=len(q),members=retained,families=family,scores={key:float(best[key]['bitscore']) for key in kept}),indent=2)+'\n')
summary=dict(status='inferred',first_proteins=len(A),second_proteins=len(B),shared_accessions=len(A.keys()&B.keys()),new_day2_input=len(B.keys()-A.keys()),union_proteins=len(seqs),retained_proteins=len(kept)-1,retained_day1=sum(r['retained'] and r['role']=='protein' and not r['new_day2'] for r in decisions),retained_new_day2=sum(r['retained'] and r['new_day2'] for r in decisions),excluded_proteins=len(seqs)-(len(kept)-1),query1=q1.id,query2=q2.id,query2_aligned_motif=next(r['aligned_motif'] for r in decisions if r['role']=='second_query'),both_queries_retained=True,tree_tips=len(selected),query_length=len(q),motif_positions=[c['motif_start'],c['motif_end']],pattern=c['pattern_regex'],all_retained_substrings_verified=True,shared_accession_sequences_identical=True,query_rows={key:order.index(key)+1 for key in [q1.id,q2.id]},tree_inferred_anew=True,model='FastTree 2.1.4 JTT+CAT20',seed=c['seed'],source_membership_policy='First-day flags for original/shared proteins; second-day flags for new proteins',score_policy='All bars use first-query exhaustive DIAMOND pairwise bit scores; first query fixed at 1.0',input_sha256={str(p):sha(p) for p in [Path(sys.argv[1]),a/'query_anchored.a3m',a/'protein_source_membership.tsv',b/'protein_source_membership.tsv',Path(c['second_protein_fasta']),Path(c['first_query']),Path(c['second_query'])]+list(map(Path,c['first_protein_fastas']))})
(o/(prefix+'.complete.json')).write_text(json.dumps(summary,indent=2)+'\n');(o/'targets.dmnd').unlink();print(json.dumps(summary,indent=2),flush=True)
