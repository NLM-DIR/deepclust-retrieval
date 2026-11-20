from pathlib import Path
import csv,hashlib,importlib.util,json,shutil,subprocess,sys
from Bio import Phylo,SeqIO
p=Path(sys.argv[1]);c=json.loads((p/'config.json').read_text());repo=Path(c['repository']);target=repo/c['repository_result_path'];receipt=json.loads((p/'complete.json').read_text())
spec=importlib.util.spec_from_file_location('union_plot',p/'add_clustered_nr.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
family={r['accession']:r for r in csv.DictReader((p/'ncbi_family_lineages.tsv').open(),delimiter='\t')};meta=list(csv.DictReader((p/'nr_overlap_and_lineage.tsv').open(),delimiter='\t'));display={}
for r in meta:
 if r['broad_group']=='virus':r['display_lineage']=family[r['accession']]['family_lineage']
 display[r['tree_tip']]=r['display_lineage']
mod.table(p/'nr_overlap_and_lineage.tsv',meta,list(meta[0]))
rows=list(csv.DictReader((p/'protein_source_membership.tsv').open(),delimiter='\t'))
for r in rows:r['display_taxonomy']=display.get(r['protein_id'],'')
mod.table(p/'protein_source_membership.tsv',rows,list(rows[0]));sets={k:{r['protein_id'] for r in rows if r[k]=='1'} for k in 'RDCN'}
before=[(r.id,str(r.seq)) for r in SeqIO.parse(p/'query_anchored.a3m','fasta')];lines=[]
for line in (p/'query_anchored.a3m').read_text().splitlines():
 if line.startswith('>'):
  name=line[1:].split()[0]
  if name in display:line=line.split(' lineage=',1)[0]+' lineage='+display[name]
 lines.append(line)
(p/'query_anchored.a3m').write_text('\n'.join(lines)+'\n');assert before==[(r.id,str(r.seq)) for r in SeqIO.parse(p/'query_anchored.a3m','fasta')]
tree=Phylo.read(p/'query_anchored.tree.nwk','newick');dpi,height=mod.draw_tree(tree,*(sets[k] for k in 'RDCN'),'S_fiordicum_EVE',display,[],p/'query_anchored.tree.png',{r['tree_tip']:family.get(r['accession'],{}).get('family','') for r in meta},c['family_colors'])
tips=tree.get_terminals();query_position=next(i for i,t in enumerate(tips,1) if t.name=='S_fiordicum_EVE');print('Tree rendered; query row',query_position,'of',len(tips),flush=True)
f=p/'README.md';s=f.read_text();s=s.replace("Viral lineage is visible next to the accession, omitting the common prefix **Viruses**.","Accession and taxonomy are displayed on one line. Viral lineages begin at the officially ranked family, obtained from NCBI Taxonomy; unassigned families are labelled explicitly.")
s=s.replace('Each shaded row connects a branch endpoint, four square-marker columns, accession and taxonomy. ', '')
s=s.replace('Every tip has four aligned square-marker columns:', 'Each shaded row connects a branch endpoint, four square-marker columns, accession and taxonomy. Every tip has four aligned square-marker columns:')
s=s.replace('The query is blue.',f'The query has a full-width yellow highlight, a red star and a bold QUERY label; it is row {query_position} of {len(tips)} in the tree.')
s+='\nFamily colors are keyed to the officially ranked NCBI family in `ncbi_family_lineages.tsv`. Accession/taxonomy labels, terminal branches and row guides use matching colors; the figure includes a family legend. Grey means family unassigned, unavailable or nonviral, not shared ancestry. Internal branches are neutral. R/D/C/N square colors retain their separate source meaning.\n'
f.write_text(s)
receipt['plot_pixels']=[round(26*dpi),round(height*dpi)];receipt['query_tree_row']=query_position;receipt['taxonomy_display']={'viral':'official family and subsequent lineage; unassigned family explicitly labelled','nonviral':'organism and broad group','one_line_per_protein':True,'query':'yellow full-width row, red star, bold QUERY label','membership':'four aligned filled/outlined squares with legend','row_linkage':'continuous guide lines and alternating bands'}
receipt['taxonomy_display']['family_colors']=c['family_colors']
receipt['input_sha256'][str(p/'config.json')]=mod.sha(p/'config.json')
receipt['input_sha256'][str(p/'add_clustered_nr.py')]=mod.sha(p/'add_clustered_nr.py');receipt['input_sha256'][str(p/'ncbi_family_lineages.tsv')]=mod.sha(p/'ncbi_family_lineages.tsv')
for name in list(receipt['output_sha256'])+['ncbi_family_lineages.tsv','ncbi_shared_sequence_validation.json']:receipt['output_sha256'][name]=mod.sha(p/name)
(p/'complete.json').write_text(json.dumps(receipt,indent=2)+'\n');combined=json.loads((p/'combined_complete.json').read_text());combined['receipt_sha256']=mod.sha(p/'complete.json');(p/'combined_complete.json').write_text(json.dumps(combined,indent=2)+'\n')
assert not subprocess.check_output(['git','status','--porcelain'],cwd=repo,text=True).strip()
changed=['README.md','query_anchored.tree.png','query_anchored.a3m','nr_overlap_and_lineage.tsv','protein_source_membership.tsv','complete.json','combined_complete.json','ncbi_family_lineages.tsv','ncbi_shared_sequence_validation.json']
for name in changed:shutil.copy2(p/name,target/name)
shutil.copy2(p/'add_clustered_nr.py',target/'provenance/add_clustered_nr.py');shutil.copy2(p/'redraw_once.py',target/'provenance/redraw_once.py');shutil.copy2(p/'config.json',target/'provenance/config.json')
subprocess.run(['git','add','-f',c['repository_result_path']],cwd=repo,check=True);subprocess.run(['git','diff','--cached','--check'],cwd=repo,check=True);subprocess.run(['git','commit','-m','Color tree labels and terminal branches by verified viral family'],cwd=repo,check=True);subprocess.run(['git','push','origin','main'],cwd=repo,check=True)
commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True).strip();(p/'publication.json').write_text(json.dumps({'status':'published','commit':commit,'path':c['repository_result_path']},indent=2)+'\n')
print('Revised figure published',commit,flush=True)
subprocess.run([c['python'],str(p/'build_report_once.py'),str(p/'config.json')],check=True)
