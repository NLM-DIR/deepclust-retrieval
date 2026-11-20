"""One-time union tree and accession-based intersection of R, D, C and N hit sets."""
from pathlib import Path
import collections,csv,gzip,hashlib,json,math,subprocess,sys,textwrap,time
import xml.etree.ElementTree as ET
from Bio import SeqIO,Phylo
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(p,rows,fields):
 with p.open('w') as h:
  w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def rank(r):return (-float(r['bitscore']),-float(r['score']),float(r['evalue']),-int(r['length']))

def ncbi_protein_names(config):
 """Read official names from cached GenPept XML, preferring the full-NR record."""
 names={}
 for key in ['clustered_nr','full_nr']:
  source=Path(config[key])/'protein_records.xml.gz'
  with gzip.open(source,'rb') as handle:
   root=ET.parse(handle).getroot()
  for record in root:
   accession=record.findtext('GBSeq_accession-version')
   products=[q.findtext('GBQualifier_value') for feature in record.findall('./GBSeq_feature-table/GBFeature') if feature.findtext('GBFeature_key')=='Protein' for q in feature.findall('./GBFeature_quals/GBQualifier') if q.findtext('GBQualifier_name')=='product' and q.findtext('GBQualifier_value')]
   definition=record.findtext('GBSeq_definition') or ''
   organism=record.findtext('GBSeq_organism') or ''
   if products:
    name=products[0];field='Protein/product'
   else:
    name=definition;field='GBSeq_definition'
    suffix=' ['+organism+']'
    if name.endswith(suffix):name=name[:-len(suffix)]
   names[accession]={'protein_name':' '.join(name.split()),'protein_definition':definition,'protein_name_source':key+':'+field}
 return names

def hit_bit_scores(folder):
 """Use the recorded full DeepClust hit, or the selected NCBI-only HSP."""
 scores={}
 for filename,id_field in [('protein_membership_and_scores.tsv','sseqid'),('nr_added_alignment_scores.tsv','tree_tip')]:
  with (Path(folder)/filename).open() as handle:
   for row in csv.DictReader(handle,delimiter='\t'):
    key=row[id_field];value=float(row['bitscore'])
    if key in scores:raise ValueError('Duplicate score ID: '+key)
    if not math.isfinite(value):raise ValueError('Nonfinite bit score: '+key)
    scores[key]=value
 return scores

def draw_tree(tree,R,D,C,N,query_id,display,prefix,output,family_by_tip=None,family_colors=None,protein_names=None,bit_scores=None,figure_title=None,query_length=None):
 from matplotlib.lines import Line2D
 from matplotlib.patches import Rectangle
 family_by_tip=family_by_tip or {};family_colors=family_colors or {};protein_names=protein_names or {}
 tip_color=lambda name: family_colors.get(family_by_tip.get(name,''),'#59636D')
 tree.ladderize();tips=tree.get_terminals();depth=tree.depths();maxx=max(depth.values());labelx=maxx*1.025
 if bit_scores is None or set(bit_scores)!={t.name for t in tips if t.name!=query_id}:raise ValueError('Exactly one bit score required for each non-query tip')
 score_min=min(bit_scores.values());score_max=max(bit_scores.values())
 if score_max<=score_min:raise ValueError('Min-max normalization requires a nonzero score range')
 strengths={key:(value-score_min)/(score_max-score_min) for key,value in bit_scores.items()}
 labels={};ys={};y=0
 sets={'R':R,'D':D,'C':C,'N':N};palette={'R':'#009E73','D':'#0072B2','C':'#E69F00','N':'#CC79A7'}
 for t in tips:
  if t.name==query_id:label='▶ QUERY: '+t.name+' ◀'
  else:label=('★ ' if t.name not in R else '')+t.name+('  [GenBank]' if t.name in C|N else '')
  if t.name in display:label+=' — '+display[t.name]
  if protein_names.get(t.name):label+=' — '+protein_names[t.name]
  labels[t.name]=label;n=label.count('\n')+1;ys[t]=y+(n-1)/2;y+=n+.3
 for t in tree.get_nonterminals(order='postorder'):ys[t]=(ys[t.clades[0]]+ys[t.clades[-1]])/2
 height=max(12,y*.17+4.6);fig=plt.figure(figsize=(29,height));bottom=1/height;plotheight=1-5.6/height
 ax=fig.add_axes([.035,bottom,.225,plotheight]);marks=fig.add_axes([.275,bottom,.05,plotheight]);strength_ax=fig.add_axes([.345,bottom,.06,plotheight]);labels_ax=fig.add_axes([.42,bottom,.57,plotheight])
 for axis in [ax,marks,strength_ax,labels_ax]:axis.set_facecolor('none')
 for row_index,t in enumerate(tips):
  center=bottom+plotheight*(y-ys[t])/(y+1);bandheight=plotheight*1.3/(y+1)
  shade='#FFE680' if t.name==query_id else ('#EEF3F7' if row_index%2==0 else '#FFFFFF')
  fig.add_artist(Rectangle((.035,center-bandheight/2),.955,bandheight,transform=fig.transFigure,facecolor=shade,edgecolor='none',zorder=-10))
  start=.035+.225*(depth[t]+maxx*.015)/(labelx+maxx*.015)
  fig.add_artist(Line2D([start,.332],[center,center],transform=fig.transFigure,color=tip_color(t.name),alpha=.5,linewidth=.45,zorder=-5))
 query_tip=next(t for t in tips if t.name==query_id)
 for axis in [ax,marks,strength_ax,labels_ax]:axis.axhspan(ys[query_tip]-.6,ys[query_tip]+.6,color='#FFE680',zorder=0)
 for t in tree.find_clades():
  if t.clades:
   ax.plot([depth[t]]*2,[ys[t.clades[0]],ys[t.clades[-1]]],color='#6c7880',lw=.65)
   for child in t.clades:ax.plot([depth[t],depth[child]],[ys[child]]*2,color='#C5162E' if child.name==query_id else (tip_color(child.name) if child.is_terminal() else '#6c7880'),lw=2 if child.name==query_id else .75)
 for t in tips:
  labels_ax.text(0,ys[t],labels[t.name],va='center',ha='left',fontfamily='DejaVu Sans Mono',fontsize=10.5 if t.name==query_id else 8,fontweight='bold' if t.name==query_id else 'normal',color='#A4001D' if t.name==query_id else tip_color(t.name),clip_on=False,linespacing=1.3)
  if t.name==query_id:ax.scatter(depth[t],ys[t],s=130,marker='*',color='#C5162E',edgecolors='white',linewidths=.5,zorder=5)
  if t.name==query_id:
   strength_ax.barh(ys[t],1,height=.70,color='#C5162E',edgecolor='none',zorder=2)
  else:
   strength_ax.barh(ys[t],1,height=.70,color='#DDE4EA',edgecolor='none',zorder=1)
   strength_ax.barh(ys[t],strengths[t.name],height=.70,color='#355E7C',edgecolor='none',zorder=2)
   strength_ax.plot([strengths[t.name]]*2,[ys[t]-.35,ys[t]+.35],color='#213C50',lw=.65,zorder=3)
  if t.name!=query_id:
   for i,(key,group) in enumerate(sets.items()):
    present=t.name in group
    marks.scatter(i,ys[t],s=42,marker='s',facecolors=palette[key] if present else 'white',edgecolors=palette[key] if present else '#b7c1c8',linewidths=.75,zorder=3)
 ax.set_xlim(-maxx*.015,labelx);ax.set_ylim(y,-1);ax.set_yticks([]);ax.set_xlabel('Estimated substitutions per site',fontsize=10)
 for side in ['top','right','left']:ax.spines[side].set_visible(False)
 marks.set_xlim(-.55,3.55);marks.set_ylim(y,-1);marks.set_xticks(range(4),list(sets));marks.xaxis.tick_top();marks.tick_params(axis='x',length=0,pad=9,labelsize=11);marks.set_yticks([])
 for tick,key in zip(marks.get_xticklabels(),sets):tick.set_color(palette[key]);tick.set_fontweight('bold')
 for spine in marks.spines.values():spine.set_visible(False)
 strength_ax.set_xlim(0,1);strength_ax.set_ylim(y,-1);strength_ax.set_yticks([])
 strength_ax.set_xticks([0,.5,1],['0','0.5','1']);strength_ax.xaxis.tick_top();strength_ax.tick_params(axis='x',length=0,pad=9,labelsize=9)
 for spine in strength_ax.spines.values():spine.set_visible(False)
 strength_ax.annotate('HIT STRENGTH',xy=(.5,1),xycoords='axes fraction',xytext=(0,25),textcoords='offset points',fontsize=9,ha='center',va='bottom',color='#355E7C')
 labels_ax.set_xlim(0,1);labels_ax.set_ylim(y,-1);labels_ax.axis('off')
 labels_ax.annotate('ACCESSION / LINEAGE / PROTEIN NAME',xy=(0,1),xycoords='axes fraction',xytext=(0,9),textcoords='offset points',fontsize=10,color='#596b78',va='bottom')
 fig.text(.035,1-.25/height,figure_title or 'Query — DeepClust, ClusteredNR and full NR',fontsize=19,weight='bold',va='top',color='#182c3b')
 fig.text(.035,1-.68/height,f'{len(R|D|C|N):,} unique proteins + query; R={len(R):,}, D={len(D):,}, C={len(C):,}, N={len(N):,}. Full NR ∩ full DeepClust: {len(N&D):,}.',fontsize=12,va='top',color='#425463')
 descriptions={'R':'R — representative-derived hits','D':'D — full DeepClust hits','C':'C — ClusteredNR hits','N':'N — full NR hits'}
 handles=[Line2D([],[],marker='s',markersize=9,linestyle='None',markerfacecolor=palette[k],markeredgecolor=palette[k],label=descriptions[k]) for k in sets]
 handles.append(Line2D([],[],marker='s',markersize=9,linestyle='None',markerfacecolor='white',markeredgecolor='#b7c1c8',label='Outlined square — absent'))
 fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.03,1-1.05/height),ncol=5,frameon=False,fontsize=10,handletextpad=.55,columnspacing=2)
 fig.text(.035,1-1.57/height,'Filled square = present. Each row has four aligned membership cells. GenBank includes overlaps; ★ = outside R. Query has no membership cells.',fontsize=10,va='top',color='#425463')
 fig.text(.035,1-1.95/height,'Viral lineage starts at family; nonviral labels show organism and broad group. Cached NCBI protein names follow the lineage.',fontsize=10,va='top',color='#425463')
 fig.text(.035,1-2.33/height,f'QUERY: yellow row and red star; row {tips.index(query_tip)+1:,} of {len(tips):,}, approximately {100*ys[query_tip]/y:.0f}% down. Unrooted; {query_length} query positions.',fontsize=10,va='top',color='#425463')
 family_handles=[Line2D([],[],color=color,lw=3,label=family) for family,color in family_colors.items()]
 family_handles.append(Line2D([],[],color='#59636D',lw=3,label='Family unassigned / unavailable / nonviral'))
 fig.legend(handles=family_handles,loc='upper left',bbox_to_anchor=(.03,1-2.75/height),ncol=4,frameon=False,fontsize=11,columnspacing=2)
 fig.text(.035,1-3.45/height,'Family colors: accession/taxonomy text, terminal branches and row guides. Grey does not imply a shared family. R/D/C/N colors encode sources only.',fontsize=10,va='top',color='#425463')
 fig.text(.035,1-3.79/height,f'Hit strength = (bit score − {score_min:g}) / ({score_max:g} − {score_min:g}); 0 = weakest, 1 = strongest. One global scale; query fixed at 1.0 (reference).',fontsize=10,va='top',color='#355E7C')
 dpi=min(150,60000/height);fig.savefig(output,dpi=dpi,facecolor='white');plt.close(fig)
 return dpi,height

def main(config):
 c=json.loads(config.read_text());o=Path(c['output']);nrfull=Path(c['full_nr']);deadline=time.time()+c['nr_metadata_wait_seconds']
 while not (nrfull/'metadata_complete.json').exists():
  if time.time()>deadline:raise TimeoutError('Full NR metadata not ready; inspect remote_nr/metadata.log')
  time.sleep(c['nr_metadata_poll_seconds'])
 original=json.loads((o/'complete.json').read_text());assert original['status']=='complete' and 'ncbi_union' not in original
 query=SeqIO.read(c['query'],'fasta');q=str(query.seq)
 a3m=[(r.id,str(r.seq)) for r in SeqIO.parse(o/'query_anchored.a3m','fasta')]
 assert sha(o/'query_anchored.a3m')==original['output_sha256']['query_anchored.a3m']
 D={a for a,s in a3m if a!=query.id};assert len(D)==original['full_proteins']
 with Path(c['reference_membership']).open() as h:
  R={r['protein_id'] for r in csv.DictReader(h,delimiter='\t') if r['R']=='1'}
 assert R<=D, 'This completed-query procedure requires all R proteins in D; investigate missing IDs before making a union'
 inputs_reference=Path(c['reference_membership'])
 base=D|R;accession_to_tip={a[3:]:a for a in base if a.startswith('NR_')}
 hits={};source_hits={};metadata={};sequences={};inputs=[];all_remote_rows=[]
 for source,folder in [('C',Path(c['clustered_nr'])),('N',nrfull)]:
  rc=json.loads((folder/'config.json').read_text());rr=json.loads((folder/'complete.json').read_text());sv=json.loads((folder/'sequence_validation.json').read_text())
  assert rr['status']==sv['status']=='complete' and sha(folder/'hits.tsv')==rr['sha256']
  assert sha(folder/'hit_proteins.faa')==sv['fasta_sha256']
  inputs.extend(folder/x for x in ['config.json','complete.json','hits.tsv','protein_metadata.tsv','sequence_validation.json'])
  for r in SeqIO.parse(folder/'hit_proteins.faa','fasta'):
   key=r.id
   if key.startswith('pdb|'):
    z=key.split('|');key=z[1]+'_'+z[2]
   if key in sequences:assert sequences[key]==str(r.seq),key
   sequences[key]=str(r.seq)
  metadata.update({r['accession']:r for r in csv.DictReader((folder/'protein_metadata.tsv').open(),delimiter='\t')})
  per_source={}
  for r in csv.DictReader((folder/'hits.tsv').open(),fieldnames=rc['columns'],delimiter='\t'):
   if float(r['evalue'])>=10:continue
   a=r['saccver'];r=dict(r,search_source=source)
   if a not in per_source or rank(r)<rank(per_source[a]):per_source[a]=r
   if a not in hits or rank(r)<rank(hits[a]):hits[a]=r
   all_remote_rows.append({k:v for k,v in r.items() if k!='stitle'})
  source_hits[source]=per_source
 remote_columns=[k for k in rc['columns'] if k!='stitle']+['search_source']
 table(o/'ncbi_search_alignments.tsv',all_remote_rows,remote_columns)
 viral=[[x.strip() for x in metadata[a]['taxonomy_lineage'].split(';')] for a in hits if metadata[a]['taxonomy_lineage'].startswith('Viruses')];prefix=[]
 for levels in zip(*viral):
  if len(set(levels))!=1:break
  prefix.append(levels[0])
 display={};new=set();records=[];accession_to_union={};chosen_rows=[]
 protein_metadata=ncbi_protein_names(c)
 inputs.extend(Path(c[key])/'protein_records.xml.gz' for key in ['clustered_nr','full_nr'])
 family_file=o/'ncbi_family_lineages.tsv'
 families={r['accession']:r['family_lineage'] for r in csv.DictReader(family_file.open(),delimiter='\t')}
 inputs.append(family_file)
 for a,r in sorted(hits.items(),key=lambda x:(rank(x[1]),x[0])):
  m=metadata[a];lineage=[x.strip() for x in m['taxonomy_lineage'].split(';')];group=lineage[0]
  if group=='Viruses':label=families[a];broad='virus'
  else:
   broad='fungus' if 'Fungi' in lineage else ('animal' if 'Metazoa' in lineage else ('plant' if 'Viridiplantae' in lineage else ('bacteria' if group=='Bacteria' else ('synthetic construct' if 'artificial sequences' in lineage else group.lower()))))
   label=m['organism']+' — '+broad
  tip=accession_to_tip.get(a);action='already_present' if tip else 'added'
  if not tip:
   tip='GenBank_'+a;assert tip not in base;new.add(tip)
   qs,qe,ss,se=map(int,[r['qstart'],r['qend'],r['sstart'],r['send']])
   assert r['qseq'].replace('-','')==q[qs-1:qe]
   assert r['sseq'].replace('-','')==sequences[a][ss-1:se]
   assert len(r['qseq'])==len(r['sseq'])
   projected='-'*(qs-1)+''.join(s.lower() if t=='-' else s for t,s in zip(r['qseq'],r['sseq']))+'-'*(len(q)-qe)
   assert len(''.join(x for x in projected if not x.islower()))==len(q)
   assert projected.replace('-','').upper()==sequences[a][ss-1:se].upper()
   a3m.append((tip,projected))
   chosen_rows.append({**{k:v for k,v in r.items() if k!='stitle'},'tree_tip':tip,'scovhsp':100*(se-ss+1)/int(r['slen'])})
  accession_to_union[a]=tip;display[tip]=label
  records.append({'accession':a,'tree_tip':tip,'action':action,'in_repr':int(tip in R),'in_deepclust_full':int(tip in D),'in_clustered_nr':int(a in source_hits['C']),'in_full_nr':int(a in source_hits['N']),'broad_group':broad,'organism':m['organism'],'full_lineage':m['taxonomy_lineage'],'display_lineage':label,**protein_metadata[a],'clustered_nr_evalue':source_hits['C'].get(a,{}).get('evalue',''),'full_nr_evalue':source_hits['N'].get(a,{}).get('evalue','')})
 C={accession_to_union[a] for a in source_hits['C']};N={accession_to_union[a] for a in source_hits['N']};sets={'R':R,'D':D,'C':C,'N':N};union=base|C|N
 assert len(a3m)==len(union)+1 and len({a for a,s in a3m})==len(a3m)
 name_by_tip={r['tree_tip']:r['protein_name'] for r in records}
 membership=lambda a:' '.join(k+('+' if a in v else '-') for k,v in sets.items())
 table(o/'protein_source_membership.tsv',[{'protein_id':a,'R':int(a in R),'D':int(a in D),'C':int(a in C),'N':int(a in N),'genbank_hit':int(a in C|N),'display_taxonomy':display.get(a,''),'protein_name':name_by_tip.get(a,'')} for a in sorted(union)],['protein_id','R','D','C','N','genbank_hit','display_taxonomy','protein_name'])
 table(o/'nr_overlap_and_lineage.tsv',records,['accession','tree_tip','action','in_repr','in_deepclust_full','in_clustered_nr','in_full_nr','broad_group','organism','full_lineage','display_lineage','protein_name','protein_definition','protein_name_source','clustered_nr_evalue','full_nr_evalue'])
 table(o/'nr_added_alignment_scores.tsv',chosen_rows,remote_columns+['tree_tip','scovhsp'])
 with (o/'query_anchored.a3m').open('w') as h:
  for a,s in a3m:
   info='role=query' if a==query.id else membership(a)+(' source=GenBank' if a in C|N else ' source=DeepClust')
   if a in display:info+=' lineage='+display[a]
   h.write('>'+a+' '+info+'\n'+s+'\n')
 stream=''.join('>'+a+'\n'+''.join(t for t in s if not t.islower())+'\n' for a,s in a3m)
 cmd=[c['fasttree'],'-nopr','-seed',str(c['seed'])];result=subprocess.run(cmd,input=stream,text=True,capture_output=True,check=True)
 (o/'query_anchored.tree.nwk').write_text(result.stdout);(o/'tree.log').write_text(result.stderr)
 tree=Phylo.read(o/'query_anchored.tree.nwk','newick');assert collections.Counter(t.name for t in tree.get_terminals())==collections.Counter(a for a,s in a3m)
 family_names={r['accession']:r['family'] for r in csv.DictReader(family_file.open(),delimiter='\t')}
 dpi,height=draw_tree(tree,R,D,C,N,query.id,display,prefix,o/'query_anchored.tree.png',{r['tree_tip']:family_names.get(r['accession'],'') for r in records},c['family_colors'],{r['tree_tip']:r['protein_name'] for r in records},hit_bit_scores(o),figure_title=c['figure_title'],query_length=len(q))
 aligned_records={r.id:r for r in SeqIO.parse(o/'query_anchored.a3m','fasta')}
 with (o/'query_anchored.a3m').open('w') as h:
  for tip in tree.get_terminals():
   record=aligned_records[tip.name];h.write('>'+record.description+'\n'+str(record.seq)+'\n')
 counts=collections.Counter(''.join('1' if a in sets[k] else '0' for k in 'RDCN') for a in union)
 intersection={'set_sizes':{k:len(v) for k,v in sets.items()},'union_proteins':len(union),'full_nr_common_with_full_deepclust':len(N&D),'full_nr_only_vs_deepclust':len(N-D),'deepclust_only_vs_full_nr':len(D-N),'full_nr_common_with_repr':len(N&R),'clustered_nr_common_with_full_deepclust':len(C&D),'clustered_nr_common_with_repr':len(C&R),'membership_histogram_RDCN':dict(sorted(counts.items())),'matching':'Exact accession/version after removal of DeepClust NR_ source prefix; no sequence-based deduplication; primary BLAST subject accessions, not expansion of alternate defline aliases'}
 (o/'source_intersections.json').write_text(json.dumps(intersection,indent=2)+'\n')
 (o/'README.md').write_text(f'''# Query-anchored union alignment and tree

[Tree PNG](query_anchored.tree.png) · [A3M](query_anchored.a3m) · [Newick](query_anchored.tree.nwk) · [Every protein's source membership](protein_source_membership.tsv) · [NR lineages and overlap](nr_overlap_and_lineage.tsv) · [Intersection counts](source_intersections.json)

Every tip has four aligned square-marker columns: **R** representative-derived passing proteins, **D** full DeepClust search, **C** ClusteredNR, **N** full NR. Every protein occupies one row: branch endpoint, four square columns, a 0–1 hit-strength bar, accession and taxonomy. Guide lines and alternating row bands make the correspondence explicit. Filled squares mean present; outlined squares mean absent. R is green, D blue, C orange and N purple; the figure includes a full legend. A3M headers retain explicit plus/minus flags. The tree contains **{len(union)} unique proteins plus the query**. Full NR and full DeepClust share **{len(N&D)} accession/version identifiers**. Counts and all membership combinations are in the intersection JSON.

All NCBI search hits, including those already present in DeepClust, are labelled **GenBank**; their C/N squares show their NCBI search membership. This user-requested source label also includes NCBI RefSeq and PDB records. An accession present in several sets appears once with all membership flags. DeepClust-only full hits have D filled and the other relevant columns outlined; R-only discrepancies have R filled and D outlined. A star marks proteins outside R. The query has a yellow highlight across its row, a red star at its tip and a bold QUERY label; its location is stated in the header. The combined visualization never modifies the original full-search results.

Accession and taxonomy are displayed on one line. Viral lineage starts at the officially ranked family; records without an assigned family are labelled explicitly. Nonviral labels show organism and broad group only. Full lineages remain in the TSV; official protein names follow the lineage on the same row; taxon IDs are not displayed. Names use the cached NCBI Protein/product annotation, falling back to the record definition. The lineage table retains the raw definition and name source.

The exact accession/version is compared after removing DeepClust's `NR_` prefix. Different versions remain distinct. Comparisons use primary BLAST subject accessions, not expansion of all alternate NR defline aliases, and do not deduplicate different accessions by sequence.

DeepClust hits retain independent DIAMOND pairwise alignments. All R records in this completed comparison are in D. NCBI additions use the best native BLAST HSP at E-value strictly below 10. Every retained substring was checked against the full source protein. All rows project onto the same {len(q)} query positions; no MSA algorithm was used. Unaligned flanks are omitted and lowercase insertions excluded from tree inference. Hit-strength bars use (bit score − minimum) / (maximum − minimum) across all non-query proteins; the query is fixed at 1.0 as a reference. Scores come from the full DeepClust search for D members and the selected native BLAST HSP for NCBI-only additions. Native E-values depend on engine and database size and are not interchangeable. [NCBI search rows](ncbi_search_alignments.tsv) preserve both searches separately; [DeepClust scores](protein_membership_and_scores.tsv) are unchanged.

FastTree 2.1.4, JTT+CAT20, seed {c['seed']}, SH-like local supports; unrooted tree with arbitrary drawing origin. Short, partial local alignments limit evolutionary interpretation. See complete.json for checksums and validation.
''')
 receipt=dict(original);receipt['deepclust_comparison']={k:original[k] for k in ['full_proteins','repr_set_proteins','common','outside_repr_set','expected_repr_missing_from_full','all_alignment_ids_preserved','all_retained_substrings_verified'] if k in original};receipt.update(all_tip_ids_preserved=True,rows_including_query=len(a3m),outside_repr_set=len(union-R),ncbi_union=intersection,viral_prefix_omitted=prefix,plot_pixels=[round(29*dpi),round(height*dpi)])
 receipt['input_sha256'].update({str(p):sha(p) for p in inputs+[Path(__file__),inputs_reference]})
 for name in list(receipt['output_sha256'])+['protein_source_membership.tsv','nr_overlap_and_lineage.tsv','ncbi_search_alignments.tsv','nr_added_alignment_scores.tsv','source_intersections.json','query_anchored.tree.nwk','query_anchored.tree.png','README.md','tree.log']:receipt['output_sha256'][name]=sha(o/name)
 (o/'complete.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(intersection,indent=2),flush=True)

if __name__=='__main__':main(Path(sys.argv[1]))
