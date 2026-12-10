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

def draw_tree(tree,R,D,C,N,query_id,display,prefix,output,family_by_tip=None,family_colors=None,protein_names=None,bit_scores=None,figure_title=None,query_length=None,second_query=None,new_ids=None,render_dpi=None,show_new_column=None,source_caption=None,query_caption=None,subject_summary=None,source_flags=None,show_new_label=True,lineage_caption=None,newest_ids=None,allow_missing_scores=False,display_names=None):
 from matplotlib.lines import Line2D
 from matplotlib.patches import Rectangle
 family_by_tip=family_by_tip or {};family_colors=family_colors or {};protein_names=protein_names or {};new_ids=new_ids or set();display_names=display_names or {};queries={x for x in (query_id,second_query) if x is not None}
 if show_new_column is None:show_new_column=second_query is not None
 tip_color=lambda name: family_colors.get(family_by_tip.get(name,''),'#59636D')
 tree.ladderize();tips=tree.get_terminals();depth=tree.depths();maxx=max(depth.values());labelx=maxx*1.025
 expected_scores={t.name for t in tips if t.name!=query_id}
 if bit_scores is None or set(bit_scores)-expected_scores or (not allow_missing_scores and set(bit_scores)!=expected_scores):raise ValueError('Unexpected or missing bit scores for tree tips')
 score_min=min(bit_scores.values());score_max=max(bit_scores.values())
 if score_max<=score_min:raise ValueError('Min-max normalization requires a nonzero score range')
 strengths={key:(value-score_min)/(score_max-score_min) for key,value in bit_scores.items()}
 labels={};ys={};y=0
 all_sets={'R':R,'D':D,'C':C,'N':N};palette={'R':'#009E73','D':'#0072B2','C':'#E69F00','N':'#CC79A7'}
 source_flags=list(all_sets) if source_flags is None else source_flags
 if len(source_flags)!=len(set(source_flags)) or any(k not in all_sets for k in source_flags):raise ValueError('Invalid source flags')
 sets={k:all_sets[k] for k in source_flags}
 for t in tips:
  if t.name==query_id:label='▶ QUERY 1: '+t.name+' ◀'
  elif t.name==second_query:label='◆ QUERY 2 (motif exempt): '+t.name
  else:label=('★ ' if 'R' in sets and t.name not in R else '')+('[NEW] ' if show_new_label and t.name in new_ids else '')+display_names.get(t.name,t.name)+('  [GenBank]' if sets and t.name in C|N else '')
  if t.name in display:label+=' — '+display[t.name]
  if protein_names.get(t.name):label+=' — '+protein_names[t.name]
  labels[t.name]=label;n=label.count('\n')+1;ys[t]=y+(n-1)/2;y+=n+.3
 for t in tree.get_nonterminals(order='postorder'):ys[t]=(ys[t.clades[0]]+ys[t.clades[-1]])/2
 height=max(12,y*.17+4.6);fig=plt.figure(figsize=(29,height));bottom=1/height;plotheight=1-5.6/height
 ax=fig.add_axes([.035,bottom,.225,plotheight]);marks=fig.add_axes([.275,bottom,.065,plotheight]);strength_ax=fig.add_axes([.36,bottom,.055,plotheight]);labels_ax=fig.add_axes([.43,bottom,.56,plotheight])
 for axis in [ax,marks,strength_ax,labels_ax]:axis.set_facecolor('none')
 for row_index,t in enumerate(tips):
  center=bottom+plotheight*(y-ys[t])/(y+1);bandheight=plotheight*1.3/(y+1)
  shade='#FFE680' if t.name==query_id else '#EADCF8' if t.name==second_query else ('#EEF3F7' if row_index%2==0 else '#FFFFFF')
  fig.add_artist(Rectangle((.035,center-bandheight/2),.955,bandheight,transform=fig.transFigure,facecolor=shade,edgecolor='none',zorder=-10))
  start=.035+.225*(depth[t]+maxx*.015)/(labelx+maxx*.015)
  fig.add_artist(Line2D([start,.342],[center,center],transform=fig.transFigure,color=tip_color(t.name),alpha=.5,linewidth=.45,zorder=-5))
 query_tip=next(t for t in tips if t.name==query_id)
 for axis in [ax,marks,strength_ax,labels_ax]:axis.axhspan(ys[query_tip]-.6,ys[query_tip]+.6,color='#FFE680',zorder=0)
 for t in tree.find_clades():
  if t.clades:
   ax.plot([depth[t]]*2,[ys[t.clades[0]],ys[t.clades[-1]]],color='#6c7880',lw=.65)
   for child in t.clades:ax.plot([depth[t],depth[child]],[ys[child]]*2,color='#C5162E' if child.name==query_id else '#7B1FA2' if child.name==second_query else (tip_color(child.name) if child.is_terminal() else '#6c7880'),lw=2 if child.name in queries else .75)
 for t in tips:
  labels_ax.text(0,ys[t],labels[t.name],va='center',ha='left',fontfamily='DejaVu Sans Mono',fontsize=10.5 if t.name in queries else 8,fontweight='bold' if t.name in queries else 'normal',color='#A4001D' if t.name==query_id else '#7B1FA2' if t.name==second_query else tip_color(t.name),clip_on=False,linespacing=1.3)
  if t.name==query_id:ax.scatter(depth[t],ys[t],s=130,marker='*',color='#C5162E',edgecolors='white',linewidths=.5,zorder=5)
  if t.name==second_query:ax.scatter(depth[t],ys[t],s=95,marker='D',color='#7B1FA2',edgecolors='white',linewidths=.5,zorder=5)
  if t.name==query_id:
   strength_ax.barh(ys[t],1,height=.70,color='#C5162E',edgecolor='none',zorder=2)
  else:
   strength_ax.barh(ys[t],1,height=.70,color='#DDE4EA',edgecolor='none',zorder=1)
   if t.name in strengths:
    strength_ax.barh(ys[t],strengths[t.name],height=.70,color='#355E7C',edgecolor='none',zorder=2)
    strength_ax.plot([strengths[t.name]]*2,[ys[t]-.35,ys[t]+.35],color='#213C50',lw=.65,zorder=3)
  if t.name not in queries:
   for i,(key,group) in enumerate(sets.items()):
    present=t.name in group
    marks.scatter(i,ys[t],s=42,marker='s',facecolors=palette[key] if present else 'white',edgecolors=palette[key] if present else '#b7c1c8',linewidths=.75,zorder=3)
   if show_new_column:
    mark_color=('#C5162E' if t.name in newest_ids else '#16803C') if newest_ids is not None and t.name in new_ids else '#00A6A6' if t.name in new_ids else None
    marks.scatter(len(sets),ys[t],s=45,marker='s',facecolors=mark_color or 'white',edgecolors=mark_color or '#b7c1c8',linewidths=.75,zorder=3)
 ax.set_xlim(-maxx*.015,labelx);ax.set_ylim(y,-1);ax.set_yticks([]);ax.set_xlabel('Estimated substitutions per site',fontsize=10)
 for side in ['top','right','left']:ax.spines[side].set_visible(False)
 mark_labels=list(sets)+(['NEW'] if show_new_column else []);marks.set_xlim(-.55,max(.55,len(mark_labels)-.45));marks.set_ylim(y,-1);marks.set_xticks(range(len(mark_labels)),mark_labels);marks.xaxis.tick_top();marks.tick_params(axis='x',length=0,pad=9,labelsize=11);marks.set_yticks([])
 for tick,key in zip(marks.get_xticklabels(),sets):tick.set_color(palette[key]);tick.set_fontweight('bold')
 for spine in marks.spines.values():spine.set_visible(False)
 strength_ax.set_xlim(0,1);strength_ax.set_ylim(y,-1);strength_ax.set_yticks([])
 strength_ax.set_xticks([0,.5,1],['0','0.5','1']);strength_ax.xaxis.tick_top();strength_ax.tick_params(axis='x',length=0,pad=9,labelsize=9)
 for spine in strength_ax.spines.values():spine.set_visible(False)
 strength_ax.annotate('HIT STRENGTH',xy=(.5,1),xycoords='axes fraction',xytext=(0,25),textcoords='offset points',fontsize=9,ha='center',va='bottom',color='#355E7C')
 labels_ax.set_xlim(0,1);labels_ax.set_ylim(y,-1);labels_ax.axis('off')
 labels_ax.annotate('ACCESSION / LINEAGE / PROTEIN NAME',xy=(0,1),xycoords='axes fraction',xytext=(0,9),textcoords='offset points',fontsize=10,color='#596b78',va='bottom')
 fig.text(.035,1-.25/height,figure_title or 'Query — DeepClust, ClusteredNR and full NR',fontsize=19,weight='bold',va='top',color='#182c3b')
 fig.text(.035,1-.68/height,subject_summary or (f'{len(R|D|C|N):,} unique proteins + {len(queries)} quer'+('ies' if second_query is not None else 'y')+f'; R={len(R):,}, D={len(D):,}, C={len(C):,}, N={len(N):,}.'+(f' New day-2 proteins: {len(new_ids):,}.' if second_query is not None else '')),fontsize=12,va='top',color='#425463')
 descriptions={'R':'R — representative-derived hits','D':'D — full DeepClust hits','C':'C — ClusteredNR hits','N':'N — full NR hits'}
 handles=[Line2D([],[],marker='s',markersize=9,linestyle='None',markerfacecolor=palette[k],markeredgecolor=palette[k],label=descriptions[k]) for k in sets]
 if show_new_column:
  if newest_ids is None:handles.append(Line2D([],[],marker='s',markersize=9,linestyle='None',markerfacecolor='#00A6A6',markeredgecolor='#00A6A6',label='NEW — absent from first-day set'))
  else:
   handles.append(Line2D([],[],marker='s',markersize=9,linestyle='None',markerfacecolor='#16803C',markeredgecolor='#16803C',label='NEW — previous additions'))
   handles.append(Line2D([],[],marker='s',markersize=9,linestyle='None',markerfacecolor='#C5162E',markeredgecolor='#C5162E',label='NEW — current STAT-search proteins'))
 handles.append(Line2D([],[],marker='s',markersize=9,linestyle='None',markerfacecolor='white',markeredgecolor='#b7c1c8',label='Outlined square — absent'))
 fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.03,1-1.05/height),ncol=6,frameon=False,fontsize=9,handletextpad=.55,columnspacing=2)
 fig.text(.035,1-1.57/height,source_caption or ('R/D/C/N use first-day flags for original/shared proteins, second-day flags for NEW proteins. Queries have no source cells; ★ = outside R.' if second_query is not None else 'R/D/C/N use first-day source flags. Query has no source cells; ★ = outside R. No second-day additions or second query.'),fontsize=10,va='top',color='#425463')
 fig.text(.035,1-1.95/height,lineage_caption or 'Viral lineage starts at family; nonviral labels show organism and broad group. Cached NCBI protein names follow the lineage.',fontsize=10,va='top',color='#425463')
 fig.text(.035,1-2.33/height,query_caption or (f'QUERY 1: yellow/red star, row {tips.index(query_tip)+1:,}; QUERY 2: lavender/purple diamond, row {[t.name for t in tips].index(second_query)+1:,}. Both motif-exempt. Unrooted; {query_length} columns.' if second_query is not None else f'QUERY: yellow/red star, row {tips.index(query_tip)+1:,}. Unrooted; {query_length} columns; xD[DN]x at query positions 116–119.'),fontsize=10,va='top',color='#425463')
 family_handles=[Line2D([],[],color=color,lw=3,label=family) for family,color in family_colors.items()]
 family_handles.append(Line2D([],[],color='#59636D',lw=3,label='Family unassigned / unavailable / nonviral'))
 fig.legend(handles=family_handles,loc='upper left',bbox_to_anchor=(.03,1-2.75/height),ncol=5,frameon=False,fontsize=11,columnspacing=2)
 fig.text(.035,1-3.45/height,'Family colors: accession/taxonomy text, terminal branches and row guides. Grey does not imply a shared family.'+(' R/D/C/N colors encode sources only.' if sets else ''),fontsize=10,va='top',color='#425463')
 fig.text(.035,1-3.79/height,f'Hit strength = (bit score − {score_min:g}) / ({score_max:g} − {score_min:g}); 0 = weakest, 1 = strongest. All scores against query 1; query 1 fixed at 1.0'+(', query 2 uses its measured score.' if second_query is not None else '.')+(' Grey-only bars indicate no available score.' if allow_missing_scores else ''),fontsize=10,va='top',color='#355E7C')
 dpi=render_dpi if render_dpi is not None else min(150,60000/height);fig.savefig(output,dpi=dpi,facecolor='white');plt.close(fig)
 return dpi,height


def main(config):
 c=json.loads(Path(config).read_text());o=Path(c['output']);p=c['prefix'];data=json.loads((o/'plot_data.json').read_text());rows=data['members'];queries={data['query1'],data.get('query2')}
 groups={k:{r['protein_id'] for r in rows if r['role']=='protein' and r[k]=='1'} for k in 'RDCN'}
 tree=Phylo.read(o/(p+'.tree.nwk'),'newick')
 draw_tree(tree,*(groups[k] for k in 'RDCN'),data['query1'],{r['protein_id']:r['display_taxonomy'] for r in rows if r['display_taxonomy']},[],o/(p+'.tree.png'),data['families'],c['family_colors'],{r['protein_id']:r['protein_name'] for r in rows if r['protein_name']},data['scores'],figure_title=c.get('figure_title','Combined days — first-query alignment; xD[DN]x, both queries retained'),query_length=data['query_length'],second_query=data.get('query2'),new_ids={r['protein_id'] for r in rows if r['new_day2']},render_dpi=c.get('render_dpi'),show_new_column=c.get('show_new_column'),source_caption=c.get('source_caption'),query_caption=c.get('query_caption'),subject_summary=c.get('subject_summary'),source_flags=c.get('source_flags'),show_new_label=c.get('show_new_label',True),lineage_caption=c.get('lineage_caption'),newest_ids={r['protein_id'] for r in rows if r.get('new_stat_hit')} if c.get('distinguish_stat_new') else None,allow_missing_scores=c.get('allow_missing_hit_scores',False),display_names={r['protein_id']:r['display_id'] for r in rows if r.get('display_id')})
 from combined_days_plot_alignment import append_alignment
 append_alignment(c,o)
if __name__=='__main__':main(sys.argv[1])
