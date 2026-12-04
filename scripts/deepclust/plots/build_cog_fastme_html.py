#!/usr/bin/env python3
"""Build a self-contained interactive view of a FastME tree."""
import argparse,json,math,re,sys
from pathlib import Path
from Bio import Phylo

p=argparse.ArgumentParser(description=__doc__)
for name in ('tree','proteins','domain-fasta','template','output','fastme-info','fastme-log'):p.add_argument('--'+name,type=Path,required=True)
p.add_argument('--cog-id',required=True,help='COG ID shown in the view')
p.add_argument('--sequence-kind',choices=['protein','domain'],required=True)
p.add_argument('--neighborhoods',type=Path)
p.add_argument('--overwrite',action='store_true');a=p.parse_args()
if not re.fullmatch(r'COG\d+',a.cog_id):raise ValueError('Invalid COG identifier')
if a.output.exists() and not a.overwrite:raise FileExistsError(a.output)
proteins=json.loads(a.proteins.read_text());by_id={p['id']:p for p in proteins}
if len(by_id)!=len(proteins):raise ValueError('Duplicate domain identifier')
sys.setrecursionlimit(max(sys.getrecursionlimit(),len(proteins)*4))
sequences={};key=None
for line in a.domain_fasta.read_text().splitlines():
 if line.startswith('>'):
  key=line[1:].split()[0]
  if key in sequences:raise ValueError('Duplicate FASTA identifier')
  sequences[key]=''
 elif key is None:raise ValueError('Sequence before FASTA header')
 else:sequences[key]+=line.strip()
if set(sequences)!=set(by_id) or not all(sequences.values()):raise ValueError('FASTA and protein metadata do not match')
tree=Phylo.read(str(a.tree),'newick');data=[];edges=[];seen=set()
def visit(clade,parent):
 i=len(data);leaf=clade.is_terminal();pid=clade.name if leaf else None
 if leaf:
  if pid not in by_id or pid in seen:raise ValueError('Unexpected or duplicated tree leaf: '+str(pid))
  seen.add(pid);v=dict(by_id[pid]);v['sequence']=sequences[pid]
 else:v={'id':None}
 v['parent']=parent;v['children']=[];data.append(v)
 if parent is not None:
  length=clade.branch_length
  if length is None or not math.isfinite(length):raise ValueError('Missing or invalid branch length')
  data[parent]['children'].append(i);edges.append([parent,i,length])
 for child in clade.clades:visit(child,i)
 return i
visit(tree.root,None)
if seen!=set(by_id):raise ValueError('Tree leaves do not match input domains')
# Rectangular phylogram: x follows FastME branch lengths, including negatives;
# y follows Newick leaf order. The root is arbitrary, as in the source tree.
data[0]['x']=0.0
for parent,child,length in edges:data[child]['x']=data[parent]['x']+length
neighborhoods=json.loads(a.neighborhoods.read_text()) if a.neighborhoods else {'neighborhoods':{},'cog_names':{}}
leaf_position=0
for v in data:
 if v['id'] is not None:
  v['neighborhoods']=neighborhoods['neighborhoods'].get(v['source_protein_id'],[])
  v['y']=leaf_position
  leaf_position+=1
for v in reversed(data):
 if v['id'] is None:
  child_y=[data[i]['y'] for i in v['children']]
  v['y']=(min(child_y)+max(child_y))/2
neg=sum(e[2]<0 for e in edges);zero=sum(e[2]==0 for e in edges)
match=re.search(r'Explained variance\s*:\s*([0-9.]+)',a.fastme_info.read_text())
if match is None:raise ValueError('FastME explained variance not found')
payload={'cog_id':a.cog_id,'nodes':data,'edges':edges,'leaves':len(seen),'total_rows':leaf_position,'cog_names':neighborhoods.get('cog_names',{}),'protein_names':neighborhoods.get('protein_names',{}),'negative_branches':neg,'zero_branches':zero,'layout':'rectangular phylogram using FastME branch lengths','explained_variance':float(match.group(1)),'triangle_warning':'Triangular inequality violation' in a.fastme_log.read_text()}
t=a.template.read_text();marker='__TREE_DATA__'
if t.count(marker)!=1:raise ValueError('Template marker error')
if t.count('__COG_ID__')!=2 or t.count('__SEQUENCE_KIND__')!=2:raise ValueError('Template identifier markers missing')
t=t.replace('__COG_ID__',a.cog_id).replace('__SEQUENCE_KIND__',a.sequence_kind).replace(marker,json.dumps(payload,separators=(',',':'),ensure_ascii=True).replace('</','<\\/'));a.output.write_text(t)
print('Wrote',a.output,'entries',len(seen),'internal nodes',len(data)-len(seen),'branches',len(edges),'negative lengths',neg,'zero lengths',zero,flush=True)
