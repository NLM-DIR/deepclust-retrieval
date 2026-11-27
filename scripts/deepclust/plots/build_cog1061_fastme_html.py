#!/usr/bin/env python3
"""Build a self-contained interactive view of a FastME tree."""
import argparse,json,math,re,subprocess,sys
from pathlib import Path
from Bio import Phylo

p=argparse.ArgumentParser(description=__doc__)
for name in ('tree','proteins','domain-fasta','template','output','fastme-info','fastme-log'):p.add_argument('--'+name,type=Path,required=True)
p.add_argument('--graphviz',required=True);p.add_argument('--layout-seed',required=True,type=int);p.add_argument('--overwrite',action='store_true');a=p.parse_args()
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
# Same topology-only Graphviz layout used by the existing interactive tree.
dot=['graph G {',f'graph [start="{a.layout_seed}"];','node [shape=point];']
dot.extend(f'n{i};' for i in range(len(data)));dot.extend(f'n{x} -- n{y};' for x,y,_ in edges);dot.append('}')
print('Calculating topology layout for',len(data),'tree nodes and',len(edges),'branches',flush=True)
r=subprocess.run([a.graphviz,'-Tplain'],input='\n'.join(dot),capture_output=True,text=True)
if r.returncode:raise RuntimeError('Graphviz failed: '+r.stderr)
coords={}
for line in r.stdout.splitlines():
 c=line.split()
 if c and c[0]=='node':coords[int(c[1][1:])]=[float(c[2]),float(c[3])]
if len(coords)!=len(data):raise ValueError('Layout missing nodes')
for i,v in enumerate(data):v['x'],v['y']=coords[i]
neg=sum(e[2]<0 for e in edges);zero=sum(e[2]==0 for e in edges)
match=re.search(r'Explained variance\s*:\s*([0-9.]+)',a.fastme_info.read_text())
if match is None:raise ValueError('FastME explained variance not found')
payload={'nodes':data,'edges':edges,'leaves':len(seen),'negative_branches':neg,'zero_branches':zero,'layout_seed':a.layout_seed,'explained_variance':float(match.group(1)),'triangle_warning':'Triangular inequality violation' in a.fastme_log.read_text()}
t=a.template.read_text();marker='__TREE_DATA__'
if t.count(marker)!=1:raise ValueError('Template marker error')
t=t.replace(marker,json.dumps(payload,separators=(',',':'),ensure_ascii=True).replace('</','<\\/'));a.output.write_text(t)
print('Wrote',a.output,'entries',len(seen),'internal nodes',len(data)-len(seen),'branches',len(edges),'negative lengths',neg,'zero lengths',zero,flush=True)
