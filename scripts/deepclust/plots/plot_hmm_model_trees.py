#!/usr/bin/env python3
"""Actual-model containment forest and Jaccard maximum spanning tree."""
import argparse
from collections import Counter
import csv
import hashlib
from itertools import combinations
import json
from pathlib import Path
import subprocess

import networkx as nx


def count_sets(rows, names):
    totals=Counter();shared=Counter();unique=memberships=0;hist=Counter()
    known=set(names)
    for row in rows:
        models=row['models'].split(';');n=int(row['proteins'])
        if n<=0 or len(models)!=int(row['model_count']) or len(set(models))!=len(models) or not set(models)<=known:
            raise ValueError('Invalid model-set row')
        unique+=n;memberships+=n*len(models);hist[len(models)]+=n
        for name in models:totals[name]+=n
        for a,b in combinations(sorted(models),2):shared[a,b]+=n
    if set(totals)!=known:raise ValueError('Missing model totals')
    pairs=[]
    for a,b in combinations(sorted(names),2):
        common=shared[a,b];union=totals[a]+totals[b]-common
        pairs.append(dict(model_a=a,model_b=b,proteins_a=totals[a],proteins_b=totals[b],
            shared_proteins=common,union_proteins=union,jaccard=common/union,
            distance=1-common/union,containment_a_in_b=common/totals[a],containment_b_in_a=common/totals[b]))
    return totals,pairs,dict(unique_proteins=unique,unique_protein_model_pairs=memberships,
        multiplicity=dict(hist),pair_membership_sum=sum(shared.values()))


def trees(totals,pairs,threshold):
    if not 0<=threshold<=1:raise ValueError('Invalid containment threshold')
    candidates={name:[] for name in totals};full=nx.Graph();full.add_nodes_from(sorted(totals))
    for r in pairs:
        a,b=r['model_a'],r['model_b'];full.add_edge(a,b,weight=r['jaccard'],shared=r['shared_proteins'])
        for child,parent,containment in [(a,b,r['containment_a_in_b']),(b,a,r['containment_b_in_a'])]:
            if totals[parent]>totals[child] and containment>=threshold:
                candidates[child].append(dict(parent=parent,child=child,containment=containment,
                    jaccard=r['jaccard'],shared_proteins=r['shared_proteins']))
    chosen=[sorted(v,key=lambda r:(-r['jaccard'],-r['containment'],totals[r['parent']],r['parent']))[0]
            for child,v in sorted(candidates.items()) if v]
    forest=nx.DiGraph();forest.add_nodes_from(totals);forest.add_edges_from((r['parent'],r['child']) for r in chosen)
    assert nx.is_directed_acyclic_graph(forest) and all(forest.in_degree(n)<=1 for n in forest)
    mst=nx.maximum_spanning_tree(full,algorithm='kruskal',weight='weight')
    assert nx.is_tree(mst) and len(mst)==len(totals)
    return chosen,mst,forest


def quoted(value):return json.dumps(str(value))


def write_dot(totals,edges,path,title,directed):
    lines=['digraph G {' if directed else 'graph G {',
        'graph [bgcolor="white", overlap=false, splines=true, rankdir=LR, pad=0.4, nodesep=0.25, ranksep=1.0, start=42, fontname="DejaVu Sans", fontsize=20, labelloc=t, label='+quoted(title)+'];',
        'node [shape=box, style="rounded,filled", fillcolor="#eef4fa", color="#56718b", fontname="DejaVu Sans", fontsize=12, margin="0.12,0.08"];',
        'edge [fontname="DejaVu Sans", fontsize=11, color="#526c80", fontcolor="#243b50"];']
    if directed:lines.append('graph [pack=true, packmode="array_6"];')
    for n in sorted(totals):lines.append(quoted(n)+' [label='+quoted(f'{n}\n{totals[n]:,} proteins')+'];')
    for r in edges:
        if directed:
            a,b=r['parent'],r['child'];label=f"{r['containment']:.1%} of child\nJ={r['jaccard']:.3g}"
        else:
            a,b=r['model_a'],r['model_b'];label=f"J={r['jaccard']:.3g}\n{r['shared_proteins']:,} shared"
            if not r['shared_proteins']:label='0 shared: arbitrary connector\nNo evidence of similarity'
        weight=r['jaccard'];style='dashed' if weight==0 else 'solid'
        lines.append(quoted(a)+(' -> ' if directed else ' -- ')+quoted(b)+' [label='+quoted(label)+f', penwidth={0.8+3*weight:.3f}, style={style}];')
    lines.append('}');Path(path).write_text('\n'.join(lines)+'\n')


def fingerprint(path):
    p=Path(path);return dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())


def run(c):
    names=[line.split()[1] for line in Path(c['model']).read_text().splitlines() if line.startswith('NAME ')]
    with open(c['model_sets']) as f:totals,pairs,counts=count_sets(list(csv.DictReader(f,delimiter='\t')),names)
    expected=json.loads(Path(c['counts']).read_text())
    for key in ['unique_proteins','unique_protein_model_pairs']:assert counts[key]==expected[key]
    with open(c['model_totals']) as f:independent={r['model']:int(r['unique_proteins']) for r in csv.DictReader(f,delimiter='\t')}
    assert dict(totals)==independent
    selected,mst,forest=trees(totals,pairs,c['containment_threshold'])
    mst_edges=[dict(model_a=a,model_b=b,jaccard=d['weight'],shared_proteins=d['shared']) for a,b,d in mst.edges(data=True)]
    with open(c['pair_table'],'w') as f:
        w=csv.DictWriter(f,fieldnames=list(pairs[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(pairs)
    title=f"Containment hierarchy: at least {c['containment_threshold']:.0%} of child hits in a larger parent\nActual HMM models only; parent chosen by highest qualifying Jaccard similarity"
    write_dot(totals,selected,c['containment_dot'],title,True)
    write_dot(totals,mst_edges,c['similarity_dot'],'Model similarity tree: strongest Jaccard links\nAll shared proteins, including 3+ model hits; no artificial nodes; not evolutionary ancestry',False)
    for engine,source,out in [(c['dot'],c['containment_dot'],c['containment_png']),(c['neato'],c['similarity_dot'],c['similarity_png'])]:
        subprocess.run([engine,'-Tpng','-Gdpi='+str(c['dpi']),source,'-o',out],check=True)
    result=dict(status='complete',scope='All GA-passing unique protein accession memberships from scanned full clusters; includes 3+ model matches and separated-domain co-occurrences',
        distance='1 - shared/(size_A + size_B - shared)',counts=counts,models=dict(totals),
        containment=dict(threshold=c['containment_threshold'],edges=selected,roots=sorted(n for n in forest if forest.in_degree(n)==0),
            parent_selection='Highest Jaccard among strictly larger parents meeting containment threshold; ties: containment, smallest parent count, name'),
        similarity_tree=dict(edges=mst_edges,total_jaccard_weight=mst.size(weight='weight'),zero_overlap_edges=sum(r['shared_proteins']==0 for r in mst_edges)),
        inputs={k:fingerprint(c[k]) for k in ['model','model_sets','model_totals','counts']},
        outputs={k:fingerprint(c[k]) for k in ['pair_table','containment_dot','similarity_dot','containment_png','similarity_png']},configuration=c)
    Path(c['receipt']).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(models=len(totals),containment_edges=len(selected),roots=len(result['containment']['roots']),similarity_edges=len(mst_edges),counts=counts)))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
