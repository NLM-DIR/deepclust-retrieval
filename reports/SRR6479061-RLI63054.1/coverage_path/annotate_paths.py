#!/usr/bin/env python3
"""Compact an extracted GFA path and its tRNA branch at gene boundaries."""
import argparse
import colorsys
import json
from collections import defaultdict
from pathlib import Path
from Bio.Seq import Seq


def read_gfa(path):
    seq, depth, out, incoming, paths, overlaps = {}, {}, defaultdict(set), defaultdict(set), {}, {}
    def flip(x): return (x[0], '-' if x[1] == '+' else '+')
    for line in Path(path).read_text().splitlines():
        v = line.split('\t')
        if v[0] == 'S':
            seq[v[1]] = v[2].upper()
            depth[v[1]] = float(next(x[5:] for x in v[3:] if x.startswith('DP:f:')))
        elif v[0] == 'L':
            a, b, n = (v[1], v[2]), (v[3], v[4]), int(v[5][:-1])
            out[a].add(b); incoming[b].add(a); overlaps[a, b] = n
            a, b = flip(b), flip(a)
            out[a].add(b); incoming[b].add(a); overlaps[a, b] = n
        elif v[0] == 'P': paths[v[1]] = [(x[:-1], x[-1]) for x in v[2].split(',')]
    return seq, depth, out, incoming, overlaps, paths


def main():
    p = argparse.ArgumentParser()
    for name in ['source-gfa', 'main-gfa', 'reference-fasta', 'annotation-json', 'branch-config', 'output-gfa', 'output-fasta']:
        p.add_argument('--'+name, required=True)
    args = p.parse_args()
    config = json.loads(Path(args.branch_config).read_text())
    seq, depth, out, incoming, overlap, _ = read_gfa(args.source_gfa)
    _, _, _, _, _, paths = read_gfa(args.main_gfa)
    main_path = paths['coverage_path']
    def strand(n): return seq[n[0]] if n[1] == '+' else str(Seq(seq[n[0]]).reverse_complement())
    def assemble(path):
        result = strand(path[0]); coverage = [depth[path[0][0]]] * len(result); ends = {path[0]: len(result)}
        for a, b in zip(path, path[1:]):
            n = overlap[a, b]; s = strand(b)
            if n and result[-n:] != s[:n]: raise ValueError('Source overlap mismatch')
            result += s[n:]; coverage.extend([depth[b[0]]] * (len(s)-n)); ends[b] = len(result)
        return result, coverage, ends
    main_seq, main_cov, main_ends = assemble(main_path)
    ref = ''.join(x for x in Path(args.reference_fasta).read_text().splitlines() if not x.startswith('>')).upper()
    if len(ref) != len(main_seq): raise ValueError('Reference coordinates require an equal-length path')
    junction = (config['junction'][:-1], config['junction'][-1])
    first = (config['branch_start'][:-1], config['branch_start'][-1])
    if junction not in main_ends or first not in out[junction]: raise ValueError('Expected branch link is missing')
    branch_path, seen = [first], {first}
    while len(out[branch_path[-1]]) == 1:
        nxt = next(iter(out[branch_path[-1]]))
        if nxt in seen or len(incoming[nxt]) != 1: break
        branch_path.append(nxt); seen.add(nxt)
    full_branch, full_cov, _ = assemble(branch_path)
    n = overlap[junction, first]
    if main_seq[main_ends[junction]-n:main_ends[junction]] != full_branch[:n]:
        raise ValueError('Main-to-branch overlap mismatch')
    branch_seq, branch_cov = full_branch[n:], full_cov[n:]
    ann = json.loads(Path(args.annotation_json).read_text()); annotations = []
    for gene in ann['genes']:
        start, end = gene['start'], gene['end']
        previous, current = ref[start-1:end], main_seq[start-1:end]
        if gene['strand'] == '-': previous, current = str(Seq(previous).reverse_complement()), str(Seq(current).reverse_complement())
        aa = str(Seq(current[:len(current)//3*3]).translate(table=11))
        old = str(Seq(previous[:len(previous)//3*3]).translate(table=11))
        if '*' in aa[:-1]: raise ValueError('New internal stop in '+gene['id'])
        hits = ann['hits'].get(gene['id'], {})
        names = [f"{db}: {items[0]['name']} ({items[0]['model']})" for db, items in hits.items() if items]
        if gene['id'] in config.get('protein_names', {}):
            names = [config['protein_names'][gene['id']]]
        annotations.append({'id':gene['id'],'kind':'protein','name':'; '.join(names) or 'Unassigned predicted protein',
                            'path':'main','start':start,'end':end,'strand':gene['strand'],
                            'aa_length':len(aa.rstrip('*')),'aa_changes':sum(a!=b for a,b in zip(aa,old)),
                            'evidence':'Transferred from prior regional annotation; translated on selected path'})
    for item in config['features']:
        item = dict(item)
        item['path'] = 'branch'
        item['start'] -= n
        item['end'] -= n
        annotations.append(item)
    palette = ['#0072B2','#D55E00','#009E73','#CC79A7','#E69F00','#332288','#44AA99','#AA4499','#882255','#117733','#999933','#661100','#6699CC','#AA4466','#4477AA','#228833','#EE6677','#66CCEE','#CCBB44','#AA3377','#BBBBBB','#44AAFF','#994400','#006666','#774488','#CC3311','#332244','#779933']
    color = {a['id']:palette[i % len(palette)] for i,a in enumerate(annotations)}
    def blocks(label, sequence, coverage, split_points=()):
        relevant = [a for a in annotations if a['path'] == label]
        cuts = {0, len(sequence), *split_points}
        for a in relevant:
            if not 1 <= a['start'] <= a['end'] <= len(sequence): raise ValueError('Invalid annotation bounds '+a['id'])
            cuts.update((a['start']-1,a['end']))
        cuts = sorted(cuts); result=[]
        for i,(a,b) in enumerate(zip(cuts,cuts[1:]), 1):
            if a == b: continue
            features=[x for x in relevant if x['start']-1 < b and x['end'] > a]
            c = '#777777' if not features else color[features[0]['id']] if len(features)==1 else '#663399'
            result.append({'id':f'{label[0].upper()}{i:03}', 'sequence':sequence[a:b], 'start':a, 'end':b,
                           'depth':sum(coverage[a:b])/(b-a), 'features':features, 'color':c})
        return result
    main_blocks=blocks('main',main_seq,main_cov,[main_ends[junction]])
    branch_blocks=blocks('branch',branch_seq,branch_cov)
    before=next(b for b in main_blocks if b['end']==main_ends[junction])
    with open(args.output_gfa,'w') as f:
        f.write('H\tVN:Z:1.0\tDS:Z:Coverage-prioritized paths; annotations are predictions\n')
        for b in main_blocks+branch_blocks:
            annotation=json.dumps(b['features'],separators=(',',':'),ensure_ascii=True)
            f.write(f"S\t{b['id']}\t{b['sequence']}\tDP:f:{b['depth']:.6f}\tCL:Z:{b['color']}\tAN:Z:{annotation}\n")
        for blocks_ in (main_blocks,branch_blocks):
            for a,b in zip(blocks_,blocks_[1:]): f.write(f"L\t{a['id']}\t+\t{b['id']}\t+\t0M\n")
        f.write(f"L\t{before['id']}\t+\t{branch_blocks[0]['id']}\t+\t0M\n")
        f.write('P\tmain\t'+','.join(b['id']+'+' for b in main_blocks)+'\t*\n')
        f.write('P\ttrna_branch\t'+','.join([before['id']+'+']+[b['id']+'+' for b in branch_blocks])+'\t*\n')
    with open(args.output_fasta,'w') as f:
        for name,s in [('main',main_seq),('trna_branch_after_junction',branch_seq)]:
            f.write('>'+name+'\n')
            for i in range(0,len(s),80):f.write(s[i:i+80]+'\n')
    print('main',len(main_seq),'bp;',len(main_blocks),'blocks; branch',len(branch_seq),'bp;',len(branch_blocks),'blocks; junction',main_ends[junction])
    print('main proteins',sum(a['path']=='main' for a in annotations),'branch proteins',sum(a['path']=='branch' and a['kind']=='protein' for a in annotations),'branch tRNAs',sum(a['path']=='branch' and a['kind']=='tRNA' for a in annotations))


if __name__ == '__main__': main()
