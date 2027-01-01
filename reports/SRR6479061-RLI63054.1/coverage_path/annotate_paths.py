#!/usr/bin/env python3
"""Compact an extracted GFA path and its tRNA branch at gene boundaries."""
import argparse
import gzip
import json
from collections import defaultdict
from pathlib import Path
from Bio.Seq import Seq
from Bio import SeqIO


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
    for name in ['source-gfa', 'main-gfa', 'reference-fasta', 'annotation-json', 'branch-config', 'pooled-gfa', 'integrase-queries', 'output-gfa', 'output-fasta']:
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
    # The integrase comes from the pooled-read graph, not the cleaned graph.
    # Verify its specified oriented source segments and every 24M connection.
    item = config['integrase']
    pool_path = [(s[:-1], s[-1]) for s in item['pooled_nodes']]
    wanted = {node[0] for node in pool_path}; pool_seq = {}; pool_links = {}
    def flip(node): return node[0], '-' if node[1] == '+' else '+'
    with gzip.open(args.pooled_gfa, 'rt') as f:
        for line in f:
            if line.startswith('S\t'):
                v = line.rstrip('\n').split('\t', 3)
                if v[1] in wanted: pool_seq[v[1]] = v[2].upper()
            elif line.startswith('L\t'):
                v = line.rstrip('\n').split('\t', 6)
                if v[1] in wanted and v[3] in wanted:
                    if not v[5].endswith('M') or not v[5][:-1].isdigit(): raise ValueError('Unsupported pooled overlap')
                    a, b, count = (v[1], v[2]), (v[3], v[4]), int(v[5][:-1])
                    pool_links[a,b] = count; pool_links[flip(b),flip(a)] = count
    if set(pool_seq) != wanted: raise ValueError('Missing pooled graph segments')
    def orient_pool(node):
        s = pool_seq[node[0]]
        return s if node[1] == '+' else str(Seq(s).reverse_complement())
    pool = orient_pool(pool_path[0])
    for a, b in zip(pool_path, pool_path[1:]):
        if (a,b) not in pool_links: raise ValueError('Missing pooled graph link')
        count = pool_links[a,b]; s = orient_pool(b)
        if count and pool[-count:] != s[:count]: raise ValueError('Pooled graph overlap mismatch')
        pool += s[count:]
    queries = SeqIO.to_dict(SeqIO.parse(args.integrase_queries, 'fasta'))
    query = str(queries[item['query_id']].seq).upper()
    observed = query[item['query_start']-1:item['anchor_end']]
    pool = pool[item['first_node_offset']:item['first_node_offset']+len(observed)]
    if pool != observed: raise ValueError('Pooled graph does not spell integrase and downstream anchor')
    coding_stop = query[item['query_start']-1:item['stop_end']]
    protein = str(Seq(coding_stop).translate(table=11))
    if len(protein) != item['aa_length'] + 1 or not protein.startswith('M') or not protein.endswith('*') or '*' in protein[:-1]:
        raise ValueError('Unexpected integrase translation')
    shared_length = item['shared_coding_bases'] + item['stop_end'] - item['coding_end']
    integrase_prefix, shared = coding_stop[:-shared_length], coding_stop[-shared_length:]
    shared_start = item['main_overlap_start'] - 1
    shared_end = shared_start + shared_length
    anchor = query[item['coding_end']-item['shared_coding_bases']:item['anchor_end']]
    if main_seq[shared_start:shared_start+len(anchor)] != anchor or main_seq[shared_start:shared_end] != shared:
        raise ValueError('Integrase-to-main exact anchor mismatch')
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
    integrase = {'id':config['integrase']['id'],'kind':'protein','name':config['integrase']['name'],
                 'path':'integrase','start':1,'end':len(coding_stop),'strand':'+','aa_length':config['integrase']['aa_length'],
                 'evidence':config['integrase']['evidence']}
    annotations.append(integrase)
    palette = ['#0072B2','#D55E00','#009E73','#CC79A7','#E69F00','#332288','#44AA99','#AA4499','#882255','#117733','#999933','#661100','#6699CC','#AA4466','#4477AA','#228833','#EE6677','#66CCEE','#CCBB44','#AA3377','#BBBBBB','#44AAFF','#994400','#006666','#774488','#CC3311','#332244','#779933','#D46A9B']
    color = {a['id']:palette[i % len(palette)] for i,a in enumerate(annotations)}
    def blocks(label, sequence, coverage, split_points=()):
        relevant = [(a, a['start'], a['end']) for a in annotations if a['path'] == label]
        if label == 'main': relevant.append((integrase, shared_start+1, shared_end))
        cuts = {0, len(sequence), *split_points}
        for a, start, end in relevant:
            if not 1 <= start <= end <= len(sequence): raise ValueError('Invalid annotation bounds '+a['id'])
            cuts.update((start-1,end))
        cuts = sorted(cuts); result=[]
        for i,(a,b) in enumerate(zip(cuts,cuts[1:]), 1):
            if a == b: continue
            features=[feature for feature,start,end in relevant if start-1 < b and end > a]
            c = '#777777' if not features else color[features[0]['id']] if len(features)==1 else '#663399'
            result.append({'id':f'{label[0].upper()}{i:03}', 'sequence':sequence[a:b], 'start':a, 'end':b,
                           'depth':sum(coverage[a:b])/(b-a), 'features':features, 'color':c})
        return result
    main_blocks=blocks('main',main_seq,main_cov,[main_ends[junction]])
    branch_blocks=blocks('branch',branch_seq,branch_cov)
    before=next(b for b in main_blocks if b['end']==main_ends[junction])
    shared_block=next(b for b in main_blocks if b['start']==shared_start and b['end']==shared_end)
    integrase_block={'id':'I001','sequence':integrase_prefix,'depth':None,'features':[integrase],'color':color[integrase['id']]}
    with open(args.output_gfa,'w') as f:
        f.write('H\tVN:Z:1.0\tDS:Z:Coverage-prioritized paths; annotations are predictions\n')
        for b in main_blocks+branch_blocks+[integrase_block]:
            annotation=json.dumps(b['features'],separators=(',',':'),ensure_ascii=True)
            depth_tag = '\tND:Z:unavailable' if b['depth'] is None else f"\tDP:f:{b['depth']:.6f}"
            f.write(f"S\t{b['id']}\t{b['sequence']}{depth_tag}\tCL:Z:{b['color']}\tAN:Z:{annotation}\n")
        for blocks_ in (main_blocks,branch_blocks):
            for a,b in zip(blocks_,blocks_[1:]): f.write(f"L\t{a['id']}\t+\t{b['id']}\t+\t0M\n")
        f.write(f"L\t{before['id']}\t+\t{branch_blocks[0]['id']}\t+\t0M\n")
        f.write(f"L\t{integrase_block['id']}\t+\t{shared_block['id']}\t+\t0M\n")
        f.write('P\tmain\t'+','.join(b['id']+'+' for b in main_blocks)+'\t*\n')
        f.write('P\ttrna_branch\t'+','.join([before['id']+'+']+[b['id']+'+' for b in branch_blocks])+'\t*\n')
        f.write('P\t'+integrase['id']+'\t'+integrase_block['id']+'+,'+shared_block['id']+'+\t*\n')
    with open(args.output_fasta,'w') as f:
        for name,s in [('main',main_seq),('trna_branch_after_junction',branch_seq),(integrase['id'],coding_stop)]:
            f.write('>'+name+'\n')
            for i in range(0,len(s),80):f.write(s[i:i+80]+'\n')
    print('main',len(main_seq),'bp;',len(main_blocks),'blocks; branch',len(branch_seq),'bp;',len(branch_blocks),'blocks; junction',main_ends[junction])
    print('main proteins',sum(a['path']=='main' for a in annotations),'branch proteins',sum(a['path']=='branch' and a['kind']=='protein' for a in annotations),'branch tRNAs',sum(a['path']=='branch' and a['kind']=='tRNA' for a in annotations))
    print('integrase',len(coding_stop),'bp including stop; shared coding bases',config['integrase']['shared_coding_bases'])


if __name__ == '__main__': main()
