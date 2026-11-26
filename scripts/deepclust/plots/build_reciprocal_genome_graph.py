#!/usr/bin/env python3
"""Construct genome-pair reciprocal best-bit-score links from MMseqs2 TSV."""
import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--members', type=Path, required=True)
    p.add_argument('--annotations', type=Path, required=True)
    p.add_argument('--hits', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    a = p.parse_args()
    with a.members.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assignments = defaultdict(set)
    for r in rows:
        assignments[r['protein_id']].add(r['assembly_id'])
    if any(len(v) != 1 for v in assignments.values()):
        raise ValueError('a protein is assigned to more than one genome')
    ids = sorted(assignments)
    n = len(ids)
    index = {pid:i for i,pid in enumerate(ids)}
    genomes = [next(iter(assignments[pid])) for pid in ids]
    groups = defaultdict(list)
    for i, genome in enumerate(genomes):
        groups[genome].append(i)
    with a.annotations.open() as f:
        metadata = {r['protein_id']:r for r in csv.DictReader(f, delimiter='\t')}
    if not set(ids).issubset(metadata):
        raise ValueError('missing protein annotations')
    scores = np.full((n,n), np.nan, dtype=np.float32)
    evalues = np.full((n,n), np.nan, dtype=np.float64)
    total = 0
    with a.hits.open() as f:
        for line in f:
            row = line.rstrip('\n').split('\t')
            i,j = index[row[0]], index[row[1]]
            if not np.isnan(scores[i,j]):
                raise ValueError('duplicate directed alignment')
            evalues[i,j], scores[i,j] = float(row[2]), float(row[3])
            total += 1
    if total != n*n or np.isnan(scores).any() or np.isnan(evalues).any():
        raise ValueError('incomplete all-against-all matrix')
    print('Loaded', n, 'proteins and', total, 'directed pair scores', flush=True)
    best = np.zeros((n,n), dtype=bool)
    for genome, js in groups.items():
        block = scores[:, js]
        maxima = block.max(axis=1)
        best[:, js] = block == maxima[:,None]
        best[np.ix_(js,js)] = False
    reciprocal = best & best.T
    src, dst = np.nonzero(np.triu(reciprocal, 1))
    degrees = reciprocal.sum(axis=1)
    comp_count, comp = connected_components(csr_matrix(reciprocal), directed=False)
    sizes = sorted(np.bincount(comp).tolist(), reverse=True)
    a.output_dir.mkdir(parents=True, exist_ok=True)
    nodes = a.output_dir/'nodes.tsv'
    edges = a.output_dir/'reciprocal_best_hits.tsv.gz'
    summary = a.output_dir/'summary.json'
    if any(x.exists() for x in (nodes,edges,summary)):
        raise FileExistsError('graph output already exists')
    with nodes.open('x', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['protein_id','assembly_id','organism','protein_name','full_lineage','degree','component'])
        for i,pid in enumerate(ids):
            r = metadata[pid]
            w.writerow([pid,genomes[i],r['organism'],r['protein_name'],r['full_lineage'],int(degrees[i]),int(comp[i])])
    with gzip.open(edges, 'xt', compresslevel=1, newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['protein_1','protein_2','bitscore_1_to_2','bitscore_2_to_1','evalue_1_to_2','evalue_2_to_1'])
        for i,j in zip(src,dst):
            w.writerow([ids[i],ids[j],f'{scores[i,j]:g}',f'{scores[j,i]:g}',f'{evalues[i,j]:.8g}',f'{evalues[j,i]:.8g}'])
    result={'source':'MMseqs2 all-against-all restricted to COG2024 COG1061 members',
        'definition':'reciprocal highest reported bit score per target genome; preserve ties; exclude within-genome pairs; no significance cutoff',
        'score_precision':'bit scores are the integer values reported by MMseqs2',
        'proteins':n,'genomes':len(groups),'directed_alignments':total,'undirected_edges':len(src),
        'connected_components':comp_count,'component_sizes':sizes,'isolates':int((degrees==0).sum()),
        'min_degree':int(degrees.min()),'median_degree':float(np.median(degrees)),'max_degree':int(degrees.max()),
        'max_degree_proteins':[ids[i] for i in np.flatnonzero(degrees==degrees.max())]}
    summary.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result), flush=True)

if __name__ == '__main__':
    main()
