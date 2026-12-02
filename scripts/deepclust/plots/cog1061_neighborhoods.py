#!/usr/bin/env python3
"""Build COG2024 gene neighborhoods for all locations of tree proteins."""
import argparse
import bisect
import collections
import csv
import gzip
import heapq
import json
import re
import urllib.request


def genes(path):
    with gzip.open(path, 'rt', encoding='utf-8') as f:
        for row in csv.reader(f, delimiter='\t'):
            if len(row) != 6:
                raise ValueError('Unexpected COG gene table row: '+repr(row))
            gene, position, strand, assembly, nucleotide, protein = row
            points = [int(x) for x in re.findall(r'\d+', position)]
            if not points or strand not in ('+', '-'):
                raise ValueError('Unrecognized coordinates: '+repr(row))
            yield {'gene': gene, 'position': position, 'strand': strand,
                   'assembly': assembly, 'nucleotide': nucleotide,
                   'protein': protein, 'start': min(points), 'end': max(points)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for option in ('proteins', 'genes', 'assignments', 'definitions-url', 'output'):
        p.add_argument('--'+option, required=True)
    a = p.parse_args()
    proteins = json.load(open(a.proteins))
    targets = {x['source_protein_id'] for x in proteins}
    anchors = collections.defaultdict(list)
    seen = set()
    for g in genes(a.genes):
        if g['protein'] not in targets:
            continue
        k = tuple(g[x] for x in ('assembly', 'nucleotide', 'gene', 'protein', 'position', 'strand'))
        if k in seen:
            continue
        seen.add(k)
        g['before'], g['after'] = [], []
        anchors[(g['assembly'], g['nucleotide'])].append(g)
    for group in anchors.values():
        group.sort(key=lambda g: (g['start'], g['end'], g['gene']))
    print('Located',len(seen),'central loci on',len(anchors),'assembly/nucleotide pairs',flush=True)
    starts = {k:[x['start'] for x in v] for k,v in anchors.items()}
    serial = 0
    for g in genes(a.genes):
        key = (g['assembly'],g['nucleotide'])
        if key not in anchors:
            continue
        group = anchors[key]
        # Any anchor can have at most five retained genes in each direction.
        # For correctness when anchors cluster, inspect all anchors on this contig.
        for anchor in group:
            if all(g[x] == anchor[x] for x in ('gene','protein','position','strand')):
                continue
            delta = g['start'] - anchor['start']
            if delta == 0:
                # Distinguish genes with the same start by their full genomic ordering.
                delta = -1 if (g['end'],g['gene'],g['protein']) < (anchor['end'],anchor['gene'],anchor['protein']) else 1
            side = 'before' if delta < 0 else 'after'
            # Keep the five nearest ordered genes, not the five nearest proteins by sequence.
            score = (g['start'],g['end'],g['gene'],g['protein'])
            order = score if side == 'before' else (-score[0],-score[1])
            serial += 1
            item = (order,serial,g)
            heap = anchor[side]
            if len(heap)<5:
                heapq.heappush(heap,item)
            elif item[0] > heap[0][0]:
                heapq.heapreplace(heap,item)
    lookup = set()
    for group in anchors.values():
        for anchor in group:
            for _,_,g in anchor['before'] + anchor['after']:
                lookup.add((g['assembly'],g['gene'],g['protein']))
            lookup.add((anchor['assembly'],anchor['gene'],anchor['protein']))
    print('Looking up COGs for',len(lookup),'distinct gene/assembly/protein keys',flush=True)
    cog = collections.defaultdict(list)
    with open(a.assignments, newline='') as f:
        for row in csv.reader(f):
            if len(row)<7:
                raise ValueError('Unexpected assignment row')
            key=(row[1],row[0],row[2])
            if key in lookup and row[6] not in cog[key]:
                cog[key].append(row[6])
    with urllib.request.urlopen(a.definitions_url, timeout=60) as response:
        definitions={row[0]:row[2] for row in csv.reader((line.decode('utf-8') for line in response),delimiter='\t') if len(row)>=3}
    result=collections.defaultdict(list)
    for group in anchors.values():
        for anchor in group:
            before=sorted((x[2] for x in anchor.pop('before')),key=lambda g:(g['start'],g['end'],g['gene'],g['protein']))
            after=sorted((x[2] for x in anchor.pop('after')),key=lambda g:(g['start'],g['end'],g['gene'],g['protein']))
            neighborhood=before+[anchor]+after
            if anchor['strand']=='-': neighborhood.reverse()
            index=neighborhood.index(anchor)
            entries=[]
            for j,g in enumerate(neighborhood):
                ids=cog.get((g['assembly'],g['gene'],g['protein']),[])
                entries.append({**g,'offset':j-index,'cogs':ids})
            result[anchor['protein']].append({'assembly':anchor['assembly'],'nucleotide':anchor['nucleotide'],'gene':anchor['gene'],'genes':entries})
    with open(a.output,'w') as f:
        json.dump({'neighborhoods':result,'cog_names':definitions,'unresolved':sorted(targets-result.keys())},f,separators=(',',':'))
    print('Wrote',a.output,'proteins',len(result),'unresolved',len(targets-result.keys()),flush=True)


if __name__=='__main__':
    main()
