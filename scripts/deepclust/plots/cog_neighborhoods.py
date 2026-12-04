#!/usr/bin/env python3
"""Build COG2024 gene neighborhoods for all locations of tree proteins."""
import argparse
import collections
import csv
import gzip
import heapq
import json
import re
import urllib.request
from pathlib import Path


def genes(path, proteins=None, contigs=None):
    with gzip.open(path, 'rt', encoding='utf-8') as f:
        for row in csv.reader(f, delimiter='\t'):
            if len(row) != 6:
                raise ValueError('Unexpected COG gene table row: '+repr(row))
            gene, position, strand, assembly, nucleotide, protein = row
            if proteins is not None and protein not in proteins:
                continue
            if contigs is not None and (assembly,nucleotide) not in contigs:
                continue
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
    p.add_argument('--protein-names', help='Optional TSV with protein_id and protein_name columns')
    a = p.parse_args()
    if Path(a.output).exists():
        raise FileExistsError(a.output)
    proteins = json.load(open(a.proteins))
    targets = {x['source_protein_id'] for x in proteins}
    anchors = collections.defaultdict(list)
    seen = set()
    for g in genes(a.genes, proteins=targets):
        k = tuple(g[x] for x in ('assembly', 'nucleotide', 'gene', 'protein', 'position', 'strand'))
        if k in seen:
            continue
        seen.add(k)
        g['before'], g['after'] = [], []
        anchors[(g['assembly'], g['nucleotide'])].append(g)
    for group in anchors.values():
        group.sort(key=lambda g: (g['start'], g['end'], g['gene']))
    print('Located',len(seen),'central loci on',len(anchors),'assembly/nucleotide pairs',flush=True)
    serial = 0
    for g in genes(a.genes, contigs=anchors):
        key = (g['assembly'],g['nucleotide'])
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
                lookup.add(g['protein'])
            lookup.add(anchor['protein'])
    print('Looking up COGs for',len(lookup),'distinct protein accessions',flush=True)
    cog = collections.defaultdict(set)
    with open(a.assignments, newline='') as f:
        for row in csv.reader(f):
            if len(row)<7:
                raise ValueError('Unexpected assignment row')
            if row[2] in lookup:
                cog[row[2]].add(row[6])
    with urllib.request.urlopen(a.definitions_url, timeout=60) as response:
        definitions={row[0]:row[2] for row in csv.reader((line.decode('utf-8') for line in response),delimiter='\t') if len(row)>=3}
    names = {}
    if a.protein_names:
        with open(a.protein_names, newline='', encoding='utf-8') as f:
            reader = csv.DictReader(f, delimiter='\t')
            if not {'protein_id', 'protein_name'}.issubset(reader.fieldnames or []):
                raise ValueError('Protein-name TSV requires protein_id and protein_name columns')
            for row in reader:
                accession, name = row['protein_id'], row['protein_name']
                if accession in lookup and name:
                    if accession in names and names[accession] != name:
                        raise ValueError('Conflicting names for '+accession)
                    names[accession] = name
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
                ids=sorted(cog.get(g['protein'],()))
                entries.append({**g,'offset':j-index,'cogs':ids})
            result[anchor['protein']].append({'assembly':anchor['assembly'],'nucleotide':anchor['nucleotide'],'gene':anchor['gene'],'genes':entries})
    with open(a.output,'x') as f:
        json.dump({'neighborhoods':result,'cog_names':definitions,'protein_names':names,'unresolved':sorted(targets-result.keys())},f,separators=(',',':'))
    print('Wrote',a.output,'proteins',len(result),'unresolved',len(targets-result.keys()),flush=True)


if __name__=='__main__':
    main()
