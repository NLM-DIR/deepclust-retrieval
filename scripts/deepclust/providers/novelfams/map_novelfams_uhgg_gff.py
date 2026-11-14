#!/usr/bin/env python3
"""Map exact UHGG gene IDs in NovelFams hits to original embedded-GFF contigs."""

import argparse
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('hits', 'gff', 'fasta', 'mapping', 'receipt'):
        p.add_argument('--' + name, required=True, type=Path)
    p.add_argument('--genome-name', required=True)
    p.add_argument('--source-url', required=True)
    p.add_argument('--genetic-code', required=True, type=int, choices=[11])
    a = p.parse_args()
    targets = {}
    with a.hits.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            native = row['protein_id'].split('_', 1)[1]
            fields = native.split('@')
            if len(fields) >= 3 and fields[:2] == ['UHGG', a.genome_name]:
                targets[fields[2]] = row
    if not targets:
        raise ValueError('No requested genes for the specified source genome')
    features = {}
    sequences = {}
    fasta = False
    header = None
    with (gzip.open(a.gff, 'rt') if a.gff.suffix == '.gz' else a.gff.open()) as f:
        for line in f:
            if line.startswith('##FASTA'):
                fasta = True
                continue
            if fasta:
                if line.startswith('>'):
                    header = line[1:].strip().split()[0]
                    if header in sequences:
                        raise ValueError('Duplicate contig ID')
                    sequences[header] = []
                elif header is not None:
                    sequences[header].append(line.strip())
            elif not line.startswith('#'):
                cols = line.rstrip('\n').split('\t')
                if len(cols) != 9 or cols[2] != 'CDS':
                    continue
                attributes = dict(x.split('=', 1) for x in cols[8].split(';') if '=' in x)
                gene = attributes.get('ID')
                if gene in targets:
                    if gene in features:
                        raise ValueError('Multiple CDS features for ' + gene)
                    features[gene] = cols
    if set(features) != set(targets):
        raise ValueError('Some exact requested gene IDs are absent from the original GFF')
    codons = dict(zip((''.join(c) for c in itertools.product('TCAG', repeat=3)),
                      'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
    matches = []
    selected = {}
    for gene, feature in features.items():
        contig, _, _, start, end, _, strand, phase, _ = feature
        sequence = ''.join(sequences[contig]).upper()
        cds = sequence[int(start)-1:int(end)]
        if strand == '-':
            cds = cds.translate(str.maketrans('ACGTRYMKSWBDHVN', 'TGCAYRKMSWVHDBN'))[::-1]
        cds = cds[int(phase):]
        if len(cds) % 3:
            raise ValueError('Incomplete CDS codon')
        protein = ''.join(codons.get(cds[i:i+3], 'X') for i in range(0, len(cds), 3))
        if protein and cds[:3] in {'TTG', 'CTG', 'ATT', 'ATC', 'ATA', 'ATG', 'GTG'}:
            protein = 'M' + protein[1:]
        if protein.rstrip('*') != targets[gene]['sequence'].rstrip('*'):
            raise ValueError('Protein translation mismatch for the exact source gene ' + gene)
        selected[contig] = sequence
        matches.append(dict(protein_id=targets[gene]['protein_id'], gene_id=gene,
                            contig_id=contig, start=int(start), end=int(end), strand=strand,
                            full_contig_length=len(sequence), protein_translation_verified=True))
    for path in (a.fasta, a.mapping, a.receipt):
        path.parent.mkdir(parents=True, exist_ok=True)
    with a.fasta.open('w') as f:
        for contig, sequence in selected.items():
            f.write('>' + contig + '\n')
            for i in range(0, len(sequence), 80):
                f.write(sequence[i:i+80] + '\n')
    with a.mapping.open('w') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['protein_id', 'contig_id'])
        writer.writerows((x['protein_id'], x['contig_id']) for x in matches)
    receipt = dict(source_url=a.source_url, genome_name=a.genome_name,
                   source_gff_sha256=hashlib.sha256(a.gff.read_bytes()).hexdigest(),
                   genetic_code=a.genetic_code, matches=matches,
                   evidence='Exact original GFF gene ID to contig ID; translation validates that mapping; full embedded nucleotide contig retained')
    a.receipt.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt))


if __name__ == '__main__':
    main()
