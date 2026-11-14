#!/usr/bin/env python3
"""Export IMG hit-project descriptors from cached, official metadata."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import collections
import csv
import datetime
import json
from pathlib import Path
import re
import sqlite3

from scripts.deepclust.common.nucleotide_common import jgi_project


def connect(path):
    return sqlite3.connect(path.resolve().as_uri() + '?mode=ro', uri=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('hits', 'audit', 'img-catalogue', 'gold-db', 'queue', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args()
    counts = collections.Counter()
    originals = collections.Counter()
    unparsed = 0
    with a.hits.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            label = jgi_project(row['protein_id'])
            if label is None:
                unparsed += 1
                continue
            counts[label] += 1
            originals[label] += int(row.get('original_subject', '0'))
    current = collections.defaultdict(list)
    with a.img_catalogue.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            current[row['project_id']].append(row)
    audit = {r[0]: r[1:] for r in connect(a.audit).execute(
        'SELECT project,status,checked,error FROM projects')}
    queued = set()
    for (raw,) in connect(a.queue).execute('SELECT metadata FROM files'):
        queued.update(json.loads(raw).get('projects', []))
    gold = connect(a.gold_db)
    environments = collections.defaultdict(list)
    for label, raw in gold.execute('SELECT gold_id,metadata FROM sra_img_projects'):
        environments[label].append(json.loads(raw))
    fields = ['hit_project_label', 'protein_count', 'original_subject_protein_count',
              'project_name', 'dataset_type', 'domain', 'img_taxon_ids',
              'sequencing_project_ids', 'study_ids', 'sra_accessions',
              'ncbi_bioprojects', 'ncbi_biosamples', 'genbank_assemblies',
              'sequencing_strategy', 'project_status', 'ecosystem',
              'ecosystem_category', 'ecosystem_type', 'ecosystem_subtype',
              'specific_ecosystem', 'genome_sizes_bp', 'gene_counts',
              'metadata_source', 'in_current_public_img', 'in_download_queue',
              'file_availability', 'availability_checked', 'inventory_error']
    sources = collections.Counter()
    def joined(values):
        return ' | '.join(sorted({str(v) for v in values if v not in ('', None)}))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with a.output.open('w') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        for label in sorted(counts, key=lambda x: (-counts[x], x)):
            cs = current.get(label, [])
            g = gold.execute('SELECT name,type,img_taxon_ids,genbank,metadata FROM analysis_projects WHERE gold_id=?', (label,)).fetchone()
            gm = json.loads(g[4]) if g else {}
            seqs = []
            for gp in re.findall(r'Gp\d+', gm.get('AP PROJECT GOLD IDS', '')):
                found = gold.execute('SELECT metadata FROM sequencing_projects WHERE gold_id=?', (gp,)).fetchone()
                if found:
                    seqs.append(json.loads(found[0]))
            env = environments.get(label, [])
            source = '+'.join(x for x, ok in [('IMG', bool(cs)), ('GOLD', bool(g))] if ok) or 'unresolved'
            sources[source] += 1
            status, checked, error = audit.get(label, ('not_audited', '', ''))
            row = dict(hit_project_label=label, protein_count=counts[label], original_subject_protein_count=originals[label],
                       project_name=joined([c['name'] for c in cs]) or (g[0] if g else ''),
                       dataset_type=joined([c['dataset_type'] for c in cs]) or (g[1] if g else ''),
                       domain=joined(c['domain'] for c in cs),
                       img_taxon_ids=joined(c['img_taxon_id'] for c in cs) or (g[2] if g else ''),
                       sequencing_project_ids=gm.get('AP PROJECT GOLD IDS', ''), study_ids=gm.get('AP STUDY GOLD ID', ''),
                       sra_accessions=joined([gm.get('AP NCBI SRA IDS', '')] + [s.get('SRA EXPERIMENT IDS', '') for s in seqs]),
                       ncbi_bioprojects=joined(s.get('NCBI BIOPROJECT ACCESSION', '') for s in seqs),
                       ncbi_biosamples=joined(s.get('NCBI BIOSAMPLE ACCESSION', '') for s in seqs),
                       genbank_assemblies=g[3] if g else '',
                       sequencing_strategy=joined(s.get('SEQUENCING STRATEGY', '') for s in seqs),
                       project_status=joined(s.get('PROJECT STATUS', '') for s in seqs),
                       genome_sizes_bp=joined(c['genome_size'] for c in cs) or gm.get('AP ESTIMATED SIZE', ''),
                       gene_counts=joined(c['gene_count'] for c in cs) or gm.get('AP GENE COUNT', ''),
                       metadata_source=source, in_current_public_img=bool(cs), in_download_queue=label in queued,
                       file_availability=status, availability_checked=checked, inventory_error=error)
            for field in ('ecosystem', 'ecosystem_category', 'ecosystem_type', 'ecosystem_subtype', 'specific_ecosystem'):
                row[field] = joined(e.get('BIOSAMPLE ' + field.upper().replace('_', ' '), '') for e in env)
            w.writerow(row)
    summary = dict(created=datetime.datetime.now().astimezone().isoformat(), project_labels=len(counts),
                   proteins_with_project_label=sum(counts.values()), proteins_without_project_label=unparsed,
                   metadata_sources=dict(sources), output=str(a.output),
                   note='Protein counts include cluster-expanded hits; blank fields mean unavailable metadata. Availability is a dated inventory snapshot, not a live restoration check.',
                   inputs={k: str(v) for k, v in vars(a).items() if k != 'output'})
    a.output.with_suffix('.summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
