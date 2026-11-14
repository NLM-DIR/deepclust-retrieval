#!/usr/bin/env python3
"""Split expanded DIAMOND rows by protein source and prepare ranked retrieval tasks."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import hashlib
import json
from pathlib import Path

from scripts.deepclust.common.nucleotide_common import source_of, write_json


def prepare(input_path, root):
    if (root / 'manifest.json').exists():
        raise FileExistsError('Existing manifest: use existing source jobs to resume')
    root.mkdir(parents=True, exist_ok=True)
    subjects, fields, proteins = set(), None, {}
    handles, writers, row_counts = {}, {}, {}
    with input_path.open() as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames
        required = ['sseqid', 'bitscore', 'member_id', 'member_sequence']
        if any(x not in fields for x in required):
            raise ValueError('Input must be the expanded cluster TSV')
        try:
            for row in reader:
                source = source_of(row['member_id'])
                subjects.add(row['sseqid'])
                if source not in writers:
                    directory = root / source
                    directory.mkdir()
                    handles[source] = (directory / 'hits.tsv').open('x', newline='')
                    writers[source] = csv.DictWriter(handles[source], fieldnames=fields, delimiter='\t', lineterminator='\n')
                    writers[source].writeheader()
                    row_counts[source] = 0
                writers[source].writerow(row)
                row_counts[source] += 1
                key = row['member_id']
                old = proteins.get(key)
                if old and old['sequence'] != row['member_sequence']:
                    raise ValueError('Conflicting protein sequence for ' + key)
                score = float(row['bitscore'])
                if old is None or score > old['bitscore']:
                    proteins[key] = dict(protein_id=key, sequence=row['member_sequence'], source=source, bitscore=score)
        finally:
            for handle in handles.values():
                handle.close()
    per_source = {}
    for source in writers:
        rows = [r for r in proteins.values() if r['source'] == source]
        rows.sort(key=lambda r: (r['protein_id'] not in subjects, -r['bitscore'], r['protein_id']))
        with (root / source / 'proteins.tsv').open('x', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['protein_id', 'sequence', 'priority', 'best_cluster_bitscore', 'original_subject'])
            for priority, row in enumerate(rows):
                writer.writerow([row['protein_id'], row['sequence'], priority, row['bitscore'], int(row['protein_id'] in subjects)])
        per_source[source] = dict(proteins=len(rows), original_subjects=sum(r['protein_id'] in subjects for r in rows), input_rows=row_counts[source])
    result = dict(input=str(input_path), input_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),
                  proteins=len(proteins), original_subjects=len(subjects), input_rows=sum(row_counts.values()), sources=per_source)
    write_json(root / 'manifest.json', result)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--root', type=Path, required=True)
    args = parser.parse_args()
    prepare(args.input, args.root)
