#!/usr/bin/env python3
"""Attach nucleotide retrieval records to every original BLAST row without dropping failures."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import csv
import json
from pathlib import Path
import sqlite3

from scripts.deepclust.common.nucleotide_common import fasta_records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('hits', 'state', 'output'):
        p.add_argument('--' + name, required=True, type=Path)
    p.add_argument('--protein-column', required=True)
    p.add_argument('--sequence-mode', required=True, choices=['inline', 'path'])
    p.add_argument('--sqlite-timeout-seconds', required=True, type=float)
    a = p.parse_args()
    if a.sqlite_timeout_seconds <= 0:
        p.error('SQLite timeout must be positive')
    db = sqlite3.connect(a.state.resolve().as_uri() + '?mode=ro', uri=True, timeout=a.sqlite_timeout_seconds)
    metadata = {protein: (status, detail, json.loads(records)) for protein, status, detail, records in
                db.execute('SELECT protein,status,detail,records FROM tasks')}
    db.close()
    extra = ['nucleotide_status', 'nucleotide_reason', 'nucleotide_accession', 'nucleotide_length',
             'nucleotide_sequence', 'nucleotide_fasta_path', 'nucleotide_source_url', 'nucleotide_evidence']
    temporary = a.output.with_suffix(a.output.suffix + '.partial')
    a.output.parent.mkdir(parents=True, exist_ok=True)
    sequences = {}
    input_rows = output_rows = mapped_rows = 0
    with a.hits.open() as inp, temporary.open('w') as out:
        reader = csv.DictReader(inp, delimiter='\t')
        fields = reader.fieldnames
        if a.protein_column not in fields or set(extra) & set(fields):
            raise ValueError('Missing protein column or conflicting output columns')
        writer = csv.DictWriter(out, fieldnames=fields + extra, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in reader:
            input_rows += 1
            status, detail, records = metadata.get(row[a.protein_column], ('missing_task', 'Protein absent from state database', []))
            for record in records or [None]:
                result = dict(row, nucleotide_status=status, nucleotide_reason=detail)
                if record:
                    path = record['path']
                    sequence = ''
                    if a.sequence_mode == 'inline':
                        if path not in sequences:
                            with Path(path).open() as f:
                                content = list(fasta_records(f))
                            if len(content) != 1 or len(content[0][1]) != record['length']:
                                raise ValueError('Invalid full nucleotide record: ' + path)
                            sequences[path] = content[0][1]
                        sequence = sequences[path]
                    result.update(nucleotide_accession=record['nucleotide_id'], nucleotide_length=record['length'],
                                  nucleotide_sequence=sequence, nucleotide_fasta_path=path,
                                  nucleotide_source_url=record.get('source_url', ''), nucleotide_evidence=record.get('evidence', ''))
                    mapped_rows += 1
                writer.writerow(result)
                output_rows += 1
    assert output_rows >= input_rows
    temporary.replace(a.output)
    print(json.dumps(dict(input_rows=input_rows, output_rows=output_rows, mapped_rows=mapped_rows, output=str(a.output))))


if __name__ == '__main__':
    main()
