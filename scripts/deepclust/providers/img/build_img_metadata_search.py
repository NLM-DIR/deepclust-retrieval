#!/usr/bin/env python3
"""Build a general searchable IMG/GOLD snapshot, independent of any BLAST input."""

import argparse
import csv
import datetime
import json
from pathlib import Path
import sqlite3


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('gold-db', 'img-catalogue', 'output'):
        p.add_argument('--' + name, required=True, type=Path)
    a = p.parse_args()
    if a.output.exists():
        raise FileExistsError(a.output)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = a.output.with_suffix('.building.sqlite')
    if temporary.exists():
        raise FileExistsError(temporary)
    source = sqlite3.connect(a.gold_db.resolve().as_uri() + '?mode=ro', uri=True)
    db = sqlite3.connect(temporary)
    print('Copying complete GOLD tables', flush=True)
    source.backup(db)
    source.close()
    with a.img_catalogue.open() as f:
        reader = csv.DictReader(f, delimiter='\t')
        fields = reader.fieldnames
        db.execute('CREATE TABLE current_img (' + ','.join('"' + k + '" TEXT' for k in fields) + ')')
        db.executemany('INSERT INTO current_img VALUES (' + ','.join('?' for _ in fields) + ')',
                       ([row[k] for k in fields] for row in reader))
    db.execute('CREATE UNIQUE INDEX current_img_taxon ON current_img(img_taxon_id)')
    db.execute('CREATE INDEX current_img_project ON current_img(project_id)')
    db.execute('CREATE INDEX current_img_type ON current_img(dataset_type)')
    db.execute('CREATE VIRTUAL TABLE project_search USING fts5(record_kind UNINDEXED, accession, name, description)')
    db.execute('INSERT INTO project_search SELECT ?,project_id,name,domain || " " || dataset_type || " " || img_taxon_id || " " || sequencing_project_id FROM current_img', ('current_img',))
    for table, kind in [('analysis_projects', 'gold_analysis'), ('sequencing_projects', 'gold_sequencing')]:
        print('Indexing ' + table, flush=True)
        def records():
            for accession, name, raw in db.execute('SELECT gold_id,name,metadata FROM ' + table):
                metadata = json.loads(raw)
                # Keep personal contact metadata out of the search index.
                description = ' '.join(str(v) for k, v in metadata.items() if 'CONTACT' not in k)
                yield kind, accession, name, description
        db.executemany('INSERT INTO project_search VALUES (?,?,?,?)', records())
        db.commit()
    db.execute('CREATE TABLE snapshot (metadata TEXT)')
    counts = {table: db.execute('SELECT COUNT(*) FROM ' + table).fetchone()[0]
              for table in ('current_img', 'analysis_projects', 'sequencing_projects', 'project_search')}
    assert counts['project_search'] == sum(counts[t] for t in ('current_img', 'analysis_projects', 'sequencing_projects'))
    assert db.execute("SELECT count(*) FROM project_search WHERE project_search MATCH 'rumen'").fetchone()[0] > 0
    receipt = dict(created=datetime.datetime.now().astimezone().isoformat(), counts=counts,
                   gold_source=str(a.gold_db), img_source=str(a.img_catalogue),
                   note='General catalogue, independent of BLAST. GOLD includes historical and non-IMG projects; current_img separately identifies the public IMG snapshot. Duplicate FTS hits across record kinds represent distinct metadata records, not unique projects.')
    db.execute('INSERT INTO snapshot VALUES (?)', (json.dumps(receipt),))
    db.commit()
    if db.execute('PRAGMA quick_check').fetchone()[0] != 'ok':
        raise ValueError('SQLite integrity check failed')
    db.close()
    temporary.replace(a.output)
    a.output.with_suffix('.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt), flush=True)


if __name__ == '__main__':
    main()
