#!/usr/bin/env python3
"""Search the general IMG/GOLD metadata snapshot using SQLite full-text search."""

import argparse
import csv
from pathlib import Path
import sqlite3
import sys

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--db', required=True, type=Path)
p.add_argument('--query', required=True, help='SQLite FTS5 query, e.g. rumen OR groundwater')
p.add_argument('--kind', required=True, choices=['all', 'current_img', 'gold_analysis', 'gold_sequencing'])
p.add_argument('--limit', required=True, type=int)
a = p.parse_args()
if a.limit < 1:
    p.error('--limit must be positive')
db = sqlite3.connect(a.db.resolve().as_uri() + '?mode=ro', uri=True)
sql = 'SELECT record_kind,accession,name FROM project_search WHERE project_search MATCH ?'
parameters = [a.query]
if a.kind != 'all':
    sql += ' AND record_kind=?'
    parameters.append(a.kind)
sql += ' ORDER BY rank LIMIT ?'
parameters.append(a.limit)
w = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
w.writerow(['record_kind', 'accession', 'name'])
w.writerows(db.execute(sql, parameters))
db.close()
