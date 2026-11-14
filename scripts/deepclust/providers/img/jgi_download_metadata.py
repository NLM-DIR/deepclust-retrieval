#!/usr/bin/env python3
"""Cache public JGI project and file metadata in a local SQLite catalogue."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import json
from pathlib import Path
import sqlite3
import urllib.parse

from scripts.deepclust.common.nucleotide_common import Client, now, write_json, jgi_project
from scripts.deepclust.providers.img.img_project_cache import ProjectCache


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--limit', type=int, default=default_value(__file__, 'limit'))
    parser.add_argument('--project-cache',type=Path,required=True)
    args = parser.parse_args()
    directory = args.root / 'jgi'
    client = Client(args.project_cache/'http')
    project_cache=ProjectCache(args.project_cache)
    db = sqlite3.connect(args.project_cache/'catalogue'/'project_files.sqlite')
    db.execute('CREATE TABLE IF NOT EXISTS projects(project TEXT PRIMARY KEY, status TEXT, taxon_ids TEXT, metadata TEXT, error TEXT)')
    db.execute('CREATE TABLE IF NOT EXISTS files(project TEXT, file_id TEXT, file_name TEXT, file_status TEXT, metadata TEXT, PRIMARY KEY(project,file_id))')
    projects = []
    seen=set()
    with (directory / 'proteins.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            project = jgi_project(row['protein_id'])
            if project is None:continue
            if project not in seen:
                projects.append(project)
                seen.add(project)
    if args.limit:
        projects = projects[:args.limit]
    for number, project in enumerate(projects, 1):
        if db.execute('SELECT 1 FROM projects WHERE project=?', (project,)).fetchone():
            continue
        url = 'https://files.jgi.doe.gov/search/?' + urllib.parse.urlencode(dict(q=project, x=50))
        try:
            metadata = client.json(url)
            if metadata.get('next_page'):
                raise ValueError('Search is paginated: refine project query before accepting catalogue')
            taxa = set()
            matches = []
            for organism in metadata.get('organisms', []):
                for record in organism.get('files', []):
                    img = record.get('metadata', {}).get('img', {})
                    # Exact GOLD project matching prevents mixing similarly named projects.
                    if project.startswith('Ga') and img.get('analysis_project_id') != project:
                        continue
                    if img.get('taxon_oid'):
                        taxa.add(str(img['taxon_oid']))
                    matches.append(record)
                    db.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?,?)',
                               (project, record['_id'], record.get('file_name', record.get('name','')),
                                record.get('file_status',''), json.dumps(record)))
            if not matches:
                status = 'no_exact_project_match'
            else:
                status = 'cached'
                key=project_cache.project(project,next(iter(taxa)) if len(taxa)==1 else None)
                project_cache.record_inventory(key,matches)
            db.execute('INSERT INTO projects VALUES (?,?,?,?,?)', (project, status, json.dumps(sorted(taxa)), json.dumps(metadata), ''))
        except Exception as error:
            db.execute('INSERT INTO projects VALUES (?,?,?,?,?)', (project, 'error', '[]', '{}', repr(error)))
        db.commit()
        if number % 10 == 0 or number == len(projects):
            result = dict(updated=now(), projects=dict(db.execute('SELECT status,COUNT(*) FROM projects GROUP BY status').fetchall()),
                          files=db.execute('SELECT COUNT(*) FROM files').fetchone()[0], target_projects=len(projects))
            write_json(directory / 'metadata_status.json', result)
            print(json.dumps(result), flush=True)
    with (directory / 'project_to_img.tsv').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['project_id', 'status', 'img_taxon_ids'])
        for project, status, taxa in db.execute('SELECT project,status,taxon_ids FROM projects ORDER BY project'):
            writer.writerow([project, status, ','.join(json.loads(taxa))])


if __name__ == '__main__':
    main()
