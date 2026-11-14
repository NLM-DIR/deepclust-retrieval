#!/usr/bin/env python3
"""Audit required IMG project files without submitting restoration requests."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import sqlite3
import time
import urllib.parse

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.common.nucleotide_common import Client, now, write_json, jgi_project


def classify(files):
    kinds=collections.defaultdict(list)
    for f in files:
        name=f.get('file_name','').lower()
        img=f.get('metadata',{}).get('img',{})
        if img.get('file_type')=='download_bundle':kinds['bundle'].append(f)
        elif name.endswith(('.gff','.gff.gz')):kinds['gff'].append(f)
        elif name.endswith(('.fna','.fna.gz')) or ('contig' in name and name.endswith(('.fasta','.fasta.gz','.fa','.fa.gz'))):kinds['nucleotide'].append(f)
        elif 'names_map' in name:kinds['names_map'].append(f)
    states={k:sorted({f['file_status'] for f in v}) for k,v in kinds.items()}
    if 'RESTORED' in states.get('bundle',[]):status='restored_bundle_available'
    elif all('RESTORED' in states.get(k,[]) for k in ['gff','nucleotide']):status='required_files_on_disk'
    else:
        missing=[k for k in ['gff','nucleotide'] if 'RESTORED' not in states.get(k,[])]
        archive_states={'PURGED','RESTORE_REGISTERED','RESTORE_IN_PROGRESS','RESTORING'}
        archived_bundle=bool(set(states.get('bundle',[]))&archive_states)
        archived_required=any(set(states.get(k,[]))&archive_states for k in missing)
        status='requires_restoration' if archived_bundle or archived_required else 'inventory_incomplete'
    return status,states


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--hits',type=Path,required=True)
    parser.add_argument('--batch-size',type=int,default=default_value(__file__, 'batch_size'))
    parser.add_argument('--original-only',action='store_true')
    args=parser.parse_args()
    cache=ProjectCache(args.root);client=Client(args.root/'http')
    db=sqlite3.connect(args.root/'catalogue/restoration_audit.sqlite')
    db.execute('CREATE TABLE IF NOT EXISTS projects(project TEXT PRIMARY KEY,original_subject INTEGER,status TEXT,states TEXT,file_count INTEGER,checked TEXT,error TEXT)')
    projects={}
    with args.hits.open() as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            original=int(row.get('original_subject','0'))
            if args.original_only and not original:continue
            name=jgi_project(row['protein_id'])
            if name is None:continue
            projects[name]=max(projects.get(name,0),original)
    ordered=sorted(projects,key=lambda x:(not projects[x],x))
    pending=[p for p in ordered if not db.execute('SELECT 1 FROM projects WHERE project=?',(p,)).fetchone()]

    def snapshot():
        rows=db.execute('SELECT * FROM projects ORDER BY original_subject DESC,project').fetchall()
        counts=dict(collections.Counter(x[2] for x in rows))
        original_counts=dict(collections.Counter(x[2] for x in rows if x[1]))
        value=dict(updated=now(),target_projects=len(projects),checked_projects=len(rows),counts=counts,
                   original_subject_projects=sum(projects.values()),original_subject_counts=original_counts,
                   status='complete' if len(rows)==len(projects) else 'running')
        write_json(args.root/'catalogue/restoration_audit.json',value)
        with (args.root/'catalogue/restoration_audit.tsv').open('w') as out:
            writer=csv.writer(out,delimiter='\t',lineterminator='\n')
            writer.writerow(['project','contains_original_subject','status','file_states','file_count','checked','error'])
            writer.writerows(rows)
        print(json.dumps(value),flush=True)

    def batch(names):
        query=' | '.join('"'+n+'"' for n in names)
        url='https://files.jgi.doe.gov/search/?'+urllib.parse.urlencode(dict(q=query,x=50))
        try:
            data=client.json(url)
            if data.get('next_page'):
                if len(names)==1:raise ValueError('Single-project inventory is paginated')
                half=len(names)//2;batch(names[:half]);batch(names[half:]);return
            for name in names:
                files={};taxa=set()
                for organism in data.get('organisms',[]):
                    entries=organism.get('files',[])
                    exact=[f for f in entries if f.get('metadata',{}).get('img',{}).get('analysis_project_id')==name]
                    if not exact:continue
                    ap_ids=set()
                    for f in exact:
                        value=f.get('metadata',{}).get('analysis_project_id')
                        ap_ids.update(str(v) for v in (value if isinstance(value,list) else [value]) if v is not None)
                        taxon=f.get('metadata',{}).get('img',{}).get('taxon_oid')
                        if taxon:taxa.add(str(taxon))
                    if organism.get('file_total',len(entries))>len(entries):
                        raise ValueError('Truncated organism file inventory')
                    for f in entries:
                        metadata=f.get('metadata',{});gold=metadata.get('img',{}).get('analysis_project_id')
                        value=metadata.get('analysis_project_id')
                        ids={str(v) for v in (value if isinstance(value,list) else [value]) if v is not None}
                        if gold==name or (gold is None and ids&ap_ids):files[f['_id']]=f
                if files:
                    key=cache.project(name,next(iter(taxa)) if len(taxa)==1 else None)
                    cache.record_inventory(key,list(files.values()))
                    status,states=classify(list(files.values()))
                else:status,states='no_exact_project_mapping',{}
                db.execute('INSERT OR REPLACE INTO projects VALUES (?,?,?,?,?,?,?)',
                           (name,projects[name],status,json.dumps(states),len(files),now(),''))
            db.commit();snapshot()
        except Exception as error:
            if len(names)>1:
                half=len(names)//2;batch(names[:half]);batch(names[half:]);return
            db.execute('INSERT OR REPLACE INTO projects VALUES (?,?,?,?,?,?,?)',
                       (names[0],projects[names[0]],'error','{}',0,now(),repr(error)))
            db.commit();snapshot()
    snapshot()
    for i in range(0,len(pending),args.batch_size):batch(pending[i:i+args.batch_size])
    snapshot()


if __name__=='__main__':main()
