#!/usr/bin/env python3
"""Prepare a deduplicated, sized GFF/FNA plan from the cached IMG file inventory."""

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
import time


from scripts.deepclust.common.nucleotide_common import write_json,now
from scripts.deepclust.providers.img.img_file_selection import select_project_files



def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    args=parser.parse_args()
    c=sqlite3.connect(args.root/'cache.sqlite')
    audit=sqlite3.connect(args.root/'catalogue/restoration_audit.sqlite')
    entries={};projects=[]
    for project,status in audit.execute('SELECT project,status FROM projects ORDER BY project'):
        alias=c.execute('SELECT project_key FROM aliases WHERE alias=?',(project,)).fetchone()
        if not alias:
            projects.append(dict(project=project,strategy='unresolved_project_mapping',files=[]));continue
        files=[json.loads(x[0]) for x in c.execute('SELECT metadata FROM inventories WHERE project_key=?',(alias[0],))]
        exact=[f for f in files if f.get('metadata',{}).get('img',{}).get('analysis_project_id')==project or f.get('_verified_gold_project')==project]
        ap_ids=set()
        for f in exact:
            a=f.get('metadata',{}).get('analysis_project_id')
            ap_ids.update(str(x) for x in (a if isinstance(a,list) else [a]) if x is not None)
        applicable=[]
        for f in files:
            m=f.get('metadata',{});gold=m.get('img',{}).get('analysis_project_id');a=m.get('analysis_project_id')
            ap={str(x) for x in (a if isinstance(a,list) else [a]) if x is not None}
            if gold==project or f.get('_verified_gold_project')==project or (gold is None and ap&ap_ids):applicable.append(f)
        roles={'gff':[],'nucleotide':[],'bundle':[],'names_map':[]}
        for f in applicable:
            name=f['file_name'].lower();kind=f.get('metadata',{}).get('img',{}).get('file_type')
            if kind=='download_bundle':roles['bundle'].append(f)
            elif name.endswith(('.gff','.gff.gz')) and 'unassembled' not in name:roles['gff'].append(f)
            elif name.endswith(('.fna','.fna.gz')) and not any(x in name for x in ['genes.','cds.','unassembled']):roles['nucleotide'].append(f)
            elif name=='final.contigs.fasta':roles['nucleotide'].append(f)
            elif 'names_map' in name:roles['names_map'].append(f)
        candidates=[dict(f,role=role) for role in ['gff','nucleotide','bundle'] for f in roles[role]]
        try:
            chosen=select_project_files(candidates)
            selected=[(f['role'],f) for f in chosen]
            strategy='download_bundle_and_verify_GFF_FNA' if chosen[0]['role']=='bundle' else 'compatible_GFF_and_nucleotide'
        except ValueError:
            selected=[];strategy='incomplete_compatible_file_inventory'
        ids=[]
        for role,f in selected:
            identifier=f['_id'];ids.append(identifier)
            entry=entries.setdefault(identifier,dict(file_id=identifier,file_name=f['file_name'],role=role,
                        bytes=int(f.get('file_size') or 0),md5=f.get('md5sum'),file_status=f['file_status'],
                        project_key=alias[0],projects=[],inventory_checked=f.get('checked'),
                        organism_id=None,top_hit=None))
            entry['projects'].append(project)
        optional=[dict(file_id=f['_id'],name=f['file_name'],bytes=f['file_size'],status=f['file_status']) for f in roles['names_map']]
        projects.append(dict(project=project,project_key=alias[0],audit_status=status,strategy=strategy,files=ids,optional_names_maps=optional))
    # Preserve the real API grouping context for authenticated restore/download payloads.
    for cached in (args.root/'http/cache').glob('*'):
        if len(cached.name)!=64 or not cached.is_file():continue
        try:data=json.loads(cached.read_text())
        except (ValueError,UnicodeDecodeError):continue
        if not isinstance(data,dict):continue
        for organism in data.get('organisms',[]):
            for file in organism.get('files',[]):
                identifier=file.get('_id')
                if identifier in entries:
                    entries[identifier]['organism_id']=organism.get('id')
                    entries[identifier]['top_hit']=organism.get('top_hit',{}).get('_id')
    files=list(entries.values());restored=[f for f in files if f['file_status']=='RESTORED'];archived=[f for f in files if f['file_status']!='RESTORED']
    result=dict(created=now(),projects=projects,files=files,
        totals=dict(projects=len(projects),projects_with_plan=sum(bool(p['files']) for p in projects),
                    unresolved_projects=sum(not p['files'] for p in projects),unique_files=len(files),
                    ready_files=len(restored),not_ready_files=len(archived),
                    selected_bytes=sum(f['bytes'] for f in files),ready_bytes=sum(f['bytes'] for f in restored),
                    not_ready_bytes=sum(f['bytes'] for f in archived)),
        notes=['Full nucleotide records, not CDS.','Bundle contents must be checked for both GFF and genomic FNA.',
               'Sizes are source file bytes; HTTP download ZIP transfer size can differ.',
               'Optional names maps are listed but not included in selected byte totals.'])
    write_json(args.root/'download_plan.json',result)
    with (args.root/'download_plan.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n');writer.writerow(['projects','role','file_name','bytes','status','file_id','md5'])
        for f in files:writer.writerow([','.join(f['projects']),f['role'],f['file_name'],f['bytes'],f['file_status'],f['file_id'],f['md5']])
    print(json.dumps(result['totals'],indent=2))


if __name__=='__main__':main()
