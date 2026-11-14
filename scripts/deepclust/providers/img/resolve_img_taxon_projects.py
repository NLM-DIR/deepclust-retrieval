#!/usr/bin/env python3
"""Resolve GOLD projects missing from string searches using verified IMG taxon IDs."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import concurrent.futures
import json
from pathlib import Path
import sqlite3
import urllib.parse

from scripts.deepclust.providers.img.audit_img_restoration import classify
from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.common.nucleotide_common import Client,now


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__);parser.add_argument('--root',type=Path,required=True);args=parser.parse_args()
    audit=sqlite3.connect(args.root/'catalogue/restoration_audit.sqlite',timeout=120)
    gold=sqlite3.connect(args.root/'catalogue/metadata.sqlite')
    work=[]
    for (project,) in audit.execute("SELECT project FROM projects WHERE status='no_exact_project_mapping'"):
        row=gold.execute('SELECT img_taxon_ids FROM analysis_projects WHERE gold_id=?',(project,)).fetchone()
        if row and row[0] and row[0].isdigit():work.append((project,row[0]))
    def get(item):
        project,taxon=item;client=Client(args.root/'http')
        url='https://files.jgi.doe.gov/search/?'+urllib.parse.urlencode(dict(q=taxon,f='img_taxon_oid',x=50,api_version=2))
        try:return project,taxon,client.json(url),None
        except Exception as error:return project,taxon,None,repr(error)
    cache=ProjectCache(args.root)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for project,taxon,data,error in pool.map(get,work):
            if error:print(project,'ERROR',error,flush=True);continue
            if data.get('next_page'):print(project,'PAGINATED; not accepted',flush=True);continue
            selected={}
            for organism in data.get('organisms',[]):
                files=organism.get('files',[])
                matched=[f for f in files if str(f.get('metadata',{}).get('img',{}).get('taxon_oid'))==taxon]
                if not matched:continue
                ap_ids=set()
                for f in matched:
                    value=f.get('metadata',{}).get('analysis_project_id')
                    ap_ids.update(str(x) for x in (value if isinstance(value,list) else [value]) if x is not None)
                for f in files:
                    m=f.get('metadata',{});file_taxon=m.get('img',{}).get('taxon_oid');value=m.get('analysis_project_id')
                    file_ap={str(x) for x in (value if isinstance(value,list) else [value]) if x is not None}
                    if str(file_taxon)==taxon or (file_taxon is None and file_ap&ap_ids):
                        f['_verified_gold_project']=project;f['_mapping_evidence']='public_GOLD_IMG_taxon_id'
                        f['_organism_id']=organism['id'];f['_top_hit']=organism.get('top_hit',{}).get('_id')
                        selected[f['_id']]=f
            if not selected:print(project,'NO FILES',flush=True);continue
            key=cache.project(project,taxon);cache.record_inventory(key,list(selected.values()))
            status,states=classify(list(selected.values()))
            audit.execute('UPDATE projects SET status=?,states=?,file_count=?,checked=?,error=? WHERE project=?',
                          (status,json.dumps(states),len(selected),now(),'Mapping: public GOLD export -> IMG taxon '+taxon,project));audit.commit()
            print(project,taxon,status,len(selected),'files',flush=True)


if __name__=='__main__':main()
