#!/usr/bin/env python3
"""Check live LOGAN contig and unitig objects or an explicitly supplied catalogue.

This never downloads assemblies or maps protein sequences to LOGAN contigs.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

import requests

from scripts.deepclust.providers.img.img_cached_contigs import input_rows
from scripts.deepclust.providers.img.img_project_cache import digest_file
from scripts.deepclust.common.nucleotide_common import now, write_json




def sra_runs(identifier):
    return sorted(set(re.findall(r'(?<![A-Za-z0-9])([SED]RR\d+)(?![A-Za-z0-9])',identifier)))


def scan_catalogue(path,wanted):
    if not path or not path.exists():return set(),'catalogue_not_available'
    found=set()
    if shutil.which('rg'):
        with tempfile.NamedTemporaryFile(mode='w',suffix='.patterns') as patterns:
            for accession in sorted(wanted):
                patterns.write(r'(^|[[:space:]/])'+accession+r'([/.[:space:]]|$)'+'\n')
            patterns.flush()
            result=subprocess.run(['rg','--no-messages','--no-line-number','--color','never','-f',patterns.name,str(path)],capture_output=True,text=True)
            if result.returncode not in [0,1]:raise RuntimeError('LOGAN catalogue search failed: '+result.stderr)
            for line in result.stdout.splitlines():found.update(set(sra_runs(line))&wanted)
        return found,'local_catalogue_rg'
    with path.open() as handle:
        for line in handle:found.update(set(sra_runs(line))&wanted)
    return found,'local_catalogue_stream'


def object_head(accession,kind):
    prefix='c' if kind=='contigs' else 'u'
    url=source_setting(__file__,'LOGAN_BASE')+f'/{prefix}/{accession}/{accession}.{kind}.fa.zst'
    for attempt in range(3):
        try:
            with requests.head(url,timeout=(10,20),allow_redirects=True) as response:
                code=response.status_code
                if code in [408,429] or code>=500:
                    if attempt<2:time.sleep(2**attempt);continue
                state='available' if code==200 else 'not_found' if code==404 else 'forbidden' if code==403 else 'http_error'
                size=response.headers.get('Content-Length')
                return dict(accession=accession,kind=kind,status=state,http_status=code,
                            bytes=int(size) if size and size.isdigit() else None,url=url,
                            etag=response.headers.get('ETag'),last_modified=response.headers.get('Last-Modified'),checked=now())
        except requests.RequestException as error:
            if attempt<2:time.sleep(2**attempt);continue
            return dict(accession=accession,kind=kind,status='network_error',http_status=None,
                        bytes=None,url=url,error=type(error).__name__,checked=now())


def presence(checks):
    states=[x['status'] for x in checks]
    if 'available' in states:return 'present'
    if states and all(x=='not_found' for x in states):return 'not_found'
    return 'unknown' if states else 'not_checked_live'


def run(args):
    fields,column,rows=input_rows(args)
    wanted=set();input_count=0;proteins=set();invalid=set()
    for row in rows:
        input_count+=1;protein=row[column];proteins.add(protein);runs=sra_runs(protein)
        wanted.update(runs)
        if not runs:invalid.add(protein)
    if not input_count:raise ValueError('No input accessions')
    identity=dict(input=str((args.accessions or args.blast).resolve()),input_sha256=digest_file(args.accessions or args.blast),
                  protein_column=column,fields=fields,catalogue=str(args.catalogue) if args.catalogue is not None else None,verify_http=args.verify_http)
    manifest=args.output/'request.json'
    if args.output.exists() and any(args.output.iterdir()):
        if not args.resume or not manifest.exists() or json.loads(manifest.read_text())!=identity:
            raise FileExistsError('Choose a fresh output directory, or --resume the identical request')
    args.output.mkdir(parents=True,exist_ok=True);write_json(manifest,identity)
    print(now(),'Checking',len(wanted),'unique SRA runs for',len(proteins),'protein/input IDs',flush=True)
    listed,method=scan_catalogue(args.catalogue,wanted)
    catalogue_checked = method in ('local_catalogue_rg', 'local_catalogue_stream')
    if catalogue_checked:
        print(now(),'Local LOGAN catalogue contains',len(listed),'/',len(wanted),'requested runs',flush=True)
    checks_file=args.output/'http_checks.json'
    checks=json.loads(checks_file.read_text()) if args.resume and checks_file.exists() else {}
    if args.verify_http:
        tasks=[(run,kind) for run in sorted(wanted) for kind in ['contigs','unitigs'] if run+'/'+kind not in checks]
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            pending={pool.submit(object_head,*item):item for item in tasks};last=0
            while pending:
                done,_=wait(pending,timeout=5,return_when=FIRST_COMPLETED)
                for future in done:
                    item=pending.pop(future);checks['/'.join(item)]=future.result()
                if done:write_json(checks_file,checks)
                if time.monotonic()-last>=60:
                    print(now(),'HTTP presence checks finished',len(checks),'/',2*len(wanted),flush=True);last=time.monotonic()
    run_rows={}
    for accession in sorted(wanted):
        pair=[checks[accession+'/'+kind] for kind in ['contigs','unitigs'] if accession+'/'+kind in checks]
        row=dict(sra_accession=accession,local_catalogue_listed=accession in listed if catalogue_checked else None,logan_presence=presence(pair))
        for kind in ['contigs','unitigs']:
            item=checks.get(accession+'/'+kind,{})
            row.update({kind+'_status':item.get('status','not_checked'),kind+'_bytes':item.get('bytes'),
                        kind+'_checked':item.get('checked',''),
                        kind+'_url':item.get('url',source_setting(__file__,'LOGAN_BASE')+f'/{"c" if kind=="contigs" else "u"}/{accession}/{accession}.{kind}.fa.zst')})
        run_rows[accession]=row
    columns=['sra_accession','local_catalogue_listed','logan_presence','contigs_status','contigs_bytes','contigs_checked','contigs_url','unitigs_status','unitigs_bytes','unitigs_checked','unitigs_url']
    with (args.output/'runs.tsv').open('w') as out:
        writer=csv.DictWriter(out,fieldnames=columns,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(run_rows.values())
    extra=['logan_'+key for key in columns]
    if set(fields)&set(extra):raise ValueError('Input/output column collision')
    covered=set()
    with (args.output/'proteins_to_logan.tsv').open('w') as out:
        writer=csv.DictWriter(out,fieldnames=fields+extra,delimiter='\t',lineterminator='\n');writer.writeheader()
        for original in input_rows(args)[2]:
            protein=original[column];runs=sra_runs(protein)
            for accession in runs or [None]:
                row=run_rows[accession] if accession else dict(sra_accession='',logan_presence='no_sra_accession')
                writer.writerow(dict(original,**{'logan_'+k:v for k,v in row.items()}))
                if row.get('logan_presence')=='present':covered.add(protein)
    stat=args.catalogue.stat() if catalogue_checked else None
    summary=dict(updated=now(),input_rows=input_count,unique_input_ids=len(proteins),unique_sra_runs=len(wanted),
                 catalogue_listed_runs=len(listed) if catalogue_checked else None,live_present_runs=sum(r['logan_presence']=='present' for r in run_rows.values()),
                 live_not_found_runs=sum(r['logan_presence']=='not_found' for r in run_rows.values()),
                 live_unknown_runs=sum(r['logan_presence']=='unknown' for r in run_rows.values()),
                 contigs_available_runs=sum(r['contigs_status']=='available' for r in run_rows.values()),
                 unitigs_available_runs=sum(r['unitigs_status']=='available' for r in run_rows.values()),
                 unitigs_only_runs=sum(r['unitigs_status']=='available' and r['contigs_status']=='not_found' for r in run_rows.values()),
                 input_ids_with_live_available_run=len(covered),input_ids_without_sra=len(invalid),
                 catalogue_method=method,catalogue_bytes=stat.st_size if stat else None,
                 catalogue_mtime_ns=stat.st_mtime_ns if stat else None,live_checked=args.verify_http,
                 assemblies_downloaded=0,protein_to_contig_mapping_attempted=False,**identity)
    write_json(args.output/'summary.json',summary);print(json.dumps(summary,indent=2),flush=True)
    return summary


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--accessions',type=Path);group.add_argument('--blast',type=Path)
    parser.add_argument('--protein-column',default=default_value(__file__, 'protein_column'));parser.add_argument('--headerless',action='store_true');parser.add_argument('--fields')
    parser.add_argument('--catalogue',type=Path,help='Optional listing for an explicit snapshot comparison')
    parser.add_argument('--verify-http',action='store_true');parser.add_argument('--workers',type=int,default=default_value(__file__, 'workers'))
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--resume',action='store_true')
    args=parser.parse_args()
    if args.catalogue is None and not args.verify_http:
        parser.error('Choose --verify-http for live S3 checks or supply --catalogue for a snapshot')
    if not 1<=args.workers<=32:parser.error('workers must be from1 to32')
    run(args)


if __name__=='__main__':main()
