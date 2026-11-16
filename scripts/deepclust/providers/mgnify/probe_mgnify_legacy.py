#!/usr/bin/env python3
"""Cache checksum-pinned MGnify legacy TSVs and scan exact protein IDs."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import csv
import re
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time

import requests

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.common.cache_http_ranges import cache as cache_ranges
from scripts.deepclust.common.nucleotide_common import now,write_json
from scripts.deepclust.common.script_config import ArgumentParser


def indexed_assemblies(index_path, ids, output, receipt, batch_size, cache_kib, release, source):
    from scripts.deepclust.providers.mgnify.mgnify_assembly_index import AssemblyIndex
    index=AssemblyIndex(index_path,cache_kib)
    if index.receipt['release']!=release or index.receipt['source']['md5']!=source['md5']:
        index.close();raise ValueError('Assembly index belongs to a different release/source')
    requested=matched=0;pending=[];seen=set()
    try:
        with ids.open() as inp,output.open('w') as out:
            def flush():
                nonlocal requested,matched
                found,_=index.lookup(pending);requested+=len(pending)
                for p,value in found.items():
                    if value['found']:
                        out.write(p+'\t'+value['raw_assembly_accessions']+'\n');matched+=1
                pending.clear()
            for line in inp:
                value=line.strip()
                if not re.fullmatch(r'\d{1,12}',value):raise ValueError('Expected numeric MGYP key')
                key=int(value)
                if key in seen:continue
                seen.add(key)
                pending.append('MGYP'+value.zfill(12))
                if len(pending)==batch_size:flush()
            if pending:flush()
        result=dict(backend='indexed_assembly_table',requested_ids=requested,matched_rows=matched,matched_unique_ids=matched,
                    source_rows=index.receipt['validation']['rows'],index=str(index_path),release=release)
        write_json(receipt,result);return result
    finally:index.close()


def normalize_assemblies(source,output,separator):
    """Release-specific delimiters are explicit; raw rows remain untouched."""
    if not separator:raise ValueError('Assembly separator must be explicit')
    proteins=set();assemblies=set();pairs=set();links=0;temporary=output.with_name(output.name+'.partial')
    with source.open() as inp,temporary.open('w') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(['protein_id','assembly_accession','original_source_row'])
        for line in inp:
            original=line.rstrip('\n');protein,values=original.split('\t',1)
            if not re.fullmatch(r'MGYP\d{12}',protein):raise ValueError('Invalid legacy MGYP accession')
            for assembly in values.split(separator):
                if not re.fullmatch(r'ERZ\d+',assembly):raise ValueError('Invalid assembly field or wrong release delimiter: '+assembly)
                writer.writerow([protein,assembly,original]);links+=1;proteins.add(protein);assemblies.add(assembly);pairs.add((protein,assembly))
    temporary.replace(output)
    return dict(proteins=len(proteins),assemblies=len(assemblies),links=links,distinct_pairs=len(pairs),separator=separator)


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ['config','cache','ids','output','scanner']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args();config=json.loads(args.config.read_text());args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        cache=project=None
        if 'range_download' not in config:
            cache=ProjectCache(args.cache)
            project=cache.project(config['release'],metadata=dict(provider='MGnify',release=config['release']))
        for item in config['files']:
            assembly_index=Path(item.get('assembly_index',args.cache/'assembly_index'))
            if item['name']=='mgy_assemblies.tsv.gz' and (assembly_index/'manifest.json').exists():
                if not (assembly_index/'complete.json').exists():
                    raise RuntimeError('Assembly table build is not complete; do not redownload its source')
                output=args.output/(item['name']+'.matches.tsv');receipt=args.output/(item['name']+'.scan.json')
                stats=indexed_assemblies(assembly_index,args.ids,output,receipt,config['mapping_batch_size'],
                                        config['sqlite_cache_kib'],config['release'],item)
                result=dict(completed=now(),release=config['release'],source=item,scan=stats,
                            index=str(assembly_index),ids_sha256=hashlib.sha256(args.ids.read_bytes()).hexdigest())
                write_json(args.output/(item['name']+'.complete.json'),result);print(json.dumps(result),flush=True)
                continue
            print(json.dumps(dict(updated=now(),stage='caching_legacy_metadata',file=item['name'],bytes=item['bytes'])),flush=True)
            if 'range_download' in config:
                settings=dict(config['range_download'],url=item['url'],name=item['name'],bytes=item['bytes'],md5=item['md5'])
                path=cache_ranges(settings,args.cache/'range_objects'/item['name'],Path(item['seed_prefix']) if item.get('seed_prefix') else None)
                version=item['md5'];reused=False
            else:
                for attempt in range(config['attempts']):
                    try:
                        version,path,reused=cache.fetch(project,item['url'],item['url'],item['name'],'metadata',item['bytes'],item['md5']);break
                    except requests.RequestException:
                        if attempt+1==config['attempts']:raise
                        time.sleep(config['retry_seconds'])
            output=args.output/(item['name']+'.matches.tsv');receipt=args.output/(item['name']+'.scan.json')
            command=[str(args.scanner),str(path),str(args.ids),str(output),str(receipt),str(config['progress_seconds'])]
            subprocess.run(command,check=True)
            normalized=None
            if item.get('assembly_separator') is not None:
                normalized=normalize_assemblies(output,args.output/(item['name']+'.protein_assemblies.tsv'),item['assembly_separator'])
            result=dict(normalized_assemblies=normalized,completed=now(),release=config['release'],source=item,cached_path=str(path),version=version,reused=reused,scan=json.loads(receipt.read_text()),ids_sha256=hashlib.sha256(args.ids.read_bytes()).hexdigest(),scanner_sha256=hashlib.sha256(args.scanner.read_bytes()).hexdigest())
            write_json(args.output/(item['name']+'.complete.json'),result);print(json.dumps(result),flush=True)


if __name__=='__main__':main()
