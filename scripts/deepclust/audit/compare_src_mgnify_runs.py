#!/usr/bin/env python3
"""One comparison of full DeepClust SRC run provenance with a pinned MGnify mapping."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import time
import duckdb

RUN=re.compile(r'(?:SRR|ERR|DRR)[0-9]+')
QUERY="SELECT regexp_extract(accession, '^SRC_((SRR|ERR|DRR)[0-9]+)_[0-9]+$',1) AS run_accession,count(*) AS protein_rows FROM read_parquet(?) WHERE accession>=? AND accession<? GROUP BY 1"

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def save(path,data):
    temp=path.with_suffix(path.suffix+'.tmp');temp.write_text(json.dumps(data,indent=2)+'\n');temp.replace(path)

def compare(cfg):
    start=time.monotonic();out=Path(cfg['output']);out.mkdir(exist_ok=False)
    index=Path(cfg['accession_index']);receipt_path=index/'complete.json';receipt=json.loads(receipt_path.read_text())
    if receipt['status']!='complete':raise ValueError('Accession index incomplete')
    if len(receipt['buckets'])!=cfg['expected_buckets'] or len({r['bucket'] for r in receipt['buckets']})!=cfg['expected_buckets']:raise ValueError('Incomplete bucket inventory')
    sources=[]
    def scan(info):
        path=index/'buckets'/(info['bucket']+'.parquet');st=path.stat()
        if st.st_size!=info['bytes'] or st.st_mtime_ns!=info['mtime_ns']:raise ValueError('Accession bucket changed: '+str(path))
        con=duckdb.connect();con.execute('SET threads=?',[cfg['threads_per_worker']]);con.execute('SET memory_limit=?',[cfg['memory_per_worker']])
        began=time.monotonic()
        rows=con.execute(QUERY,[str(path),'SRC_','SRC`']).fetchall();con.close()
        if any(not RUN.fullmatch(k) for k,n in rows):raise ValueError('Unparsed SRC accession in '+info['bucket'])
        after=path.stat()
        if (after.st_size,after.st_mtime_ns)!=(st.st_size,st.st_mtime_ns):raise ValueError('Accession bucket mutated')
        return rows,dict(bucket=info['bucket'],src_rows=sum(n for k,n in rows),runs=len(rows),seconds=time.monotonic()-began)
    counts=Counter()
    with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
        for n,(rows,check) in enumerate(pool.map(scan,receipt['buckets']),1):
            counts.update(dict(rows));sources.append(check)
            save(out/'status.json',dict(stage='scanning_full_SRC_accession_index',buckets_done=n,buckets_total=len(receipt['buckets']),src_rows=sum(counts.values()),runs=len(counts),seconds=time.monotonic()-start))
    if sum(counts.values())!=cfg['expected_src_rows']:raise ValueError('SRC rows disagree with independent full-source census')
    mapping=Path(cfg['mgnify_mapping']);meta=json.loads(Path(cfg['mgnify_receipt']).read_text())
    if sha(mapping)!=meta['output']['sha256']:raise ValueError('MGnify mapping checksum mismatch')
    assemblies=set();unmapped=set();pairs=set();run_assemblies=defaultdict(set);run_versions=defaultdict(set);run_methods=defaultdict(set);methods=Counter()
    with gzip.open(mapping,'rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            assembly=row['assembly_accession'];run=row['run_accession'];assemblies.add(assembly)
            if not run:unmapped.add(assembly);continue
            if not RUN.fullmatch(run):raise ValueError('Invalid MGnify run accession')
            key=(assembly,run)
            if key in pairs:raise ValueError('Repeated MGnify assembly-run pair')
            pairs.add(key);run_assemblies[run].add(assembly);run_versions[run].update(v for v in row['pipeline_versions'].split(';') if v);run_methods[run].add(row['mapping_status']);methods[row['mapping_status']]+=1
    mapped={a for a,r in pairs}
    if unmapped&mapped:raise ValueError('Assembly has both mapped and unresolved rows')
    observed=dict(release_erz=len(assemblies),mapped_assemblies=len(mapped),unmapped_assemblies=len(unmapped),pairs=len(pairs),unique_runs=len(run_assemblies))
    if any(meta['counts'][k]!=v for k,v in observed.items()):raise ValueError('MGnify counts disagree with completed mapping')
    src=set(counts);mgnify=set(run_assemblies);shared=src&mgnify;src_only=src-mgnify;mgnify_only=mgnify-src
    union=src|mgnify
    rows_path=out/'src-mgnify-sra-runs.tsv.gz'
    with gzip.open(rows_path,'wt',compresslevel=6,newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n');writer.writerow(['run_accession','membership','src_protein_rows','mgnify_assemblies','mgnify_pipeline_versions','mgnify_mapping_methods'])
        for run in sorted(union):
            membership='both' if run in shared else ('SRC_only_in_comparison' if run in src_only else 'MGnify_only_in_comparison')
            writer.writerow([run,membership,counts[run],';'.join(sorted(run_assemblies[run])),';'.join(sorted(run_versions[run])),';'.join(sorted(run_methods[run]))])
    # Read the generated artifact back and reconcile its exact accession sets.
    with gzip.open(rows_path,'rt') as f:exported=list(csv.DictReader(f,delimiter='\t'))
    if len(exported)!=len(union) or {r['run_accession'] for r in exported}!=union:raise ValueError('Export membership mismatch')
    subsets={'SRC':src,'MGnify':mgnify,'shared':shared,'SRC_only':src_only,'MGnify_only':mgnify_only}
    result=dict(status='complete',configuration=cfg,completed=time.strftime('%Y-%m-%dT%H:%M:%S%z'),scope='All SRC identifier rows in the complete DeepClust sequence accession index versus all resolved SRA runs for ERZs in the pinned local MGnify occurrence release',counts={k:len(v) for k,v in subsets.items()},union_runs=len(union),shared_fraction_of_src=len(shared)/len(src),shared_fraction_of_mgnify=len(shared)/len(mgnify),jaccard=len(shared)/len(union),src_protein_rows=sum(counts.values()),src_rows_on_shared_runs=sum(counts[k] for k in shared),src_rows_on_src_only_runs=sum(counts[k] for k in src_only),mgnify_mapping_coverage=observed,mgnify_assemblies_with_SRC_run=len({a for r in shared for a in run_assemblies[r]}),prefix_counts={key:dict(Counter(r[:3] for r in values)) for key,values in subsets.items()},pipeline_run_counts={version:dict(mgnify_runs=sum(version in run_versions[r] for r in mgnify),shared_runs=sum(version in run_versions[r] for r in shared)) for version in sorted({v for values in run_versions.values() for v in values})},mapping_methods=dict(methods),examples={k:sorted(v)[:cfg['example_runs']] for k,v in subsets.items()},src_runs=[dict(run_accession=k,protein_rows=counts[k],in_mgnify=k in mgnify) for k in sorted(src)],inputs=dict(accession_index_receipt=dict(path=str(receipt_path),sha256=sha(receipt_path),source=receipt['source'],rows=receipt['rows']),mgnify_mapping=dict(path=str(mapping),sha256=sha(mapping)),mgnify_receipt=dict(path=cfg['mgnify_receipt'],sha256=sha(cfg['mgnify_receipt'])),mgnify_source=meta['source_identity']),bucket_checks=sources,validation=['All completed accession-index buckets processed; bucket sizes/mtimes checked before and after reading','Exact SRC prefix and anchored SRA-run/protein-suffix format; no unparsed SRC rows','SRC row total matches independent full DeepClust source census','MGnify compressed mapping SHA256 and all assembly/run counts match completion receipt','No repeated assembly-run pairs or mapped/unresolved assembly conflicts','Generated gzip table read to EOF; exact union membership and row count verified'],limits=['MGnify run identity unresolved for '+str(len(unmapped))+' assemblies; SRC-only means absent from the resolved mapping, not proven global absence','MGnify scope is the pinned local release, not the entire current live service','SRC scope is retained identifiers in DeepClust, not every original read contributing before source clustering','Run overlap does not establish shared protein sequences, contigs or equivalent assemblies','SRC weighted counts are retained protein identifier rows, not unique sequences'],output=dict(path=str(rows_path),bytes=rows_path.stat().st_size,sha256=sha(rows_path)),seconds=time.monotonic()-start)
    save(out/'complete.json',result);save(out/'status.json',dict(status='complete',counts=result['counts'],src_protein_rows=result['src_protein_rows'],seconds=result['seconds']));return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',required=True,type=Path);cfg=json.loads(p.parse_args().config.read_text())
    try:r=compare(cfg)
    except Exception as e:
        root=Path(cfg['output'])
        if root.exists():save(root/'status.json',dict(status='failed',error=str(e)))
        raise
    print(json.dumps({k:v for k,v in r.items() if k not in ['bucket_checks','src_runs']},indent=2))
