#!/usr/bin/env python3
"""Extract first scaffold rows and complete numeric links, then index both tables."""
if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import threading
import time

import duckdb
import pyarrow.parquet as pq
from scripts.deepclust.common.nucleotide_common import now,write_json
from scripts.deepclust.providers.mgnify.mgnify_global_index import identity,sql_string

SCHEMA='mgnify_first_scaffold_routes_v1'
FIELDS={'scaffolds':['contig_id','contig_name','contig_length','assembly_accession','pipeline_version'],
        'links':['protein_id','contig_id']}


def sort_table(cfg,name,expected_rows):
    root=Path(cfg['index']);raw=root/(name+'.first.parquet');final=root/(name+'.parquet')
    receipt=root/(name+'.complete.json');partial=root/(name+'.parquet.partial')
    if receipt.exists():
        saved=json.loads(receipt.read_text())
        if saved['index']!=identity(final) or saved['rows']!=expected_rows:raise ValueError('Sorted stage changed')
        if raw.exists():
            if identity(raw)!=saved['input']:raise ValueError('Raw stage changed')
            raw.unlink()
        return saved
    if final.exists() or partial.exists():raise ValueError('Unpublished sorted output requires explicit cleanup')
    raw_identity=identity(raw);temp=root/('sort_'+name);temp.mkdir(exist_ok=True)
    conn=duckdb.connect()
    conn.execute('SET memory_limit='+sql_string(cfg['sort_memory_per_table']))
    conn.execute('SET threads='+str(cfg['sort_threads_per_table']))
    conn.execute('SET temp_directory='+sql_string(str(temp)))
    # DuckDB's -1 means no artificial disk quota; file-count guard remains active.
    conn.execute("SET max_temp_directory_size='-1'")
    conn.execute('SET preserve_insertion_order=false');conn.execute('SET enable_progress_bar=false')
    stop=threading.Event();violations=[];seen_files=set();peak=0;started=time.monotonic()
    def monitor():
        nonlocal peak
        while not stop.wait(cfg['progress_seconds']):
            files=list(temp.glob('*'));seen_files.update(str(f) for f in files if f.is_file())
            size=0
            for f in files:
                try:
                    if f.is_file():size+=f.stat().st_size
                except FileNotFoundError:pass
            peak=max(peak,size)
            if len(seen_files)>cfg['max_sort_files_per_table']:
                violations.append('Sort file-count guard reached');conn.interrupt()
            write_json(root/(name+'.sort.status.json'),dict(stage='sorting',updated=now(),
                seconds=time.monotonic()-started,input_bytes=raw_identity['bytes'],temporary_bytes=size,
                peak_temporary_bytes=peak,temporary_files=len(seen_files)))
    thread=threading.Thread(target=monitor,daemon=True);thread.start()
    try:
        order='contig_id' if name=='scaffolds' else 'protein_id,contig_id'
        conn.execute('COPY (SELECT '+','.join(FIELDS[name])+' FROM read_parquet('+sql_string(str(raw))+') ORDER BY '+order+') TO '+
            sql_string(str(partial))+' (FORMAT PARQUET, COMPRESSION ZSTD, COMPRESSION_LEVEL '+str(cfg['zstd_level'])+
            ', ROW_GROUP_SIZE '+str(cfg['output_group_rows'])+')')
        if violations:raise RuntimeError(violations[0])
    finally:
        stop.set();thread.join();conn.close()
    p=pq.ParquetFile(partial)
    if p.metadata.num_rows!=expected_rows or p.schema_arrow.names!=FIELDS[name]:raise ValueError('Sorted row count/schema changed')
    previous=None
    for g in range(p.num_row_groups):
        s=p.metadata.row_group(g).column(0).statistics
        if not s or not s.has_min_max or s.null_count:raise ValueError('Missing key statistics')
        if previous is not None and (s.min<previous or (name=='scaffolds' and s.min==previous)):
            raise ValueError('Sorted key ranges overlap incorrectly')
        previous=s.max
    partial.rename(final)
    saved=dict(status='complete',input=raw_identity,index=identity(final),rows=expected_rows,
               row_groups=p.num_row_groups,sorted_by=order,seconds=time.monotonic()-started,
               peak_temporary_bytes=peak,temporary_files=len(seen_files))
    write_json(receipt,saved);write_json(root/(name+'.sort.status.json'),saved)
    raw.unlink()  # Validated owned unsorted intermediate only.
    return saved


def build(cfg):
    root=Path(cfg['index']);root.mkdir(parents=True,exist_ok=True)
    if not 1<=cfg['max_sort_files_per_table']<=100:raise ValueError('Invalid explicit file-count guard')
    with (root/'pipeline.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        request=root/'request.json'
        if request.exists() and json.loads(request.read_text())!=cfg:raise ValueError('Different build request')
        write_json(request,cfg)
        if identity(cfg['input'])!=cfg['source_identity']:raise ValueError('Source changed')
        if hashlib.sha256(Path(cfg['binary']).read_bytes()).hexdigest()!=cfg['binary_sha256']:raise ValueError('Binary changed')
        extraction=root/'extraction.complete.json'
        if extraction.exists():
            extracted=json.loads(extraction.read_text())
        else:
            write_json(root/'status.json',dict(stage='extracting',updated=now(),progress_file=str(root/'scan.status.json')))
            command=[cfg['binary'],cfg['input'],str(root/'scaffolds.first.parquet'),str(root/'scan.status.json'),
                *[str(cfg[k]) for k in ['minimum_id','maximum_id','threads','batch_rows','output_group_rows',
                    'zstd_level','progress_seconds','source_group_limit']],str(root/'links.first.parquet')]
            subprocess.run(command,check=True)
            extracted=json.loads((root/'scan.status.json').read_text())
            if extracted['state']!='complete' or extracted['source_rows_processed']!=cfg['expected_rows']:
                raise ValueError('Incomplete source scan')
            for name,count in [('scaffolds',extracted['unique_scaffolds_written']),('links',cfg['expected_rows'])]:
                p=pq.ParquetFile(root/(name+'.first.parquet'))
                if p.metadata.num_rows!=count or p.schema_arrow.names!=FIELDS[name]:raise ValueError('Extraction conservation/schema failure')
            extracted['tables']={name:identity(root/(name+'.first.parquet')) for name in FIELDS}
            if identity(cfg['input'])!=cfg['source_identity']:raise ValueError('Source changed during scan')
            write_json(extraction,extracted)
        for name,saved in extracted['tables'].items():
            raw=root/(name+'.first.parquet')
            if raw.exists() and identity(raw)!=saved:raise ValueError('Extracted table changed')
            if not raw.exists() and not (root/(name+'.complete.json')).exists():raise ValueError('Extracted table missing')
        write_json(root/'status.json',dict(stage='sorting_both_tables',updated=now(),extraction=extracted,
            sort_memory_per_table=cfg['sort_memory_per_table']))
        counts={'scaffolds':extracted['unique_scaffolds_written'],'links':cfg['expected_rows']}
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures={name:pool.submit(sort_table,cfg,name,count) for name,count in counts.items()}
            results={name:future.result() for name,future in futures.items()}
        receipt=dict(schema=SCHEMA,status='complete',completed=now(),scope='full_release' if not cfg['source_group_limit'] else 'pilot',
            source=cfg['source_identity'],source_rows=cfg['expected_rows'],configuration=cfg,
            counts=counts,tables={name:r['index'] for name,r in results.items()},stages=results,
            selection='first complete source row per contig_id; later rows ignored',
            assembly_scope='first assembly only; alternatives not audited',
            link_scope='all original protein-contig rows, including repeated identical pairs')
        write_json(root/'complete.json',receipt);write_json(root/'status.json',receipt);return receipt


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True)
    args=p.parse_args();cfg=json.loads(args.config.read_text())
    try:print(json.dumps(build(cfg),indent=2))
    except Exception as exc:
        write_json(Path(cfg['index'])/'status.json',dict(stage='failed',updated=now(),error=str(exc)));raise
