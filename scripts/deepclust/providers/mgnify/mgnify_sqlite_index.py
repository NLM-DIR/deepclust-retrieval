#!/usr/bin/env python3
"""Build an immutable two-table SQLite cache and retrieve scaffold metadata in batches."""
if __package__ in (None,''):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import time
from urllib.parse import quote

from scripts.deepclust.common.nucleotide_common import now,write_json

SCHEMA='mgnify_sqlite_first_scaffold_v1'
QUERY='''SELECT q.protein_id,s.contig_id,s.contig_name,s.contig_length,s.assembly_accession,s.pipeline_version
 FROM requested q CROSS JOIN links l ON l.protein_id=q.protein_id
 JOIN scaffolds s ON s.contig_id=l.contig_id ORDER BY q.protein_id,l.contig_id'''


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


class SQLiteIndex:
    def __init__(self,index,allow_pilot=False,cache_kib=65536,*,validation_receipt=None):
        self.path=Path(index).resolve();self.receipt=validation_receipt or json.loads((self.path/'complete.json').read_text())
        r=self.receipt
        if r['schema']!=SCHEMA or r['status']!='complete':raise ValueError('SQLite index is not ready')
        if r['scope']!='full_release' and not allow_pilot:raise ValueError('Pilot index is not full release')
        self.database=self.path/'mgnify.sqlite';s=self.database.stat()
        if s.st_size!=r['database']['bytes'] or s.st_mtime_ns!=r['database']['mtime_ns']:raise ValueError('SQLite database changed')
        self.connection=sqlite3.connect('file:'+quote(str(self.database),safe='/')+'?mode=ro&immutable=1',uri=True)
        self.connection.row_factory=sqlite3.Row
        self.connection.execute('PRAGMA temp_store=MEMORY');self.connection.execute('PRAGMA cache_size=-'+str(int(cache_kib)))
        self.connection.execute('CREATE TEMP TABLE requested(protein_id INTEGER PRIMARY KEY)')

    def lookup(self,protein_ids):
        ids=sorted(set(map(int,protein_ids)));result={p:[] for p in ids};c=self.connection;started=time.monotonic()
        c.execute('DELETE FROM requested')
        c.executemany('INSERT INTO requested VALUES(?)',((p,) for p in ids if 0<=p<2**63));c.commit()
        for row in c.execute(QUERY):
            value=dict(row)
            if value['pipeline_version'] is not None:value['pipeline_version']=float(value['pipeline_version'])
            result[value['protein_id']].append(value)
        return result,dict(requested_proteins=len(ids),returned_links=sum(map(len,result.values())),
            source_metadata_blocks_read=0,index_backend='sqlite',seconds=time.monotonic()-started)

    def close(self):self.connection.close()

    def scaffold_plan(self,protein_ids):
        from scripts.deepclust.providers.mgnify.mgnify_scaffold_index import ScaffoldIndex
        return ScaffoldIndex.scaffold_plan(self,protein_ids)


def benchmark(root,ids,sizes,repeats,cache_kib,allow_pilot,validation_receipt=None):
    started=time.monotonic();index=SQLiteIndex(root,allow_pilot=allow_pilot,cache_kib=cache_kib,validation_receipt=validation_receipt)
    result=dict(open_seconds=time.monotonic()-started,measurements=[],
        query_plan=[dict(r) for r in index.connection.execute('EXPLAIN QUERY PLAN '+QUERY)],
        cache_note='OS and filesystem caches are not flushed; repeats are warm-cache observations.')
    for size in sizes:
        if len(ids)<size:raise ValueError('Not enough benchmark IDs')
        for repeat in range(repeats):
            found,stats=index.lookup(ids[:size])
            if not all(found[p] for p in ids[:size]):raise ValueError('Known protein missing in SQLite')
            result['measurements'].append(dict(batch_size=size,repeat=repeat+1,**stats))
    if index.lookup([-1,2**63-1])[0]!= {-1:[],2**63-1:[]}:raise ValueError('Unexpected negative-control mapping')
    index.close();return result


def build(cfg):
    from scripts.deepclust.providers.mgnify.mgnify_global_index import identity
    from scripts.deepclust.providers.mgnify.mgnify_scaffold_index import ScaffoldIndex
    source=Path(cfg['source_index']);root=Path(cfg['index']);scratch=Path(cfg['scratch'])
    root.mkdir(parents=True,exist_ok=True);scratch.mkdir(parents=True,exist_ok=True)
    with (root/'build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if (root/'complete.json').exists():raise ValueError('SQLite output already published')
        inputs=json.loads((source/'complete.json').read_text())
        for name in ['scaffolds','links']:
            if identity(source/(name+'.parquet'))!=inputs['tables'][name]:raise ValueError('Source index changed')
        if digest(cfg['binary'])!=cfg['binary_sha256']:raise ValueError('Builder binary changed')
        write_json(root/'request.json',dict(configuration=cfg,source_receipt=inputs))
        local=scratch/'mgnify.sqlite';native_status=root/'load.status.json'
        command=[cfg['binary'],str(source/'scaffolds.parquet'),str(source/'links.parquet'),str(local),str(native_status),
            *[str(cfg[k]) for k in ['minimum_id','maximum_id','batch_rows','page_size','build_cache_kib','progress_seconds']]]
        write_json(root/'status.json',dict(stage='loading',updated=now(),progress_file=str(native_status)))
        subprocess.run(command,check=True)
        loaded=json.loads(native_status.read_text())
        if loaded['state']!='complete' or loaded['scaffolds']!=inputs['counts']['scaffolds'] or loaded['source_links']!=inputs['counts']['links']:
            raise ValueError('Incomplete SQLite load')
        for name in ['scaffolds','links']:
            if identity(source/(name+'.parquet'))!=inputs['tables'][name]:raise ValueError('Source changed during build')
        partial=root/'mgnify.sqlite.partial';final=root/'mgnify.sqlite'
        if partial.exists() or final.exists():raise ValueError('SQLite publish path already exists')
        write_json(root/'status.json',dict(stage='copying_validated_database',updated=now(),load=loaded))
        h=hashlib.sha256()
        with local.open('rb') as src,partial.open('xb') as dst:
            while block:=src.read(cfg['copy_buffer_bytes']):h.update(block);dst.write(block)
            dst.flush();os.fsync(dst.fileno())
        expected_sha=h.hexdigest()
        write_json(root/'status.json',dict(stage='verifying_cache_copy',updated=now(),bytes=partial.stat().st_size))
        if partial.stat().st_size!=local.stat().st_size or digest(partial)!=expected_sha:raise ValueError('SQLite copy mismatch')
        partial.rename(final);s=final.stat()
        receipt=dict(schema=SCHEMA,status='complete',scope=inputs['scope'],completed=now(),configuration=cfg,
            database=dict(path=str(final),bytes=s.st_size,mtime_ns=s.st_mtime_ns,sha256=expected_sha),
            source=inputs['source'],source_parquet=inputs['tables'],source_rows=loaded['source_links'],
            counts=dict(scaffolds=loaded['scaffolds'],links=loaded['unique_links']),duplicates_removed=loaded['duplicate_links_removed'],
            selection='First scaffold description; distinct protein-contig pairs',load=loaded)
        # Validate using a private receipt; readers cannot see an unvalidated completion.
        try:
            ids=json.loads(Path(cfg['sample_ids_file']).read_text())['sample_ids']
            selected=ids[:cfg['validation_proteins']]
            expected_reader=ScaffoldIndex(source,allow_pilot=inputs['scope']!='full_release')
            expected=expected_reader.lookup(selected)[0]
            sql_reader=SQLiteIndex(root,allow_pilot=inputs['scope']!='full_release',cache_kib=cfg['lookup_cache_kib'],validation_receipt=receipt)
            actual=sql_reader.lookup(selected)[0];sql_reader.close()
            if json.dumps(actual,sort_keys=True)!=json.dumps(expected,sort_keys=True):raise ValueError('SQLite/Parquet sample mappings differ')
            del expected_reader
            receipt['validation']=dict(native_quick_check='ok',every_link_target_checked=True,counts_reconciled=True,
                sample_proteins=len(selected),sample_links=sum(map(len,actual.values())),exact_sample_metadata_match=True,cache_copy_sha256_verified=True)
            write_json(root/'status.json',dict(stage='benchmarking',updated=now()))
            receipt['benchmark']=benchmark(root,ids,cfg['benchmark_sizes'],cfg['benchmark_repeats'],cfg['lookup_cache_kib'],inputs['scope']!='full_release',receipt)
            write_json(root/'complete.json',receipt)
        except Exception:
            write_json(root/'validation_failed.json',receipt);raise
        if cfg['delete_source_parquet']:
            removed=[]
            for name in ['scaffolds','links']:
                path=source/(name+'.parquet')
                if identity(path)!=inputs['tables'][name]:raise ValueError('Refusing deletion of changed source table')
                removed.append(dict(path=str(path),bytes=path.stat().st_size));path.unlink()
            write_json(root/'parquet_retirement.json',dict(completed=now(),removed=removed,sqlite_sha256=expected_sha))
            inputs.update(status='retired_after_sqlite_migration',replacement=str(root),retired=now())
            write_json(source/'complete.json',inputs)
        local.unlink();write_json(root/'status.json',receipt);return receipt


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.config.read_text())
    try:print(json.dumps(build(cfg),indent=2))
    except Exception as exc:
        write_json(Path(cfg['index'])/'status.json',dict(stage='failed',updated=now(),error=str(exc)));raise
