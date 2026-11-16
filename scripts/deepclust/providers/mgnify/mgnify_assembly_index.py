#!/usr/bin/env python3
"""Lossless indexed historical MGYP-to-assembly lists; no contig inference."""
if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
import argparse
import fcntl
import gzip
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import subprocess
import time
from urllib.parse import quote


def save(path, value):
    path=Path(path);temporary=path.with_name(path.name+'.partial')
    temporary.write_text(json.dumps(value,indent=2)+'\n');temporary.replace(path)


def number(protein):
    match=re.fullmatch(r'(?:Mgnify_)?MGYP([0-9]{12})',protein)
    if not match:raise ValueError('Expected an exact MGYP accession: '+protein)
    return int(match[1])


class AssemblyIndex:
    def __init__(self, root, cache_kib):
        self.root=Path(root);self.receipt=json.loads((self.root/'complete.json').read_text())
        if self.receipt['status']!='complete' or self.receipt['schema']!='mgnify_assembly_lists_v1':
            raise ValueError('Assembly index is not validated')
        database=self.root/'assemblies.sqlite';st=database.stat()
        if (st.st_size,st.st_mtime_ns)!=(self.receipt['database']['bytes'],self.receipt['database']['mtime_ns']):
            raise ValueError('Assembly index changed after validation')
        self.db=sqlite3.connect('file:'+quote(str(database.resolve()),safe='/')+'?mode=ro&immutable=1',uri=True)
        self.db.execute('PRAGMA temp_store=MEMORY');self.db.execute('PRAGMA cache_size=-'+str(int(cache_kib)))
        self.db.execute('CREATE TEMP TABLE requested(protein_id INTEGER PRIMARY KEY)')

    def lookup(self, proteins):
        ids={p:number(p) for p in proteins};started=time.monotonic()
        self.db.execute('DELETE FROM requested')
        self.db.executemany('INSERT INTO requested VALUES(?)',((n,) for n in set(ids.values())))
        found=dict(self.db.execute('SELECT q.protein_id,a.assembly_accessions FROM requested q CROSS JOIN protein_assemblies a ON a.protein_id=q.protein_id'))
        result={}
        for p,n in ids.items():
            raw=found.get(n);tokens=raw.split(';') if raw is not None else []
            # NA and repeated ERZ values remain in the raw table; the API returns distinct valid parents.
            result[p]=dict(found=raw is not None,assembly_accessions=list(dict.fromkeys(t for t in tokens if t!='NA')),
                           missing_assembly_tokens=tokens.count('NA'),raw_assembly_accessions=raw)
        return result,dict(requested_proteins=len(ids),matched_proteins=len(found),seconds=time.monotonic()-started)

    def close(self):self.db.close()


def build(cfg):
    root=Path(cfg['output_directory']).resolve();root.mkdir(parents=True,exist_ok=True)
    if str(root)=='/tmp' or '/tmp/' in str(root):raise ValueError('Databases must not be stored in /tmp')
    with (root/'writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        fingerprint=hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()
        if (root/'complete.json').exists():
            prior=json.loads((root/'complete.json').read_text())
            if prior['config_sha256']!=fingerprint:raise ValueError('Completed build uses another configuration')
            index=AssemblyIndex(root,cfg['cache_kib']);index.close()
            if cfg['delete_source_after_validation'] and not prior.get('source_archive_deleted'):
                source=Path(cfg['source']['path']);original=json.loads((root/'manifest.json').read_text())['source_identity']
                if source.exists():
                    st=source.stat()
                    if (st.st_size,st.st_mtime_ns)!=(original['bytes'],original['mtime_ns']):raise ValueError('Source changed before cleanup')
                    source.unlink()
                prior['source_archive_deleted']=True;save(root/'complete.json',prior)
            return prior
        source=Path(cfg['source']['path']).resolve();st=source.stat()
        archive=json.loads(Path(cfg['source']['download_receipt']).read_text())
        if (archive['bytes'],archive['source']['md5'],archive['source']['source']['url'])!=(cfg['source']['bytes'],cfg['source']['md5'],cfg['source']['url']):
            raise ValueError('Download receipt does not match configured source')
        if Path(archive['path']).resolve()!=source or st.st_size!=cfg['source']['bytes']:raise ValueError('Source path/size mismatch')
        source_identity=dict(path=str(source),bytes=st.st_size,mtime_ns=st.st_mtime_ns)
        manifest=dict(config_sha256=fingerprint,source_identity=source_identity,config=cfg)
        if (root/'manifest.json').exists():
            if json.loads((root/'manifest.json').read_text())!=manifest:raise ValueError('Resume source/configuration changed')
        else:save(root/'manifest.json',manifest)
        samples={}
        with gzip.open(source,'rt') as inp:
            for _ in range(cfg['benchmark_proteins']):
                line=next(inp);p,value=line.rstrip('\n').split('\t',1);samples[p]=value
        executable=root/'loader'
        subprocess.run([cfg['compiler'],'-O3','-std=c++17',cfg['native_source'],'-o',str(executable),'-lsqlite3','-lz','-lcrypto'],check=True)
        database=root/'assemblies.sqlite.partial'
        if (root/'assemblies.sqlite').exists():
            if database.exists():raise ValueError('Both published and partial databases exist without a receipt')
            (root/'assemblies.sqlite').replace(database)
        subprocess.run([str(executable),str(source),str(database),str(root/'status.json'),str(cfg['expected_rows']),str(cfg['cache_kib']),str(cfg['commit_rows'])],check=True)
        validation=json.loads((root/'status.json').read_text())
        if validation['stage']!='complete' or validation['rows']!=cfg['expected_rows']:raise ValueError('Validation incomplete')
        after=source.stat()
        if (after.st_size,after.st_mtime_ns)!=(st.st_size,st.st_mtime_ns):raise ValueError('Source changed during build')
        final=root/'assemblies.sqlite';database.replace(final);fs=final.stat()
        result=dict(status='complete',schema='mgnify_assembly_lists_v1',release=cfg['release'],source=cfg['source'],
                    archive_sha256=archive['sha256'],config_sha256=fingerprint,validation=validation,
                    database=dict(path=str(final),bytes=fs.st_size,mtime_ns=fs.st_mtime_ns))
        # Publish only while holding the writer lock, then verify real indexed batch results.
        save(root/'complete.json',result)
        try:
            index=AssemblyIndex(root,cfg['cache_kib'])
            found,bench=index.lookup(samples)
            if any(found[p]['raw_assembly_accessions']!=value for p,value in samples.items()):raise ValueError('Batch lookup differs from source')
            bench['query_plan']=list(index.db.execute('EXPLAIN QUERY PLAN SELECT q.protein_id,a.assembly_accessions FROM requested q CROSS JOIN protein_assemblies a ON a.protein_id=q.protein_id'))
            index.close();result['batch_validation']=bench;save(root/'complete.json',result)
        except Exception:
            (root/'complete.json').unlink();final.replace(database);raise
        if cfg['delete_source_after_validation']:
            source.unlink();result['source_archive_deleted']=True;save(root/'complete.json',result)
        return result


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    b=sub.add_parser('build');b.add_argument('--config',type=Path,required=True)
    q=sub.add_parser('lookup')
    for key in ('index','ids','output'):q.add_argument('--'+key,type=Path,required=True)
    q.add_argument('--cache-kib',type=int,required=True)
    args=parser.parse_args()
    if args.command=='build':print(json.dumps(build(json.loads(args.config.read_text())),indent=2));return
    index=AssemblyIndex(args.index,args.cache_kib)
    try:
        found,stats=index.lookup(args.ids.read_text().splitlines())
        with args.output.open('w') as out:
            out.write('protein_id\tassembly_accession\tstatus\n')
            for protein,value in found.items():
                for assembly in value['assembly_accessions']:out.write(protein+'\t'+assembly+'\tassembly_only\n')
                if not value['assembly_accessions']:out.write(protein+'\t\t'+('no_valid_assembly' if value['found'] else 'absent_from_legacy_table')+'\n')
        print(json.dumps(stats))
    finally:index.close()


if __name__=='__main__':main()
