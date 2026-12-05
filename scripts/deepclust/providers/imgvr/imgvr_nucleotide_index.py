#!/usr/bin/env python3
"""Build a release-pinned BGZF/FAI nucleotide cache for IMG/VR; no plain FASTA retained."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import fcntl
import json
from pathlib import Path
import signal
import subprocess
import time

import duckdb

from scripts.deepclust.common.nucleotide_common import now, write_json
from scripts.deepclust.common.script_config import ArgumentParser, default_value


def quote(value):return "'"+str(value).replace("'","''")+"'"


def make_catalogue(index, metadata, database, threads, memory_limit):
    con=duckdb.connect(str(database))
    try:
        con.execute('SET threads='+str(threads));con.execute('SET memory_limit='+quote(memory_limit))
        con.execute("CREATE OR REPLACE TABLE records AS SELECT name, length, split_part(name,'|',1) AS uvig,split_part(name,'|',2) AS taxon,split_part(name,'|',3) AS scaffold,split_part(name,'|',4) AS coordinates FROM read_csv("+quote(index)+",header=false,delim='\t',quote='',columns={'name':'VARCHAR','length':'UBIGINT','offset':'UBIGINT','bases':'UBIGINT','width':'UBIGINT'}) ORDER BY uvig,name")
        rows,unique_names,uvigs=con.execute('SELECT count(*),count(DISTINCT name),count(DISTINCT uvig) FROM records').fetchone()
        if not rows or rows!=unique_names:raise ValueError('Empty or duplicate nucleotide FASTA record identifiers')
        con.execute('CREATE OR REPLACE TABLE annotations AS SELECT "UVIG" AS uvig,"Taxon_oid" AS metadata_taxon,"Scaffold_oid" AS original_scaffold,"Coordinates (\'whole\' if the UViG is the entire contig)" AS original_coordinates,"Topology" AS topology,try_cast("Length" AS UBIGINT) AS metadata_length FROM read_csv('+quote(metadata)+",header=true,delim='\t',quote='',escape='',all_varchar=true,max_line_size=16777216) ORDER BY uvig")
        meta_rows,meta_unique=con.execute('SELECT count(*),count(DISTINCT uvig) FROM annotations').fetchone()
        if meta_rows!=meta_unique:raise ValueError('Duplicate UViG metadata rows require explicit disambiguation')
        missing=con.execute('SELECT count(*) FROM records r ANTI JOIN annotations a USING(uvig)').fetchone()[0]
        con.execute('CHECKPOINT')
        return dict(nucleotide_records=rows,unique_uvigs=uvigs,metadata_records=meta_rows,records_without_metadata=missing)
    finally:con.close()


def run(args):
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'.index.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:return _run_locked(args)
        except BaseException as error:
            write_json(args.output/'status.json',dict(updated=now(),stage='failed',release=args.release,error=str(error)))
            raise


def _run_locked(args):
    manifest=json.loads(args.manifest.read_text())
    if manifest['release']!=args.release:raise ValueError('Full-cache manifest release mismatch')
    nucleotides=[x for x in manifest['files'] if x['role']=='nucleotide_gzip']
    annotations=[x for x in manifest['files'] if x['file_name']=='IMGVR_all_Sequence_information.tsv']
    if len(nucleotides)!=1 or len(annotations)!=1:raise ValueError('Manifest needs exactly one nucleotide and one sequence-metadata asset')
    source=nucleotides[0];metadata=annotations[0]
    for item in [source,metadata]:
        if Path(item['path']).stat().st_size!=item.get('stored_bytes',item['bytes']):raise ValueError('Cached source size mismatch')
    identity=dict(release=args.release,source=source,metadata=metadata)
    args.output.mkdir(parents=True,exist_ok=True)
    ready=args.output/'ready.json'
    if ready.exists():
        receipt=json.loads(ready.read_text())
        if receipt['input']!=identity:raise ValueError('Index belongs to another source release')
        for file in receipt['files'].values():
            if (args.output/file['name']).stat().st_size!=file['bytes']:raise ValueError('Published index size mismatch')
        print(json.dumps(dict(stage='reused',**receipt)),flush=True);return receipt
    def report(stage,**values):
        row=dict(updated=now(),stage=stage,release=args.release,**values)
        write_json(args.output/'status.json',row);print(json.dumps(row),flush=True)
    data=args.output/'nucleotides.fa.bgz';fai=Path(str(data)+'.fai');gzi=Path(str(data)+'.gzi');database=args.output/'catalogue.duckdb'
    existing_bgzf = source.get('storage_format') == 'bgzf'
    if existing_bgzf:
        data = Path(source['path']).resolve()
        gzi = Path(str(data) + '.gzi')
        fai = Path(str(data) + '.fai')
    compression_receipt=args.output/'compression_ready.json'
    try:
        if compression_receipt.exists():
            prior=json.loads(compression_receipt.read_text())
            if prior['input']!=identity:raise ValueError('Partial index source changed')
            for p in [data,fai,gzi]:
                if p.stat().st_size!=prior['files'][p.name]:raise ValueError('Completed compression file changed')
            report('reusing_completed_compression')
        elif existing_bgzf:
            import gzip
            if not gzi.is_file():
                raise FileNotFoundError(gzi)
            temporary_fai = Path(str(fai) + '.partial')
            with gzip.open(data, 'rb') as inp, (args.output/'stream.log').open('ab') as log:
                # The tee records logical offsets before forwarding bytes.
                with subprocess.Popen([str(args.fai_tee), str(temporary_fai), str(args.heartbeat_seconds)],
                                      stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=log) as proc:
                    import shutil
                    with proc.stdin:
                        shutil.copyfileobj(inp, proc.stdin, 1024 * 1024)
                    if proc.wait():
                        raise ValueError('Building FASTA index failed')
            temporary_fai.replace(fai)
        else:
            report('compressing_and_indexing')
            temporary=Path(str(data)+'.partial');temporary_fai=Path(str(fai)+'.partial');temporary_gzi=Path(str(gzi)+'.partial')
            children=[]
            with temporary.open('wb') as out,(args.output/'stream.log').open('ab') as log:
                try:
                    dec=subprocess.Popen([str(args.pigz),'-d','-c',source['path']],stdout=subprocess.PIPE,stderr=log);children.append(dec)
                    tee=subprocess.Popen([str(args.fai_tee),str(temporary_fai),str(args.heartbeat_seconds)],stdin=dec.stdout,stdout=subprocess.PIPE,stderr=log);children.append(tee);dec.stdout.close()
                    zip_=subprocess.Popen([str(args.bgzip),'-c','-i','-I',str(temporary_gzi),'-@',str(args.threads),'-l',str(args.compression_level)],stdin=tee.stdout,stdout=out,stderr=log);children.append(zip_);tee.stdout.close()
                    while any(p.poll() is None for p in children):
                        failures=[p.returncode for p in children if p.returncode not in [None,0]]
                        if failures:raise RuntimeError('FASTA indexing pipeline failed: '+str(failures))
                        report('compressing_and_indexing',compressed_bytes=temporary.stat().st_size,fai_bytes=temporary_fai.stat().st_size if temporary_fai.exists() else 0)
                        time.sleep(args.heartbeat_seconds)
                    if any(p.returncode for p in children):raise RuntimeError('FASTA indexing pipeline failed; inspect stream.log')
                finally:
                    for p in children:
                        if p.poll() is None:p.terminate()
                    for p in children:p.wait()
            temporary.replace(data);temporary_fai.replace(fai);temporary_gzi.replace(gzi)
            write_json(compression_receipt,dict(input=identity,completed=now(),files={p.name:p.stat().st_size for p in [data,fai,gzi]}))
        report('building_record_catalogue')
        counts=make_catalogue(fai,Path(metadata['path']),database,args.threads,args.memory_limit)
        files={key:dict(name=p.name if p.parent == args.output.resolve() or p.parent == args.output else str(p.resolve()),bytes=p.stat().st_size) for key,p in [('bgzf',data),('fai',fai),('gzi',gzi),('catalogue',database)]}
        result=dict(input=identity,completed=now(),files=files,**counts)
        write_json(ready,result);report('ready',**counts);return result
    except BaseException as error:report('failed',error=str(error));raise


def main():
    p=ArgumentParser(source_id=__file__,description=__doc__)
    for name in ['manifest','output','pigz','bgzip','fai-tee']:p.add_argument('--'+name,type=Path,required=True)
    for name in ['release','memory-limit']:p.add_argument('--'+name,required=True)
    p.add_argument('--threads',type=int,required=True)
    p.add_argument('--compression-level',type=int,default=default_value(__file__,'compression_level'))
    p.add_argument('--heartbeat-seconds',type=float,default=default_value(__file__,'heartbeat_seconds'))
    a=p.parse_args()
    if a.threads<=0 or a.heartbeat_seconds<=0 or not 0<=a.compression_level<=9:p.error('Invalid indexing resource settings')
    def interrupted(*_):raise KeyboardInterrupt('Index construction interrupted')
    for sig in [signal.SIGTERM,signal.SIGINT]:signal.signal(sig,interrupted)
    run(a)


if __name__=='__main__':main()
