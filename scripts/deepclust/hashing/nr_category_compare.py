#!/usr/bin/env python3
"""Scan a pinned NR BLAST database against the explicit missing-IPG20 hash list.

Matched inputs produce classification counts only. Other NR sequences produce
one representative accession per normalized A20 hash and classification.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from concurrent.futures import ThreadPoolExecutor,wait,FIRST_COMPLETED
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shlex
import signal
import subprocess
import threading
import time

import duckdb
import pyarrow.parquet as pq
from scripts.deepclust.hashing.hash_all_deepclust import atomic_json,fingerprint
from scripts.deepclust.hashing.nr_category_inputs import prepare_index,prepare_taxonomy,ROOT


def pin_database(config,output):
    saved=output/'database_snapshot.json'
    if saved.exists():
        data=json.loads(saved.read_text())
        if data['prefix']!=str(Path(config['db_prefix']).resolve()):raise ValueError('NR prefix changed')
        for expected in data['files']:
            if fingerprint(Path(expected['path']))!=expected:raise ValueError('Pinned NR file changed: '+expected['path'])
        return data
    prefix=Path(config['db_prefix']).resolve();alias=prefix.with_suffix('.pal')
    tokens=[]
    for line in alias.read_text().splitlines():
        if line.startswith('DBLIST '):tokens=shlex.split(line)[1:]
    if not tokens or len(tokens)!=len(set(tokens)):raise ValueError('Invalid NR volume list')
    def metadata(path):
        result=subprocess.run([config['blastdbcmd'],'-db',str(path),'-dbtype','prot','-metadata'],capture_output=True,text=True,check=True,timeout=config['metadata_timeout'])
        return json.loads(result.stdout)
    full=metadata(prefix);volumes=[]
    for i,token in enumerate(tokens):
        path=(prefix.parent/token).resolve();m=metadata(path)
        volumes.append(dict(name=path.name,prefix=str(path),metadata=m))
        if i%20==0:print(json.dumps(dict(stage='pinning_NR',volumes_checked=i+1,volumes_total=len(tokens))),flush=True)
    if sum(v['metadata']['number-of-sequences'] for v in volumes)!=full['number-of-sequences']:
        raise ValueError('NR volume counts do not match complete database')
    paths={alias.resolve()}
    for item in full['files']:
        candidate=Path(item)
        paths.add((candidate if candidate.is_absolute() else prefix.parent/candidate).resolve())
    data=dict(prefix=str(prefix),metadata=full,volumes=volumes,files=[fingerprint(p) for p in sorted(paths)],
              blastdbcmd_version=subprocess.check_output([config['blastdbcmd'],'-version'],text=True).strip())
    atomic_json(saved,data);return data


def scan_volume(config,helper,lookup,mask,volume,output,stop):
    target=output/'volumes'/volume['name'];target.mkdir(parents=True,exist_ok=True)
    receipt=target/'complete.json';spool=target/'outside.tsv.gz'
    if receipt.exists():
        saved=json.loads(receipt.read_text())
        if saved['sequence_records']!=volume['metadata']['number-of-sequences'] or fingerprint(spool)!=saved['output']:
            raise ValueError('Completed volume receipt mismatch')
        return saved
    processes=[]
    try:
        with (target/'worker.log').open('ab') as log:
            base=[config['blastdbcmd'],'-db',volume['prefix'],'-dbtype','prot','-entry','all']
            sequences=subprocess.Popen(base+['-outfmt','%o\t%s'],stdout=subprocess.PIPE,stderr=log);processes.append(sequences)
            deflines=subprocess.Popen(base+['-outfmt','%o\t%a\t%T\t%X'],stdout=subprocess.PIPE,stderr=log);processes.append(deflines)
            fd=deflines.stdout.fileno()
            command=[str(helper),'scan',str(output/'input_index'),str(config['prefix_bits']),str(lookup),str(mask),str(fd),str(target),str(config['progress_every'])]
            native=subprocess.Popen(command,stdin=sequences.stdout,stdout=log,stderr=log,pass_fds=(fd,));processes.append(native)
            sequences.stdout.close();deflines.stdout.close()
            while native.poll() is None:
                if stop.wait(1):raise InterruptedError('NR scan stopping')
            codes=[p.wait() for p in reversed(processes)]
            if any(codes):raise RuntimeError('NR volume pipeline failed '+str(codes)+'; see '+str(target/'worker.log'))
        stats=json.loads((target/'scan.json').read_text())
        if stats['sequence_records']!=volume['metadata']['number-of-sequences']:raise ValueError('NR sequence count mismatch')
        (target/'outside.tsv.gz.partial').replace(spool)
        audit=target/'decoded_stops.tsv.partial'
        if audit.exists():audit.replace(target/'decoded_stops.tsv')
        stats.update(output=fingerprint(spool),completed=time.time());atomic_json(receipt,stats);return stats
    finally:
        for process in processes:
            if process.poll() is None:process.terminate()
        for process in processes:
            try:process.wait(timeout=10)
            except subprocess.TimeoutExpired:process.kill();process.wait()


def consolidate(config,output,helper,mask,volumes,index,snapshot,taxonomy):
    subprocess.run([str(helper),'summarize',str(mask),str(output/'matched_input_masks.summary.json')],check=True)
    matched=json.loads((output/'matched_input_masks.summary.json').read_text())
    if matched['input_hashes']!=index['identity']['unique_hashes']:raise ValueError('Input mask count mismatch')
    files=[v['output']['path'] for v in volumes if v['outside_hash_category_rows']]
    final=output/'NR_outside_input.representatives.parquet';partial=final.with_suffix('.parquet.partial')
    con=duckdb.connect(str(output/'aggregate.duckdb'))
    con.execute('SET memory_limit = ?', [config['duckdb_memory_limit']]);con.execute('SET threads = ?', [config['duckdb_threads']])
    Path(config['duckdb_temp_directory']).mkdir(parents=True,exist_ok=True)
    con.execute('SET temp_directory = ?', [config['duckdb_temp_directory']])
    quote=lambda s:"'"+str(s).replace("'","''")+"'"
    labels='['+','.join(quote(s) for s in config['categories'])+']'
    if files:
        source='read_csv(['+','.join(quote(p) for p in files)+"], delim='\\t', header=false, auto_detect=false, quote='', escape='', compression='gzip', columns={'sha256':'VARCHAR','category_code':'INTEGER','protein_accession':'VARCHAR','taxid':'UBIGINT'})"
        sql="""COPY (
          WITH grouped AS (
            SELECT unhex(sha256) AS digest, category_code,
                   min(struct_pack(protein_accession := protein_accession, taxid := taxid)) AS representative
            FROM SOURCE GROUP BY digest,category_code
          )
          SELECT lower(hex(digest)) AS sha256, LABELS[category_code+1] AS category,
                 representative.protein_accession AS protein_accession,
                 representative.taxid AS taxid FROM grouped
        ) TO DEST (FORMAT PARQUET, COMPRESSION ZSTD)""".replace('SOURCE',source).replace('LABELS',labels).replace('DEST',quote(partial))
        con.execute(sql)
    else:
        con.execute('COPY (SELECT NULL::VARCHAR sha256,NULL::VARCHAR category,NULL::VARCHAR protein_accession,NULL::UBIGINT taxid WHERE false) TO '+quote(partial)+' (FORMAT PARQUET)')
    outside=dict(con.execute('SELECT category,count(*) FROM read_parquet(?) GROUP BY category',[str(partial)]).fetchall());partial.replace(final)
    rows=pq.ParquetFile(final).metadata.num_rows
    if config['output_format']=='tsv.gz':
        tsv=output/'NR_outside_input.representatives.tsv.gz';temporary=tsv.with_suffix('.gz.partial')
        count=con.execute('COPY (SELECT * FROM read_parquet('+quote(final)+")) TO "+quote(temporary)+" (FORMAT CSV, DELIMITER '\t', HEADER true, COMPRESSION gzip, QUOTE '', ESCAPE '')").fetchone()[0]
        if count!=rows:raise ValueError('Compressed TSV row count mismatch')
        temporary.replace(tsv);final.unlink();final=tsv
    elif config['output_format']!='parquet':raise ValueError('Unknown output_format')
    con.close()
    hist=matched['mask_histogram'];distribution={label:sum(n for value,n in enumerate(hist) if value&(1<<code)) for code,label in enumerate(config['categories'])}
    decoded_accessions=[]
    for audit in sorted((output/'volumes').glob('*/decoded_stops.tsv')):
        with audit.open() as stream:
            for row in csv.DictReader(stream,delimiter='\t'):
                decoded_accessions.append(dict(volume=audit.parent.name,protein_accession=row['protein_accession'],
                    oid=int(row['oid']),encoded_stop_bytes=int(row['encoded_stop_bytes']),normalized_length=int(row['normalized_length'])))
    with (output/'classification_counts.tsv').open('w') as stream:
        writer=csv.writer(stream,delimiter='\t');writer.writerow(['category','unique_input_hashes_found_in_NR','NR_outside_input_hash_category_pairs'])
        for label in config['categories']:writer.writerow([label,distribution[label],outside.get(label,0)])
    result=dict(status='complete',input_hashes=matched['input_hashes'],input_hashes_found_in_NR=matched['found'],
                input_hashes_absent_from_NR=matched['absent'],matched_input_category_counts=distribution,
                matched_input_hashes_in_multiple_categories=sum(n for value,n in enumerate(hist) if value.bit_count()>1),
                NR_outside_input_hash_category_counts=outside,NR_outside_input_representative_rows=rows,
                representatives=fingerprint(final),NR_sequences=snapshot['metadata']['number-of-sequences'],
                NR_release=snapshot['metadata']['last-updated'],taxonomy_source=taxonomy['source'],categories=config['categories'],
                blast_stop_bytes_decoded=sum(v.get('blast_stop_bytes_decoded',0) for v in volumes),
                NR_records_with_decoded_stops=sum(v.get('sequence_records_with_decoded_stops',0) for v in volumes),
                decoded_stop_accessions=decoded_accessions,
                counting_unit='Unique normalized A20 hash per classification; cross-class hashes count once in each applicable group',
                output_format=config['output_format'],representative_rule='Lexicographically smallest reported defline accession per hash/category; smallest taxid breaks ties',completed=time.time())
    atomic_json(output/'summary.json',result);return result


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True);args=parser.parse_args();config=json.loads(args.config.read_text())
    if len(config['categories'])!=8 or len(set(config['categories']))!=8 or config['workers']<1:raise ValueError('Expected eight unique classes including unclassified and positive workers')
    output=Path(config['output_dir']);output.mkdir(parents=True,exist_ok=True)
    lock=(output/'.run.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    stop=threading.Event()
    for sig in (signal.SIGINT,signal.SIGTERM):signal.signal(sig,lambda *_:stop.set())
    def stage(name,**extra):
        value=dict(stage=name,pid=os.getpid(),updated=time.time(),**extra);atomic_json(output/'status.json',value);print(json.dumps(value),flush=True)
    stage('preparing_inputs');taxonomy=prepare_taxonomy(config);helper,index=prepare_index(config)
    stage('pinning_NR');snapshot=pin_database(config,output)
    identity=dict(database=snapshot,taxonomy=taxonomy,input=index['identity'],categories=config['categories'],native_sha256=hashlib.sha256((ROOT/'src/deepclust/nr_category_scan.cpp').read_bytes()).hexdigest())
    identity_path=output/'scan_identity.json'
    if identity_path.exists():
        previous=json.loads(identity_path.read_text())
        if previous!=identity:
            old=dict(previous);new=dict(identity);old_sha=old.pop('native_sha256');new_sha=new.pop('native_sha256')
            if old!=new or old_sha not in config.get('compatible_native_decoders',[]):
                raise ValueError('Scan source/classification identity changed')
            # Explicit operator-approved decoder migration. The old strict
            # parser could complete only stop-free volumes; those hash results
            # are unchanged. Never use this to change sources or taxonomy rules.
            atomic_json(output/'native_decoder_migration.json',dict(previous_native_sha256=old_sha,
                new_native_sha256=new_sha,reason=config['native_decoder_migration_reason'],
                completed_volumes_preserved=len(list((output/'volumes').glob('*/complete.json'))),updated=time.time()))
    atomic_json(identity_path,identity);mask=output/'matched_input_category_masks.uint8';expected=index['identity']['unique_hashes']
    if not mask.exists():
        if list((output/'volumes').glob('*/complete.json')):raise ValueError('Match masks missing from a checkpointed scan')
        with mask.open('wb') as f:f.truncate(expected)
    if mask.stat().st_size!=expected:raise ValueError('Match-mask size changed')
    completed={};errors={};remaining=iter(snapshot['volumes']);pending={};started=time.monotonic()
    with ThreadPoolExecutor(max_workers=config['workers']) as pool:
        def fill():
            while len(pending)<config['workers'] and not stop.is_set():
                volume=next(remaining,None)
                if volume is None:break
                future=pool.submit(scan_volume,config,helper,Path(taxonomy['lookup']['path']),mask,volume,output,stop);pending[future]=volume
        fill();last=0
        while pending:
            ready,_=wait(pending,timeout=config['heartbeat_seconds'],return_when=FIRST_COMPLETED)
            for future in ready:
                volume=pending.pop(future)
                try:completed[volume['name']]=future.result()
                except Exception as error:errors[volume['name']]=str(error)
            if time.monotonic()-last>=config['heartbeat_seconds']:
                scanned=sum(v['sequence_records'] for v in completed.values())
                for volume in pending.values():
                    p=output/'volumes'/volume['name']/'progress.json'
                    if p.exists():scanned+=json.loads(p.read_text())['sequence_records']
                stage('scanning_NR',volumes_complete=len(completed),volumes_total=len(snapshot['volumes']),sequence_records_scanned=scanned,NR_sequence_records=snapshot['metadata']['number-of-sequences'],active_volumes=[v['name'] for v in pending.values()],errors=errors,elapsed_seconds=time.monotonic()-started)
                last=time.monotonic()
            fill()
    if stop.is_set():stage('interrupted',errors=errors);return
    if errors:stage('failed_volumes',errors=errors);raise RuntimeError('Some NR volumes failed; completed volumes remain reusable')
    if sum(v['sequence_records'] for v in completed.values())!=snapshot['metadata']['number-of-sequences']:raise ValueError('Incomplete NR scan')
    pin_database(config,output)
    stage('deduplicating_hash_category_representatives')
    result=consolidate(config,output,helper,mask,[completed[v['name']] for v in snapshot['volumes']],index,snapshot,taxonomy)
    stage('complete',summary=result)


if __name__=='__main__':main()
