#!/usr/bin/env python3
"""Index official IMG/VR protein headers and count exact IDs in DeepClust.

Can consume a growing JGI ZIP without extracting a second giant FASTA. The
embedded gzip is accepted only after its CRC and published compressed MD5 pass.
Counts establish identifier membership, not amino-acid sequence equivalence.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
from collections import Counter
import fcntl
import gzip
import hashlib
import json
from pathlib import Path
import re
import struct
import threading
import time
import zlib

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from scripts.deepclust.common.nucleotide_common import now, write_json
from scripts.deepclust.common.script_config import ArgumentParser, default_value


def parse_header(line):
    fields=line.removeprefix('>').strip().split()[0].split('|')
    if len(fields)!=3 or not fields[0].startswith('IMGVR_') or not fields[1].isdigit() or not fields[2]:
        raise ValueError('Unexpected IMG/VR header: '+line[:200])
    uvig,taxon,gene=fields
    kind='Ga' if re.fullmatch(r'Ga\d+_.+',gene) else 'numeric' if gene.isdigit() else 'legacy'
    return dict(gene=gene,uvig=uvig,taxon=taxon,kind=kind)


def zip_gzip_offset(handle, member):
    # JGI puts its short manifest first. Find the named local header, without
    # requiring the ZIP central directory (which is unavailable during download).
    data=handle.read(1024*1024)
    start=0
    while True:
        start=data.find(b'PK\x03\x04',start)
        if start<0:raise ValueError('Requested ZIP member local header not found in first MiB')
        values=struct.unpack('<4s5H3I2H',data[start:start+30])
        name=data[start+30:start+30+values[9]].decode()
        if name==member or name.endswith('/'+member):
            if values[3]!=0:raise ValueError('Growing ZIP requires a stored gzip member')
            return start+30+values[9]+values[10]
        start+=4


def build_index(args, report):
    identity=dict(path=str(args.protein_source.resolve()),bytes=args.compressed_bytes,
                  md5=args.compressed_md5,member=args.zip_member,release=args.release)
    receipt=args.output/'protein_index_ready.json'
    if receipt.exists():
        old=json.loads(receipt.read_text())
        if old['input']!=identity:raise ValueError('Protein index input changed')
        return old
    directory=args.output/'protein_headers'
    directory.mkdir(exist_ok=True)
    # Incomplete runs are rebuilt, never combined with a different partial index.
    for old in directory.glob('part-*.parquet*'):old.unlink()
    digest=hashlib.md5();decoder=zlib.decompressobj(31);remaining=args.compressed_bytes
    rows=[];counts=Counter();part=0;carry=b'';started=time.monotonic();last=time.monotonic()
    def flush():
        nonlocal part
        if not rows:return
        target=directory/('part-%06d.parquet'%part)
        temporary=target.with_suffix('.parquet.partial')
        pq.write_table(pa.Table.from_pylist(rows),temporary,compression='zstd')
        temporary.replace(target);rows.clear();part+=1
    with args.protein_source.open('rb') as handle:
        offset=zip_gzip_offset(handle,args.zip_member) if args.zip_member else 0
        handle.seek(offset)
        while remaining:
            block=handle.read(min(args.read_bytes,remaining))
            if not block:
                if time.monotonic()-started>args.max_wait_hours*3600:
                    raise TimeoutError('Protein download did not finish before deadline')
                time.sleep(args.poll_seconds)
            else:
                remaining-=len(block);digest.update(block)
                text=carry+decoder.decompress(block)
                if decoder.unused_data or (decoder.eof and remaining):
                    raise ValueError('Trailing or concatenated gzip data requires a separate validated import')
                lines=text.split(b'\n');carry=lines.pop()
                for line in lines:
                    if line.startswith(b'>'):
                        row=parse_header(line.decode());rows.append(row);counts[row['kind']]+=1
                        if len(rows)>=args.batch_rows:flush()
            if time.monotonic()-last>=args.heartbeat_seconds:
                report('indexing_protein_headers',compressed_bytes_read=args.compressed_bytes-remaining,
                       protein_headers=sum(counts.values()),header_classes=dict(counts))
                last=time.monotonic()
        if carry.startswith(b'>'):rows.append(parse_header(carry.decode()));counts[rows[-1]['kind']]+=1
        if not decoder.eof:raise ValueError('Incomplete protein gzip stream')
        if decoder.unused_data:raise ValueError('Trailing or concatenated gzip data requires a separate validated import')
        if digest.hexdigest()!=args.compressed_md5:raise ValueError('Protein compressed MD5 mismatch')
        flush()
    result=dict(input=identity,completed=now(),protein_headers=sum(counts.values()),
                header_classes=dict(counts),parts=part)
    write_json(receipt,result)
    return result


def quote(value):
    return "'"+str(value).replace("'","''")+"'"


def count_membership(connection, deepclust, headers, output, id_column):
    if not re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*',id_column):raise ValueError('Invalid column name')
    connection.execute('CREATE OR REPLACE TABLE vr AS SELECT DISTINCT * FROM read_parquet('+quote(headers)+')')
    connection.execute('CREATE OR REPLACE TABLE gene_scope AS SELECT gene, count(DISTINCT taxon) AS taxa FROM vr GROUP BY gene')
    connection.execute('CREATE OR REPLACE TABLE vr_keys AS SELECT v.*, s.taxa FROM vr v JOIN gene_scope s USING(gene)')
    # Match original IMG gene identifiers, never infer a scaffold by truncation.
    # Other DeepClust sources are excluded even if their suffix happens to match.
    query=f"""WITH img AS (
      SELECT {id_column} AS accession,
        regexp_replace(regexp_replace({id_column}, '^.*_JGI_', ''), '^(NON_Aquatic_|Aquatic_)', '') AS gene
      FROM read_parquet({quote(deepclust)}) WHERE contains({id_column}, '_JGI_')
    ) SELECT img.*, vr_keys.uvig,vr_keys.taxon,vr_keys.kind,
      CASE WHEN taxa>1 THEN 'ambiguous_taxon' WHEN kind='legacy' THEN 'legacy_candidate'
      ELSE 'exact_native_id' END AS evidence
      FROM img JOIN vr_keys USING(gene)"""
    connection.execute('COPY ('+query+') TO '+quote(output)+' (FORMAT PARQUET, COMPRESSION ZSTD)')
    counts=connection.execute('SELECT evidence,count(*) AS membership_rows,count(DISTINCT accession) AS unique_proteins,count(DISTINCT gene) AS unique_native_ids,count(DISTINCT uvig) AS viral_sequences FROM read_parquet('+quote(output)+') GROUP BY evidence ORDER BY evidence').fetchall()
    fields=['evidence','membership_rows','unique_proteins','unique_native_ids','viral_sequences']
    membership=connection.execute("SELECT CASE WHEN kind IN ('Ga','numeric') THEN 'exact_Ga_or_numeric_native_id' ELSE 'legacy_name_candidate' END AS membership_class,count(DISTINCT accession),count(DISTINCT uvig),count(*),count(DISTINCT CASE WHEN evidence='ambiguous_taxon' THEN accession END) FROM read_parquet("+quote(output)+') GROUP BY membership_class ORDER BY membership_class').fetchall()
    membership_fields=['membership_class','unique_proteins','viral_records','membership_rows','proteins_with_multiple_taxa']
    return dict(counts=[dict(zip(fields,row)) for row in counts],
                membership_counts=[dict(zip(membership_fields,row)) for row in membership],
                catalogue=connection.execute('SELECT count(*),count(DISTINCT gene),count(DISTINCT uvig) FROM vr').fetchone(),
                interpretation='Ga/numeric native-ID membership; no amino-acid comparison. Taxon ambiguity is a separate provenance flag and does not remove identifier presence. Legacy names remain candidates. The counts array groups mapping evidence; membership_counts groups protein identifier evidence.')


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    for name in ['protein-source','deepclust','output','temporary-directory']:
        parser.add_argument('--'+name,type=Path,required=True)
    for name in ['compressed-md5','release','id-column','memory-limit']:
        parser.add_argument('--'+name,required=True)
    parser.add_argument('--compressed-bytes',type=int,required=True)
    parser.add_argument('--zip-member',help='Filename of a stored gzip member in an existing/growing ZIP')
    parser.add_argument('--threads',type=int,required=True)
    for name in ['batch_rows','read_bytes']:
        parser.add_argument('--'+name.replace('_','-'),type=int,default=default_value(__file__,name))
    for name in ['poll_seconds','heartbeat_seconds','max_wait_hours']:
        parser.add_argument('--'+name.replace('_','-'),type=float,default=default_value(__file__,name))
    args=parser.parse_args()
    if min(args.compressed_bytes,args.threads,args.batch_rows,args.read_bytes,args.poll_seconds,args.heartbeat_seconds,args.max_wait_hours)<=0:parser.error('Sizes, threads and times must be positive')
    args.output.mkdir(parents=True,exist_ok=True);args.temporary_directory.mkdir(parents=True,exist_ok=True)
    lock=(args.output/'.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    def report(stage,**values):
        value=dict(updated=now(),stage=stage,release=args.release,**values)
        write_json(args.output/'status.json',value);print(json.dumps(value),flush=True)
    try:
        index=build_index(args,report)
        report('joining_full_deepclust',index=index)
        con=duckdb.connect(str(args.output/'membership.duckdb'))
        con.execute('SET threads='+str(args.threads));con.execute('SET memory_limit='+quote(args.memory_limit))
        con.execute('SET temp_directory='+quote(args.temporary_directory))
        stop=threading.Event()
        def heartbeat():
            while not stop.wait(args.heartbeat_seconds):report('joining_full_deepclust',index=index)
        thread=threading.Thread(target=heartbeat,daemon=True);thread.start()
        try:
            matched=args.output/'matches.parquet.partial'
            result=count_membership(con,args.deepclust,args.output/'protein_headers/*.parquet',matched,args.id_column)
            matched.replace(args.output/'matches.parquet')
        finally:stop.set();thread.join();con.close()
        write_json(args.output/'counts.json',dict(completed=now(),release=args.release,index=index,**result))
        report('complete',**result)
    except Exception as error:
        report('failed',error=str(error));raise


if __name__=='__main__':main()
