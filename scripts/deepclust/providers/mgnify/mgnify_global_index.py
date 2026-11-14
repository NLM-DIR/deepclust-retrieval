#!/usr/bin/env python3
"""Index every MGnify protein ID to metadata blocks without duplicating metadata."""
if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
import argparse
import bisect
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import threading
import time

import duckdb
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scripts.deepclust.common.nucleotide_common import now, write_json, Unresolved

COLUMNS = ['protein_id','occurrence_id','contig_id','contig_name','contig_length',
           'assembly_accession','pipeline_version']
INDEX_COLUMNS = ['packed_location']
SCHEMA = 'mgnify_protein_block_locations_v1'


def identity(path):
    path=Path(path).resolve();s=path.stat()
    with path.open('rb') as f:
        f.seek(-8,2);tail=f.read(8)
        if tail[4:]!=b'PAR1':raise ValueError('Not a complete Parquet file')
        length=int.from_bytes(tail[:4],'little');f.seek(-8-length,2)
        footer=f.read(length)
    return dict(path=str(path),bytes=s.st_size,mtime_ns=s.st_mtime_ns,
                footer_sha256=hashlib.sha256(footer).hexdigest())


def sql_string(value):
    return "'"+str(value).replace("'","''")+"'"


def validate(path, pairs):
    p=pq.ParquetFile(path)
    if p.schema_arrow.names != INDEX_COLUMNS:raise ValueError('Unexpected index schema')
    if p.metadata.num_rows != pairs:raise ValueError('Index does not conserve emitted protein/block pairs')
    previous=None
    for g in range(p.num_row_groups):
        group=p.metadata.row_group(g);s=group.column(0).statistics
        if not s or not s.has_min_max or s.null_count or s.min<0:
            raise ValueError('Missing/invalid key range statistics')
        if previous is not None and s.min<=previous:raise ValueError('Index ranges overlap or are not sorted')
        previous=s.max
    return dict(index_pairs=p.metadata.num_rows,row_groups=p.num_row_groups,
                validation='complete source row coverage, pair-count conservation, strictly ordered key ranges')


def build(cfg):
    source=Path(cfg['metadata_file']).resolve();output=Path(cfg['index']).resolve()
    temp=Path(cfg['temporary_directory']).resolve()
    if source==output:raise ValueError('Index must not replace the source metadata')
    source_id=identity(source);metadata=pq.ParquetFile(source)
    if not set(COLUMNS).issubset(metadata.schema_arrow.names):raise ValueError('Missing source columns')
    if cfg['threads']<1 or cfg['max_files']>=1000 or cfg['max_files']<4 or cfg['progress_seconds']<=0:
        raise ValueError('Invalid resource/file-count configuration')
    output.parent.mkdir(parents=True,exist_ok=True);temp.mkdir(parents=True,exist_ok=True)
    receipt=Path(str(output)+'.complete.json');request=Path(str(output)+'.request.json')
    bits=max(1,(metadata.num_row_groups-1).bit_length())
    column=metadata.schema_arrow.get_field_index('protein_id')
    for g in range(metadata.num_row_groups):
        stats=metadata.metadata.row_group(g).column(column).statistics
        if not stats or not stats.has_min_max or stats.null_count or stats.min<0 or stats.max >= (1 << (64-bits)):
            raise ValueError('Protein ID does not fit validated packed-key representation')
    settings=dict(schema=SCHEMA,source=source_id,configuration=cfg,block_bits=bits)
    with Path(str(output)+'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if receipt.exists():
            saved=json.loads(receipt.read_text())
            if saved['source']!=source_id or saved['schema']!=SCHEMA or saved['index']!=identity(output):
                raise ValueError('Existing index/source identity differs')
            return saved
        if request.exists() and json.loads(request.read_text())!=settings:
            raise ValueError('Build directory belongs to different source/configuration')
        write_json(request,settings)
        if shutil.disk_usage(output.parent).free<cfg['minimum_free_bytes']:
            raise ValueError('Insufficient configured free-space reserve')
        partial=Path(str(output)+'.partial')
        # Only this builder's unpublished output is restarted; source remains read-only.
        if partial.exists():partial.unlink()
        conn=duckdb.connect()
        conn.execute('SET memory_limit='+sql_string(cfg['memory_limit']))
        conn.execute('SET threads='+str(int(cfg['threads'])))
        conn.execute('SET temp_directory='+sql_string(temp))
        conn.execute('SET max_temp_directory_size='+sql_string(cfg['max_temp_directory_size']))
        conn.execute('SET preserve_insertion_order=false')
        conn.execute('SET enable_progress_bar=false')
        stop=threading.Event();violations=[];started=time.monotonic();peak=[0]
        counts=dict(source_rows_processed=0,source_groups_processed=0,index_pairs_generated=0)
        def batches():
            for group in range(metadata.num_row_groups):
                ids=metadata.read_row_group(group,columns=['protein_id'],use_threads=False)['protein_id']
                unique=pc.cast(pc.unique(ids),pa.uint64())
                packed=pc.bit_wise_or(pc.shift_left(unique,pa.scalar(bits,type=pa.uint64())),pa.scalar(group,type=pa.uint64()))
                counts['source_rows_processed']+=len(ids)
                counts['source_groups_processed']+=1
                counts['index_pairs_generated']+=len(packed)
                yield pa.record_batch([packed],names=INDEX_COLUMNS)
        stream=pa.RecordBatchReader.from_batches(pa.schema([('packed_location',pa.uint64())]),batches())
        conn.register('locations',stream)
        status=Path(str(output)+'.status.json')
        def monitor():
            while not stop.wait(cfg['progress_seconds']):
                files=list(temp.rglob('*'));files=[p for p in files if p.is_file()]
                peak[0]=max(peak[0],len(files))
                if len(files)>cfg['max_files']:
                    violations.append('Temporary file-count limit exceeded');conn.interrupt()
                value=dict(stage='building',updated=now(),seconds=time.monotonic()-started,
                    source_scan_percent=100*counts['source_rows_processed']/metadata.metadata.num_rows,
                    source_rows=metadata.metadata.num_rows,**counts,
                    temporary_files=len(files),temporary_bytes=sum(p.stat().st_size for p in files if p.exists()),
                    output_bytes=partial.stat().st_size if partial.exists() else 0)
                write_json(status,value);print(json.dumps(value),flush=True)
        thread=threading.Thread(target=monitor,daemon=True);thread.start()
        try:
            # One sorted output file. No per-protein objects or partition writers.
            query='COPY (SELECT packed_location FROM locations ORDER BY packed_location) TO '+sql_string(partial)+' (FORMAT PARQUET, COMPRESSION '+sql_string(cfg['compression'])+', ROW_GROUP_SIZE '+str(int(cfg['row_group_size']))+')'
            print(json.dumps(dict(stage='started',source_rows=metadata.metadata.num_rows,
                                 output=str(output),configuration=cfg)),flush=True)
            conn.execute(query)
            if violations:raise RuntimeError(violations[0])
        finally:
            stop.set();thread.join();conn.close()
        if counts['source_rows_processed']!=metadata.metadata.num_rows or counts['source_groups_processed']!=metadata.num_row_groups:
            raise ValueError('Source scan is incomplete')
        checked=validate(partial,counts['index_pairs_generated'])
        if identity(source)!=source_id:raise ValueError('Source changed during indexing')
        with partial.open('rb') as f:os.fsync(f.fileno())
        partial.replace(output)
        result=dict(schema=SCHEMA,status='complete',source=source_id,index=identity(output),
            **checked,source_rows=metadata.metadata.num_rows,block_bits=bits,completed=now(),seconds=time.monotonic()-started,peak_temporary_files=peak[0],
            configuration=cfg,code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        write_json(receipt,result);write_json(status,result)
        return result


class GlobalIndex:
    """Binary-search sorted row-group ranges, then read each needed group once."""
    def __init__(self,index,metadata):
        self.path=Path(index).resolve()
        receipt=Path(str(self.path)+'.complete.json')
        if not receipt.exists():raise Unresolved('MGnify_global_index_not_ready')
        self.receipt=json.loads(receipt.read_text())
        if self.receipt['schema']!=SCHEMA or self.receipt['status']!='complete':raise ValueError('Invalid global-index receipt')
        if identity(metadata)!=self.receipt['source']:raise ValueError('Global index belongs to different metadata')
        if identity(self.path)!=self.receipt['index']:raise ValueError('Global index file changed')
        self.parquet=pq.ParquetFile(self.path);self.starts=[];self.ends=[]
        self.metadata=pq.ParquetFile(metadata);self.source_starts=[];position=0
        for g in range(self.metadata.num_row_groups):
            self.source_starts.append(position);position+=self.metadata.metadata.row_group(g).num_rows
        for g in range(self.parquet.num_row_groups):
            s=self.parquet.metadata.row_group(g).column(0).statistics
            self.starts.append(s.min);self.ends.append(s.max)

    def lookup(self,protein_ids):
        wanted=set(map(int,protein_ids));tasks={};result={p:[] for p in wanted}
        bits=self.receipt['block_bits'];block_mask=(1 << bits)-1
        for p in wanted:
            if p<0 or p >= (1 << (64-bits)):continue
            low=p << bits;high=low+block_mask
            first=bisect.bisect_left(self.ends,low);last=bisect.bisect_right(self.starts,high)
            for g in range(first,last):tasks.setdefault(g,set()).add(p)
        rows_read=0;source_tasks={}
        for g,ids in sorted(tasks.items()):
            table=self.parquet.read_row_group(g);rows_read+=len(table)
            proteins=pc.shift_right(table['packed_location'],pa.scalar(bits,type=pa.uint64()))
            mask=pc.is_in(proteins,value_set=pa.array(sorted(ids),type=pa.uint64()))
            for packed in table.filter(mask)['packed_location'].to_pylist():
                source_tasks.setdefault(packed & block_mask,set()).add(packed >> bits)
        for g,ids in sorted(source_tasks.items()):
            if g>=self.metadata.num_row_groups:raise ValueError('Index references an absent source block')
            table=self.metadata.read_row_group(g,columns=COLUMNS)
            mask=pc.is_in(table['protein_id'],value_set=pa.array(sorted(ids),type=table['protein_id'].type))
            offsets=pc.indices_nonzero(mask).to_pylist();matched=set()
            for offset,row in zip(offsets,table.filter(mask).to_pylist()):
                matched.add(row['protein_id']);row['source_row']=self.source_starts[g]+offset
                result[row['protein_id']].append(row)
            if matched!=ids:raise ValueError('Index protein/block relationship does not match source')
        return result,dict(requested_proteins=len(wanted),index_row_groups_read=len(tasks),
                           index_row_groups_total=self.parquet.num_row_groups,index_rows_decoded=rows_read,
                           metadata_row_groups_read=len(source_tasks),metadata_row_groups_total=self.metadata.num_row_groups)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();print(json.dumps(build(json.loads(args.config.read_text())),indent=2))

if __name__=='__main__':main()
