#!/usr/bin/env python3
"""Build and batch-query normalized MGnify protein links and scaffold routes."""
if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
import argparse
import bisect
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import threading
import time

import duckdb
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scripts.deepclust.common.nucleotide_common import now,write_json,Unresolved
from scripts.deepclust.providers.mgnify.mgnify_global_index import identity,sql_string

TABLES={'links':['protein_id','contig_id'],
        'scaffolds':['contig_id','contig_name','contig_length','assembly_accession','pipeline_version']}
SCHEMA='mgnify_normalized_scaffold_routes_v2'


def file_sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda:handle.read(2**20),b''):h.update(block)
    return h.hexdigest()


def equality(a,b):
    return pc.or_(pc.fill_null(pc.equal(a,b),False),pc.and_(pc.is_null(a),pc.is_null(b)))


def distinct_batch(table,previous):
    """Remove adjacent duplicate numeric links, including stream boundaries."""
    if not len(table):return table,previous
    same=pa.array([True]*(len(table)-1))
    for col in table.column_names:
        same=pc.and_(same,equality(table[col].slice(1),table[col].slice(0,len(table)-1)))
    first=table.slice(0,1).to_pylist()[0];last=table.slice(len(table)-1,1).to_pylist()[0]
    keep=pa.chunked_array([pa.array([previous!=first]),pc.invert(same).combine_chunks() if isinstance(same,pa.ChunkedArray) else pc.invert(same)])
    return table.filter(keep),last


class ScaffoldChooser:
    """Choose the most frequent complete description; retain every conflict in JSONL."""
    def __init__(self,log):
        self.pending=None;self.log=log;self.conflicts=0;self.invalid_attributes=0;self.attribute_counts={}

    def feed(self,table=None,final=False):
        columns=TABLES['scaffolds']
        if table is None:
            counts=self.pending;self.pending=None
        else:
            counts=table.group_by(columns,use_threads=False).aggregate([('contig_id','count')])
            counts=counts.rename_columns(columns+['votes'])
            if self.pending is not None:
                key=self.pending['contig_id'][0].as_py()
                same=pc.equal(counts['contig_id'],key)
                boundary=pa.concat_tables([self.pending,counts.filter(same)])
                boundary=boundary.group_by(columns,use_threads=False).aggregate([('votes','sum')]).rename_columns(columns+['votes'])
                counts=pa.concat_tables([boundary,counts.filter(pc.invert(same))]);self.pending=None
        if counts is None or not len(counts):return None
        order=[('contig_id','ascending'),('votes','descending')]+[(c,'ascending') for c in columns[1:]]
        counts=counts.sort_by(order)
        if not final:
            last=counts['contig_id'][-1].as_py();mask=pc.equal(counts['contig_id'],last)
            self.pending=counts.filter(mask);counts=counts.filter(pc.invert(mask))
        if not len(counts):return None
        adjacent=pc.equal(counts['contig_id'].slice(1),counts['contig_id'].slice(0,len(counts)-1))
        conflict_ids=pc.unique(pc.filter(counts['contig_id'].slice(1),adjacent))
        if len(conflict_ids):
            variants=counts.filter(pc.is_in(counts['contig_id'],value_set=conflict_ids)).to_pylist()
            grouped={}
            for row in variants:grouped.setdefault(row['contig_id'],[]).append(row)
            for key,rows in grouped.items():
                self.log.write(json.dumps(dict(kind='conflicting_descriptions',contig_id=key,policy='most_frequent_then_lexical_first',
                    selected={c:rows[0][c] for c in columns},alternatives=rows))+'\n')
                self.conflicts+=1
        keep=pa.chunked_array([pa.array([True]),pc.invert(adjacent).combine_chunks()])
        selected=counts.filter(keep).select(columns)
        checks={
            'missing_contig_name':pc.fill_null(pc.equal(pc.utf8_trim_whitespace(selected['contig_name']),''),True),
            'missing_assembly_accession':pc.fill_null(pc.equal(pc.utf8_trim_whitespace(selected['assembly_accession']),''),True),
            'missing_or_nonpositive_length':pc.fill_null(pc.less_equal(selected['contig_length'],0),True),
            'missing_or_invalid_pipeline_version':pc.fill_null(pc.invert(pc.is_finite(selected['pipeline_version'])),True)}
        bad=pa.array([False]*len(selected))
        for reason,mask in checks.items():
            self.attribute_counts[reason]=self.attribute_counts.get(reason,0)+pc.sum(pc.cast(mask,pa.int64())).as_py()
            bad=pc.or_(bad,mask)
        for pos in pc.indices_nonzero(bad).to_pylist():
            row=selected.slice(pos,1).to_pylist()[0]
            self.log.write(json.dumps(dict(kind='invalid_attributes',contig_id=row['contig_id'],
                selected=row,reasons=[reason for reason,mask in checks.items() if mask[pos].as_py()]))+'\n')
            self.invalid_attributes+=1
        self.log.flush()
        return selected


def build(cfg):
    source=Path(cfg['metadata_file']).resolve();root=Path(cfg['index']).resolve();temp=Path(cfg['temporary_directory']).resolve()
    if source==root or root.is_file():raise ValueError('Index must be a dedicated directory')
    if not 4<=cfg['max_files']<1000 or cfg['threads']<1 or cfg['progress_seconds']<=0:raise ValueError('Invalid limits')
    if cfg['conflict_policy']!='most_frequent_then_lexical_first':raise ValueError('Unsupported explicit conflict policy')
    if cfg['build_order']!=['scaffolds','links']:raise ValueError('Build unique scaffolds before links')
    source_id=identity(source);metadata=pq.ParquetFile(source)
    groups=cfg.get('source_row_groups');full=groups is None
    groups=list(range(metadata.num_row_groups)) if full else sorted(set(groups))
    if not groups or groups[0]<0 or groups[-1]>=metadata.num_row_groups:raise ValueError('Invalid source groups')
    rows=sum(metadata.metadata.row_group(g).num_rows for g in groups)
    root.mkdir(parents=True,exist_ok=True);temp.mkdir(parents=True,exist_ok=True)
    receipt=root/'complete.json';settings=dict(schema=SCHEMA,source=source_id,configuration=cfg)
    code_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    with (root/'build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if receipt.exists():
            saved=json.loads(receipt.read_text())
            if saved['schema']!=SCHEMA or saved['source']!=source_id or saved['configuration']!=cfg:raise ValueError('Different completed request')
            for name in TABLES:
                if identity(root/(name+'.parquet'))!=saved['tables'][name]:raise ValueError('Index changed')
            return saved
        request=root/'request.json'
        if request.exists() and json.loads(request.read_text())!=settings:raise ValueError('Different build request')
        write_json(request,settings)
        if shutil.disk_usage(root).free<cfg['minimum_free_bytes']:raise ValueError('Insufficient free-space reserve')
        started=time.monotonic();results={};peaks=dict(temporary_bytes=0,temporary_files=0,combined_bytes=0)
        for name in cfg['build_order']:
            columns=TABLES[name]
            final=root/(name+'.parquet');part=root/(name+'.parquet.partial');stage_receipt=root/(name+'.complete.json')
            if stage_receipt.exists():
                saved=json.loads(stage_receipt.read_text())
                if saved['source']!=source_id or saved['configuration']!=cfg or saved['index']!=identity(final):raise ValueError('Stage receipt mismatch')
                results[name]=saved;continue
            if part.exists():part.unlink()  # Owned unpublished output only, under lock.
            conn=duckdb.connect()
            for k,v in [('memory_limit',cfg['memory_limit']),('temp_directory',str(temp)),('max_temp_directory_size',cfg['max_temp_directory_size'])]:conn.execute('SET '+k+'='+sql_string(v))
            conn.execute('SET threads='+str(cfg['threads']));conn.execute('SET preserve_insertion_order=false');conn.execute('SET enable_progress_bar=false')
            counts=dict(source_rows_processed=0,source_groups_processed=0,sorted_rows_processed=0,output_rows=0)
            def batches():
                for g in groups:
                    table=metadata.read_row_group(g,columns=columns,use_threads=False)
                    for key in ('protein_id','contig_id'):
                        if key in columns and (table[key].null_count or pc.min(table[key]).as_py()<0):raise ValueError('Invalid source '+key)
                    counts['source_rows_processed']+=len(table);counts['source_groups_processed']+=1
                    yield from table.to_batches()
            schema=pa.schema([metadata.schema_arrow.field(c) for c in columns])
            conn.register('source_rows',pa.RecordBatchReader.from_batches(schema,batches()))
            stop=threading.Event();violations=[]
            def monitor():
                while not stop.wait(cfg['progress_seconds']):
                    sizes=[]
                    for f in temp.rglob('*'):
                        try:
                            if f.is_file():sizes.append(f.stat().st_size)
                        except FileNotFoundError:pass
                    retained=sum(p.stat().st_size for p in root.iterdir() if p.is_file())
                    peaks['temporary_files']=max(peaks['temporary_files'],len(sizes));peaks['temporary_bytes']=max(peaks['temporary_bytes'],sum(sizes));peaks['combined_bytes']=max(peaks['combined_bytes'],sum(sizes)+retained)
                    if len(sizes)>cfg['max_files'] or retained>cfg['maximum_output_bytes'] or retained+sum(sizes)>cfg['maximum_working_bytes'] or shutil.disk_usage(root).free<cfg['minimum_free_bytes']:
                        violations.append('Storage/file-count limit');conn.interrupt()
                    value=dict(stage=name,updated=now(),seconds=time.monotonic()-started,source_rows=rows,
                               source_scan_percent=100*counts['source_rows_processed']/rows,**counts,
                               temporary_files=len(sizes),temporary_bytes=sum(sizes),output_bytes=retained,peaks=peaks)
                    write_json(root/'status.json',value);print(json.dumps(value),flush=True)
            thread=threading.Thread(target=monitor,daemon=True);thread.start()
            try:
                order='protein_id,contig_id' if name=='links' else 'contig_id'
                stream=conn.execute('SELECT '+','.join(columns)+' FROM source_rows ORDER BY '+order).fetch_record_batch(cfg['stream_batch_size'])
                previous=None
                conflict_path=root/'scaffold_attribute_problems.jsonl'
                with pq.ParquetWriter(part,schema,compression=cfg['compression'],use_dictionary=False,
                        column_encoding=cfg['column_encoding'][name]) as writer, (conflict_path.open('w') if name=='scaffolds' else open(os.devnull,'w')) as conflict_log:
                    chooser=ScaffoldChooser(conflict_log) if name=='scaffolds' else None
                    for batch in stream:
                        if violations:raise RuntimeError(violations[0])
                        table=pa.Table.from_batches([batch]);counts['sorted_rows_processed']+=len(table)
                        if chooser:table=chooser.feed(table)
                        else:table,previous=distinct_batch(table,previous)
                        if table is not None:
                            counts['output_rows']+=len(table)
                            if len(table):writer.write_table(table,row_group_size=cfg['row_group_size'])
                    if chooser:
                        table=chooser.feed(final=True)
                        if table is not None:
                            counts['output_rows']+=len(table)
                            if len(table):writer.write_table(table,row_group_size=cfg['row_group_size'])
            finally:
                stop.set();thread.join();conn.close()
            if counts['source_rows_processed']!=rows or counts['sorted_rows_processed']!=rows:raise ValueError('Incomplete source/sorted stream')
            p=pq.ParquetFile(part)
            if p.metadata.num_rows!=counts['output_rows'] or p.schema_arrow.names!=columns:raise ValueError('Output conservation/schema failed')
            previous=None
            for g in range(p.num_row_groups):
                stats=p.metadata.row_group(g).column(0).statistics
                if not stats or not stats.has_min_max or stats.null_count:raise ValueError('Invalid key ranges')
                if previous is not None and (stats.min<previous or (name=='scaffolds' and stats.min==previous)):raise ValueError('Unsorted/nonunique keys')
                previous=stats.max
            if identity(source)!=source_id:raise ValueError('Source changed')
            if sum(p.stat().st_size for p in root.glob('*.parquet*') if p.is_file())>cfg['maximum_output_bytes']:raise ValueError('Final output too large')
            with part.open('rb') as handle:os.fsync(handle.fileno())
            part.replace(final)
            result=dict(source=source_id,configuration=cfg,index=identity(final),source_rows=rows,rows=counts['output_rows'],input_rows_collapsed=rows-counts['output_rows'],row_groups=p.num_row_groups,completed=now())
            if name=='scaffolds':
                result.update(conflicts=chooser.conflicts,invalid_attributes=chooser.invalid_attributes,
                    attribute_counts=chooser.attribute_counts,conflict_log=str(conflict_path),
                    conflict_log_sha256=file_sha(conflict_path))
            write_json(stage_receipt,result);results[name]=result
        result=dict(schema=SCHEMA,status='complete',scope='full_release' if full else 'pilot',source=source_id,
                    tables={name:r['index'] for name,r in results.items()},counts={name:r['rows'] for name,r in results.items()},
                    source_rows=rows,configuration=cfg,seconds=time.monotonic()-started,peaks=peaks,completed=now(),code_sha256=code_sha,
                    scaffold_conflicts=results['scaffolds']['conflicts'],
                    scaffold_attribute_problems=results['scaffolds']['invalid_attributes'],
                    attribute_counts=results['scaffolds']['attribute_counts'],conflict_policy='most_frequent_then_lexical_first')
        write_json(receipt,result);write_json(root/'status.json',result);return result


class SortedTable:
    def __init__(self,path,key):
        self.parquet=pq.ParquetFile(path);self.key=key;self.starts=[];self.ends=[]
        for g in range(self.parquet.num_row_groups):
            s=self.parquet.metadata.row_group(g).column(0).statistics;self.starts.append(s.min);self.ends.append(s.max)

    def lookup(self,ids):
        wanted=set(map(int,ids));tasks={};result={p:[] for p in wanted}
        for p in wanted:
            if p<0:continue
            for g in range(bisect.bisect_left(self.ends,p),bisect.bisect_right(self.starts,p)):tasks.setdefault(g,set()).add(p)
        rows=0
        for g,values in sorted(tasks.items()):
            table=self.parquet.read_row_group(g);rows+=len(table)
            mask=pc.is_in(table[self.key],value_set=pa.array(sorted(values),type=table[self.key].type))
            for row in table.filter(mask).to_pylist():result[row[self.key]].append(row)
        return result,dict(blocks=len(tasks),rows_decoded=rows)


class ScaffoldIndex:
    def __init__(self,index,allow_pilot=False):
        self.path=Path(index).resolve();receipt=self.path/'complete.json'
        if not receipt.exists():raise Unresolved('MGnify_scaffold_index_not_ready')
        self.receipt=json.loads(receipt.read_text())
        if self.receipt['schema'] not in (SCHEMA,'mgnify_first_scaffold_routes_v1') or self.receipt['status']!='complete':raise ValueError('Invalid index receipt')
        if self.receipt['scope']!='full_release' and not allow_pilot:raise ValueError('Pilot index is not full release')
        for name in TABLES:
            path=self.path/(name+'.parquet')
            if identity(path)!=self.receipt['tables'][name]:raise ValueError('Index changed')
            if pq.ParquetFile(path).schema_arrow.names!=TABLES[name]:raise ValueError('Index schema changed')
        self.links=SortedTable(self.path/'links.parquet','protein_id')
        self.scaffolds=SortedTable(self.path/'scaffolds.parquet','contig_id')

    def lookup(self,protein_ids):
        links,a=self.links.lookup(protein_ids)
        ids={r['contig_id'] for rows in links.values() for r in rows}
        scaffolds,b=self.scaffolds.lookup(ids);result={p:[] for p in links}
        for protein,rows in links.items():
            seen=set()
            for row in rows:
                if row['contig_id'] in seen:continue
                seen.add(row['contig_id'])
                matches=scaffolds[row['contig_id']]
                if len(matches)!=1:raise ValueError('Missing or ambiguous scaffold foreign key')
                result[protein].append(dict(protein_id=protein,**matches[0]))
        return result,dict(requested_proteins=len(links),link_blocks_read=a['blocks'],scaffold_blocks_read=b['blocks'],
            index_rows_decoded=a['rows_decoded']+b['rows_decoded'],source_metadata_blocks_read=0)

    def scaffold_plan(self,protein_ids):
        found,stats=self.lookup(protein_ids);routes={};missing=[]
        for protein,rows in found.items():
            if not rows:missing.append(dict(protein_id=protein,reason='not_present_in_pinned_release'))
            for row in rows:
                if not row['contig_name'] or not row['assembly_accession'] or row['pipeline_version'] is None or not math.isfinite(row['pipeline_version']) or not row['contig_length'] or row['contig_length']<1:
                    missing.append(dict(protein_id=protein,reason='incomplete_scaffold_route',metadata=row));continue
                key=(row['assembly_accession'],row['pipeline_version'])
                scaffolds=routes.setdefault(key,{})
                contig=scaffolds.setdefault(row['contig_name'],dict(contig_id=row['contig_id'],contig_name=row['contig_name'],contig_length=row['contig_length'],protein_ids=set()))
                if contig['contig_length']!=row['contig_length']:raise ValueError('Conflicting scaffold lengths within assembly/pipeline')
                contig['protein_ids'].add(protein)
        groups=[]
        for (assembly,version),scaffolds in sorted(routes.items()):
            groups.append(dict(assembly_accession=assembly,pipeline_version=version,scaffolds=[{**r,'protein_ids':sorted(r['protein_ids'])} for _,r in sorted(scaffolds.items())]))
        return dict(groups=groups,unresolved=missing,lookup_stats=stats,unique_scaffold_requests=sum(len(g['scaffolds']) for g in groups))


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.config.read_text())
    try:print(json.dumps(build(cfg),indent=2))
    except Exception as exc:
        write_json(Path(cfg['index'])/'status.json',dict(stage='failed',updated=now(),error=str(exc)));raise


if __name__=='__main__':main()
