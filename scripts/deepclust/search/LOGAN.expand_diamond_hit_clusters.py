#!/usr/bin/env python3
"""Expand representative DIAMOND or HMMER hits, preserving fields and complete member sequences."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import bisect
import collections
import contextlib
import gzip
import csv
import datetime
import hashlib
import json
import os
import sys
from pathlib import Path
import time

import duckdb
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

COLUMNS = 'qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore'.split()
HMMSEARCH_COLUMNS = ('target target_accession model model_accession sequence_evalue sequence_score '
                     'sequence_bias best_domain_independent_evalue best_domain_score best_domain_bias '
                     'expected_domains regions clusters overlaps envelopes domains reported_domains '
                     'included_domains description').split()


def report(message):
    print(datetime.datetime.now().astimezone().isoformat(), message, flush=True,file=sys.stderr)


def fingerprint(path):
    stat = path.stat()
    return dict(path=str(path.resolve()), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def file_sha256(path):
    digest=hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda:handle.read(1024*1024),b''):digest.update(chunk)
    return digest.hexdigest()


def expand(hits, sequences, index, output, index_database=None,threads=None,memory_limit=None,hits_manifest=None,hits_format=None,fasta_output=None,stream_fasta=False,plan_tasks=None,plan_file=None,plan_task=None,plan_balance='clusters',reuse_stream_receipt=False):
    started = time.monotonic()
    hits_format=hits_format or default_value(__file__,'hits_format')
    if stream_fasta and fasta_output:raise ValueError('Choose stdout streaming or a FASTA output, not both')
    receipt = Path(str(output) + '.json')
    partial = Path(str(output) + '.partial')
    fasta_partial = Path(str(fasta_output)+'.partial') if fasta_output else None
    if reuse_stream_receipt and not stream_fasta:raise ValueError('Receipt reuse requires FASTA streaming')
    paths=[output,partial]+([] if reuse_stream_receipt else [receipt])+([fasta_output,fasta_partial] if fasta_output else [])
    if any(p.exists() for p in paths):
        raise FileExistsError('Output, partial output, or receipt already exists')
    if hits_format not in ('diamond','hmmer','hmmsearch'):raise ValueError('Unsupported hit format')
    if hits_format in ('hmmer','hmmsearch') and hits_manifest:raise ValueError('HMMER input does not use a DIAMOND manifest')
    columns=list(COLUMNS)
    if hits_manifest is not None:
        columns=json.loads(Path(hits_manifest).read_text())['columns']
        if not isinstance(columns,list) or columns[:len(COLUMNS)]!=COLUMNS or len(set(columns))!=len(columns):
            raise ValueError('Hit manifest must preserve the standard BLAST column prefix without duplicates')
    plan=None;selected_targets=None
    if plan_file:
        plan=json.loads(plan_file.read_text())
        if plan['status']!='planned' or plan['sequences']!=fingerprint(sequences) or plan['index']!=fingerprint(index) or plan['hits_sha256']!=file_sha256(hits):
            raise ValueError('Cluster plan does not match source inputs')
        if not plan_task or not 1<=plan_task<=len(plan['tasks']):raise ValueError('Invalid cluster plan task')
        selected_targets=set(plan['tasks'][plan_task-1])
    rows = []
    by_cluster = collections.defaultdict(list)
    with hits.open(newline='') as handle:
        reader=csv.reader(handle,delimiter='\t') if hits_format!='hmmsearch' else None
        if hits_format=='hmmer':
            columns=next(reader)
            if len(columns)!=len(set(columns)) or not {'target','model_accession','sequence_evalue','sequence_score'}.issubset(columns):
                raise ValueError('Require merged HMMER hits.tsv header')
        elif hits_format=='hmmsearch':
            columns=list(HMMSEARCH_COLUMNS)
            def raw_rows():
                for line in handle:
                    if not line.strip() or line.startswith('#'):continue
                    if not line.endswith('\n'):raise ValueError('Incomplete HMMER output row')
                    row=line.rstrip('\n').split(maxsplit=18)
                    if len(row)==18:row.append('')
                    yield row
            reader=raw_rows()
        target_column=columns.index('target') if hits_format in ('hmmer','hmmsearch') else 1
        for number, row in enumerate(reader, 1):
            if len(row) != len(columns):
                raise ValueError('Expected %s declared hit columns at row %s' % (len(columns),number))
            if selected_targets is not None and row[target_column] not in selected_targets:continue
            rows.append(row)
            by_cluster[row[target_column]].append(row)
    if not rows:
        if plan_file or plan_tasks is not None:
            raise ValueError('Cannot create or run a cluster plan without representative hits')
        output.parent.mkdir(parents=True, exist_ok=True)
        output_sha256 = None
        if not stream_fasta:
            with (gzip.open(partial,'xt',compresslevel=1,newline='') if output.suffix=='.gz' else partial.open('x',newline='')) as handle:
                csv.writer(handle,delimiter='\t',lineterminator='\n').writerow(columns+['cluster_id','member_id','member_sequence'])
            output_sha256=hashlib.sha256(partial.read_bytes()).hexdigest();partial.replace(output)
        fasta_info=None
        if fasta_output:
            fasta_output.parent.mkdir(parents=True,exist_ok=True)
            with (gzip.open(fasta_partial,'xt',compresslevel=1) if fasta_output.suffix=='.gz' else fasta_partial.open('x')):
                pass
            digest_fasta=hashlib.sha256(fasta_partial.read_bytes()).hexdigest();fasta_partial.replace(fasta_output)
            fasta_info=dict(path=str(fasta_output),records=0,bytes=fasta_output.stat().st_size,sha256=digest_fasta)
        result=dict(status='complete',hits_format=hits_format,hits=fingerprint(hits),
                    hits_manifest=fingerprint(Path(hits_manifest)) if hits_manifest is not None else None,
                    hits_sha256=hashlib.sha256(hits.read_bytes()).hexdigest(),hit_columns=columns,
                    sequences=fingerprint(sequences),index=fingerprint(index),
                    index_database=fingerprint(index_database) if index_database else None,
                    hit_rows=0,distinct_hits=0,clusters=0,indexed_clusters=0,unindexed_clusters=0,
                    verified_singletons=0,cluster_members=0,unique_proteins=0,output_rows=0,
                    cluster_sizes={},output_sha256=output_sha256,fasta=fasta_info,
                    streamed_fasta=stream_fasta,streamed_records=0 if stream_fasta else None,
                    elapsed_seconds=time.monotonic()-started)
        receipt.write_text(json.dumps(result,indent=2)+'\n')
        report('COMPLETE no representative hits; empty expansion')
        return result
    targets = sorted(by_cluster)
    report('INPUT %s hit rows; %s distinct representative IDs' % (len(rows), len(targets)))
    if plan_file:
        targets=plan['tasks'][plan_task-1];selected_targets=set(targets)
        by_cluster={k:by_cluster[k] for k in targets};rows=[r for k in targets for r in by_cluster[k]]
        expected={k:v for k,v in plan['expected'].items() if k in selected_targets}
        indexed_groups={k:set(v) for k,v in plan['indexed_groups'].items() if k in selected_targets}
        candidates=[(g,[k for k in ks if k in selected_targets]) for g,ks in plan['candidates']]
        candidates=[(g,ks) for g,ks in candidates if ks]
        del plan
        parquet=pq.ParquetFile(sequences,pre_buffer=False)
    else:
        # This input searches representatives: the target ID is the cluster key.
        # Confirm every key in f2 below, including keys absent from the cluster index.
        con = duckdb.connect(str(index_database), read_only=True) if index_database else duckdb.connect()
        con.execute('SET threads = ?', [threads if threads is not None else default_value(__file__,'threads')])
        con.execute('SET memory_limit = ?', [memory_limit if memory_limit is not None else default_value(__file__,'memory_limit')])
        # Register all cluster IDs in one Arrow batch: per-row inserts are too
        # slow for large representative-hit sets and do not add information.
        con.register('requested',pa.table({'cluster_id':pa.array(targets,type=pa.string())}))
        if index_database:
            indexed = con.execute('SELECT i.CLUSTER, i.NMEMBER, i.RowGroup FROM clust_idx i '
                                  'JOIN requested r ON i.CLUSTER=r.cluster_id').fetchall()
        else:
            indexed = con.execute('SELECT i.CLUSTER, i.NMEMBER, i.RowGroup FROM read_parquet(?) i '
                                  'JOIN requested r ON i.CLUSTER=r.cluster_id', [str(index)]).fetchall()
        expected = {}
        indexed_groups = {}
        for key, size, groups in indexed:
            if key in expected:
                raise ValueError('Duplicate cluster index key: ' + key)
            expected[key] = int(size)
            indexed_groups[key] = {int(x) for x in groups.split(',')}
        con.close()
        report('INDEX %s clusters found; checking %s other IDs in sequence Parquet' %
               (len(expected), len(targets) - len(expected)))
        parquet = pq.ParquetFile(sequences,pre_buffer=False)
        candidates = []
        located = set()
        # Sorted cluster statistics allow pruning without scanning the 1.7 TB sequence file.
        for group in range(parquet.num_row_groups):
            stat = parquet.metadata.row_group(group).column(parquet.schema_arrow.get_field_index('f2')).statistics
            if stat is None or not stat.has_min_max:
                raise ValueError('Missing f2 row-group bounds; refusing an unbounded full scan')
            lo, hi = stat.min, stat.max
            if isinstance(lo, bytes):
                lo, hi = lo.decode(), hi.decode()
            first = bisect.bisect_left(targets, lo)
            last = bisect.bisect_right(targets, hi)
            selected = targets[first:last]
            if selected:
                candidates.append((group, selected))
                located.update(selected)
        missing_bounds = set(targets) - located
        if missing_bounds:
            raise ValueError('Hit IDs outside sequence cluster bounds: ' + repr(sorted(missing_bounds)))

    if plan_tasks is not None:
        if plan_file or not 1<=plan_tasks<=len(targets):raise ValueError('Invalid plan task count')
        if plan_balance=='clusters':
            tasks=[targets[i*len(targets)//plan_tasks:(i+1)*len(targets)//plan_tasks] for i in range(plan_tasks)]
        elif plan_balance=='members':
            prefix=[0]
            for key in targets:prefix.append(prefix[-1]+expected.get(key,1))
            boundaries=[0]
            for i in range(1,plan_tasks):
                boundary=bisect.bisect_left(prefix,prefix[-1]*i/plan_tasks)
                boundaries.append(min(len(targets)-(plan_tasks-i),max(boundaries[-1]+1,boundary)))
            boundaries.append(len(targets));tasks=[targets[a:b] for a,b in zip(boundaries,boundaries[1:])]
        else:raise ValueError('Unsupported cluster-plan balance')
        result=dict(status='planned',sequences=fingerprint(sequences),index=fingerprint(index),
            hits_sha256=file_sha256(hits),hits_format=hits_format,
            targets=targets,tasks=tasks,expected=expected,indexed_groups={k:sorted(v) for k,v in indexed_groups.items()},candidates=candidates,
            balance=plan_balance,task_estimated_member_rows=[sum(expected.get(k,1) for k in task) for task in tasks],unindexed_weight_policy='One estimated member for scheduling only; actual membership is checked during streaming')
        receipt.parent.mkdir(parents=True,exist_ok=True);receipt.write_text(json.dumps(result)+'\n')
        report('PLANNED %s clusters across %s tasks; %s candidate row groups'%(len(targets),plan_tasks,len(candidates)))
        return result
    report('EXTRACT %s candidate row groups; reading protein IDs, sequences, and cluster IDs' % len(candidates))
    counts = collections.Counter()
    unique_proteins = set()
    groups_seen = collections.defaultdict(set)
    output_rows = 0
    output.parent.mkdir(parents=True, exist_ok=True)
    last_report = time.monotonic()
    fasta_records=0
    with contextlib.ExitStack() as stack:
        handle=None if stream_fasta else stack.enter_context(gzip.open(partial,'xt',compresslevel=1,newline='') if output.suffix=='.gz' else partial.open('x',newline=''))
        fasta=sys.stdout if stream_fasta else None
        if fasta_output:
            fasta_output.parent.mkdir(parents=True,exist_ok=True)
            fasta=stack.enter_context(gzip.open(fasta_partial,'xt',compresslevel=1) if fasta_output.suffix=='.gz' else fasta_partial.open('x'))
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n') if handle else None
        if writer:writer.writerow(columns + ['cluster_id', 'member_id', 'member_sequence'])
        for position, (group, selected) in enumerate(candidates, 1):
            table = parquet.read_row_group(group, columns=['f0', 'f1', 'f2'], use_threads=False)
            table = table.filter(pc.is_in(table['f2'], value_set=pa.array(selected)))
            for batch in table.to_batches(max_chunksize=16384):
                values = batch.to_pydict()
                for member, sequence, cluster in zip(values['f0'], values['f1'], values['f2']):
                    if member is None or sequence is None or cluster is None:
                        raise ValueError('Null member ID, sequence, or cluster ID')
                    if fasta is not None:
                        fasta.write('>'+member+' cluster_id='+cluster+'\n'+sequence+'\n');fasta_records+=1
                    counts[cluster] += 1
                    unique_proteins.add(member)
                    groups_seen[cluster].add(group)
                    for row in by_cluster[cluster]:
                        if writer:writer.writerow(row + [cluster, member, sequence])
                        output_rows += 1
            if time.monotonic() - last_report >= 30:
                report('PROGRESS %s/%s row groups; %s members; %s output rows' %
                       (position, len(candidates), sum(counts.values()), output_rows))
                last_report = time.monotonic()
        if handle:
            handle.flush();os.fsync(handle.fileno())
        if stream_fasta:sys.stdout.flush()
    missing = set(targets) - set(counts)
    if missing:
        raise ValueError('Representative IDs not found as cluster keys: ' + repr(sorted(missing)))
    for cluster, count in counts.items():
        if cluster in expected:
            if count != expected[cluster]:
                raise ValueError('NMEMBER mismatch for %s: %s != %s' % (cluster, count, expected[cluster]))
            if not groups_seen[cluster].issubset(indexed_groups[cluster]):
                raise ValueError('Cluster row groups disagree with index for ' + cluster)
    if output_rows != sum(len(by_cluster[k]) * n for k, n in counts.items()):
        raise ValueError('Expanded output count mismatch')
    output_sha256=None
    if not stream_fasta:
        digest = hashlib.sha256()
        with partial.open('rb') as handle:
            for block in iter(lambda: handle.read(8 * 2**20), b''):digest.update(block)
        partial.replace(output);output_sha256=digest.hexdigest()
    elif fasta_records!=sum(counts.values()):raise ValueError('Streamed FASTA count mismatch')
    fasta_info=None
    if fasta_output:
        if fasta_records!=sum(counts.values()):raise ValueError('FASTA count mismatch')
        digest_fasta=hashlib.sha256()
        with fasta_partial.open('rb') as handle:
            for block in iter(lambda:handle.read(8*2**20),b''):digest_fasta.update(block)
        fasta_partial.replace(fasta_output)
        fasta_info=dict(path=str(fasta_output),records=fasta_records,bytes=fasta_output.stat().st_size,sha256=digest_fasta.hexdigest(),policy='One original sequence per selected Parquet row, without multiplying by repeated search hits; cluster_id in description')
    result = dict(status='complete',plan_sha256=hashlib.sha256(plan_file.read_bytes()).hexdigest() if plan_file else None,plan_task=plan_task,hits_format=hits_format,fasta=fasta_info,streamed_fasta=stream_fasta,streamed_records=fasta_records if stream_fasta else None, hits=fingerprint(hits),hit_columns=columns,
                  hits_manifest=fingerprint(Path(hits_manifest)) if hits_manifest is not None else None,
                  hits_sha256=file_sha256(hits),
                  sequences=fingerprint(sequences), index=fingerprint(index),
                  index_database=fingerprint(index_database) if index_database else None,
                  duckdb_version=duckdb.__version__, pyarrow_version=pa.__version__,
                  hit_rows=len(rows), distinct_hits=len(targets), clusters=len(counts),
                  indexed_clusters=len(expected), unindexed_clusters=len(counts)-len(expected),
                  verified_singletons=sum(n == 1 for n in counts.values()),
                  cluster_members=sum(counts.values()), unique_proteins=len(unique_proteins), output_rows=output_rows,
                  output_sha256=output_sha256, elapsed_seconds=time.monotonic()-started,
                  cluster_sizes=dict(sorted(counts.items())))
    receipt.write_text(json.dumps(result, indent=2) + '\n')
    report('COMPLETE %s clusters; %s proteins retrieved from Parquet; %s expanded hit rows; %.1f seconds' %
           (len(counts), len(unique_proteins), output_rows, result['elapsed_seconds']))
    return result


if __name__ == '__main__':
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--hits', required=True, type=Path)
    parser.add_argument('--hits-format',choices=['diamond','hmmer','hmmsearch'],default=default_value(__file__,'hits_format'),help='hmmer reads labeled hits.tsv; hmmsearch reads raw --tblout, including concatenated shard tables')
    parser.add_argument('--prepare-plan-tasks',type=int,help='Write shared metadata-only extraction plan with this task count')
    parser.add_argument('--plan-balance',choices=['clusters','members'],default='clusters',help='Balance by cluster count or indexed member count while retaining source locality')
    parser.add_argument('--plan-file',type=Path,help='Reuse validated shared extraction plan')
    parser.add_argument('--plan-task',type=int,help='One-based task in shared extraction plan')
    parser.add_argument('--stream-fasta',action='store_true',help='Stream full member FASTA to stdout; write only completion JSON at --output.json')
    parser.add_argument('--reuse-stream-receipt',action='store_true',help='Allow replacement of this task\'s extraction receipt for repeated streams')
    parser.add_argument('--fasta-output',type=Path,help='Optional consolidated full-member FASTA; .gz enables gzip')
    parser.add_argument('--hits-manifest',type=Path,help='Explicit DIAMOND manifest declaring every input column, including appended coverage fields')
    parser.add_argument('--sequences', required=True, type=Path)
    parser.add_argument('--index', required=True, type=Path)
    parser.add_argument('--index-database', type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--threads',type=int,default=default_value(__file__,'threads'))
    parser.add_argument('--memory-limit',default=default_value(__file__,'memory_limit'))
    args = parser.parse_args()
    expand(args.hits, args.sequences, args.index, args.output, args.index_database,args.threads,args.memory_limit,args.hits_manifest,args.hits_format,args.fasta_output,args.stream_fasta,args.prepare_plan_tasks,args.plan_file,args.plan_task,args.plan_balance,args.reuse_stream_receipt)
