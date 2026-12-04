#!/usr/bin/env python3
"""Submit one DIAMOND job per existing BLAST volume, then validate and merge."""
import argparse
import collections
from concurrent.futures import ThreadPoolExecutor
import math
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import socket
import subprocess
import sys
import time

BLAST_COLUMNS = 'qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore'.split()
COVERAGE_COLUMNS = ['qlen', 'slen', 'qcovhsp', 'scovhsp']
COLUMNS = BLAST_COLUMNS + COVERAGE_COLUMNS


def now():
    return datetime.datetime.now().astimezone().isoformat()


def save(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def output_columns(settings):
    columns=list(settings.get('columns',BLAST_COLUMNS))
    if columns[:len(BLAST_COLUMNS)]!=BLAST_COLUMNS or len(set(columns))!=len(columns):
        raise ValueError('Output must preserve the standard twelve-column prefix without duplicates')
    for field in COVERAGE_COLUMNS:
        if field not in columns:columns.append(field)
    return columns


def validate_coverage(fields,columns):
    if len(fields)!=len(columns):raise RuntimeError('Malformed output row')
    if not all(field in columns for field in COVERAGE_COLUMNS):return None
    row=dict(zip(columns,fields));qlen=int(row['qlen']);slen=int(row['slen'])
    qstart,qend=int(row['qstart']),int(row['qend']);sstart,send=int(row['sstart']),int(row['send'])
    qcov,scov=float(row['qcovhsp']),float(row['scovhsp'])
    if qlen<1 or slen<1 or not (1<=min(qstart,qend)<=max(qstart,qend)<=qlen) or not (1<=min(sstart,send)<=max(sstart,send)<=slen):
        raise RuntimeError('Invalid full sequence length or alignment coordinates')
    if not all(math.isfinite(x) and 0<=x<=100 for x in (qcov,scov)):
        raise RuntimeError('Invalid coverage percentage')
    return qcov,scov,(min(qstart,qend)==1 and max(qstart,qend)==qlen),(min(sstart,send)==1 and max(sstart,send)==slen)


def coverage_summary(counts):
    total=sum(counts.values())
    if not total:return dict(count=0,min_percent=None,median_percent=None,max_percent=None)
    ranks=((total-1)//2,total//2);middle=[];offset=0
    for value,count in sorted(counts.items()):
        for rank in ranks:
            if offset<=rank<offset+count:middle.append(value)
        offset+=count
    return dict(count=total,min_percent=min(counts),median_percent=sum(middle)/2,max_percent=max(counts))


def search_command(run, manifest, volume, scratch):
    settings = manifest['search_settings']
    if not isinstance(settings.get('no_ranking'), bool):
        raise ValueError('search_settings.no_ranking must be explicitly true or false')
    command = [str(run / 'diamond-blast'), 'blastp', '--db', volume['prefix'],
               '--query', str(run / 'query.faa'), '--threads', str(manifest['threads']),
               '--' + settings['sensitivity'], '--evalue', str(settings['evalue']), '--max-target-seqs', str(settings['max_target_seqs']),
               '--max-hsps', str(settings['max_hsps']), '--block-size', str(settings['block_size']), '--index-chunks', str(settings['index_chunks']),
               '--dbsize', str(manifest.get('effective_database_letters', manifest['full_database_letters'])), '--tmpdir', str(scratch)]
    if settings['no_ranking']:
        command.append('--no-ranking')
    return command


def validate_run_receipt(run, manifest, receipt, index):
    if manifest.get('run_protocol') != 'uniform-v1':
        return
    if receipt.get('origin') != 'fresh_shard_search' or receipt.get('manifest_sha256') != hashlib.sha256((run/'manifest.json').read_bytes()).hexdigest():
        raise RuntimeError('Receipt is not from this fresh uniform run')
    if receipt.get('runner_sha256') != manifest['runner_sha256'] or receipt.get('diamond_sha256') != manifest['diamond_sha256']:
        raise RuntimeError('Worker code or executable differs from run manifest')
    command = receipt['command']
    scratch = Path(command[command.index('--tmpdir')+1])
    expected = search_command(run,manifest,manifest['volumes'][index],scratch)
    expected += ['--out',str(run/('shard_%02d'%index)/'hits.partial.tsv'),'--outfmt','6'] + manifest['columns']
    if command != expected:
        raise RuntimeError('Shard search settings differ from uniform run manifest')


def worker(run, task):
    manifest = json.loads((run / 'manifest.json').read_text())
    columns=manifest.get('columns',BLAST_COLUMNS)
    volume = manifest['volumes'][task - 1]
    work = run / ('shard_%02d' % (task - 1))
    work.mkdir(exist_ok=True)
    if (work / 'complete.json').exists():
        raise RuntimeError('Refusing to overwrite a completed shard')
    scratch = Path(manifest.get('scratch_root') or os.environ.get('TMPDIR', str(work))) / ('diamond_shard_%s' % task)
    scratch.mkdir(parents=True, exist_ok=True)
    command = search_command(run,manifest,volume,scratch) + ['--out', str(work / 'hits.partial.tsv'), '--outfmt', '6'] + columns
    runner_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    diamond_sha=hashlib.sha256((run/'diamond-blast').read_bytes()).hexdigest()
    if runner_sha != manifest['runner_sha256'] or diamond_sha != manifest['diamond_sha256'] or hashlib.sha256((run/'query.faa').read_bytes()).hexdigest() != manifest['query_sha256']:
        raise RuntimeError('Run code, executable or query changed')
    state = dict(status='running', task=task, volume=volume, hostname=socket.getfqdn(),
                 job_id=os.environ.get('JOB_ID'), started=now(), command=command,
                 origin='fresh_shard_search',manifest_sha256=hashlib.sha256((run/'manifest.json').read_bytes()).hexdigest(),
                 runner_sha256=runner_sha,diamond_sha256=diamond_sha)
    save(work / 'status.json', state)
    started = time.monotonic()
    try:
        with (work / 'diamond.log').open('w') as log:
            result = subprocess.run(manifest['resource_monitor'] + ['-o', str(work / 'resources.txt')] + command,
                                    stdout=log, stderr=subprocess.STDOUT)
        state.update(returncode=result.returncode, finished=now(), elapsed_seconds=time.monotonic() - started)
        if result.returncode:
            raise RuntimeError('DIAMOND exit code %s' % result.returncode)
        rows = 0
        digest = hashlib.sha256()
        with (work / 'hits.partial.tsv').open('rb') as handle:
            for line in handle:
                validate_coverage(line.rstrip(b'\n').split(b'\t'),columns)
                rows += 1
                digest.update(line)
        (work / 'hits.partial.tsv').replace(work / 'hits.tsv')
        state.update(status='complete', alignment_rows=rows, sha256=digest.hexdigest())
        save(work / 'complete.json', state)
    except Exception as error:
        state.update(status='failed', error=str(error), finished=now(), elapsed_seconds=time.monotonic() - started)
        raise
    finally:
        save(work / 'status.json', state)


def merge(run):
    manifest = json.loads((run / 'manifest.json').read_text())
    columns=manifest.get('columns',BLAST_COLUMNS)
    receipts = []
    # SGE holds wait for jobs to finish, including failed tasks: validate all receipts first.
    for i, volume in enumerate(manifest['volumes']):
        work = run / ('shard_%02d' % i)
        receipt = json.loads((work / 'complete.json').read_text())
        if receipt['status'] != 'complete' or receipt['volume'] != volume:
            raise RuntimeError('Incomplete or mismatched shard %s' % i)
        validate_run_receipt(run,manifest,receipt,i)
        receipts.append(receipt)
    started = now()
    rows = 0
    subjects = set()
    combined = hashlib.sha256()
    qcoverage=collections.Counter();scoverage=collections.Counter();full_q=full_s=full_both=0
    with (run / 'diamond.partial.tsv').open('wb') as out, (run/'diamond.with_headers.partial.tsv').open('wb') as headered:
        headered.write(('\t'.join(columns)+'\n').encode())
        for i, receipt in enumerate(receipts):
            digest = hashlib.sha256()
            count = 0
            with (run / ('shard_%02d' % i) / 'hits.tsv').open('rb') as handle:
                for line in handle:
                    fields = line.rstrip(b'\n').split(b'\t')
                    coverage=validate_coverage(fields,columns)
                    if coverage is not None:
                        qcov,scov,qfull,sfull=coverage
                        qcoverage[qcov]+=1;scoverage[scov]+=1;full_q+=qfull;full_s+=sfull;full_both+=qfull and sfull
                    subjects.add(fields[1])
                    digest.update(line)
                    combined.update(line)
                    out.write(line);headered.write(line)
                    count += 1
            if count != receipt['alignment_rows'] or digest.hexdigest() != receipt['sha256']:
                raise RuntimeError('Shard checksum/count mismatch')
            rows += count
    (run / 'diamond.partial.tsv').replace(run / 'diamond.tsv')
    (run/'diamond.with_headers.partial.tsv').replace(run/'diamond.with_headers.tsv')
    (run / 'diamond.subject_ids.txt').write_bytes(b''.join(s + b'\n' for s in sorted(subjects)))
    (run / 'timing.tsv').write_text('task\tvolume\thost\tseconds\talignments\n' + ''.join(
        '%s\t%s\t%s\t%.3f\t%s\n' % (r['task'], r['volume']['prefix'], r['hostname'], r['elapsed_seconds'], r['alignment_rows'])
        for r in receipts))
    first = min(datetime.datetime.fromisoformat(r['started']) for r in receipts)
    last = max(datetime.datetime.fromisoformat(r['finished']) for r in receipts)
    finished = now()
    save(run / 'summary.json', dict(status='complete', shards=len(receipts), alignment_rows=rows,
         run_protocol=manifest.get('run_protocol','legacy'),search_settings=manifest.get('search_settings'),
         distinct_subjects=len(subjects), sha256=combined.hexdigest(), columns=columns,
         coverage=dict(counting_unit='reported alignment/HSP; every retained row counted once',query=coverage_summary(qcoverage),subject=coverage_summary(scoverage),full_coordinate_coverage=dict(query_hsps=full_q,subject_hsps=full_s,both_hsps=full_both),definition='qcovhsp/scovhsp are native DIAMOND percentages; full-coordinate counts require endpoints 1 through full sequence length and avoid rounding-based full-coverage claims') if qcoverage else None,merge_started=started,
         finished=finished, compute_span_seconds=(last-first).total_seconds(),
         total_worker_seconds=sum(r['elapsed_seconds'] for r in receipts),
         wall_seconds_including_queue=(datetime.datetime.fromisoformat(finished)-datetime.datetime.fromisoformat(manifest['created'])).total_seconds()))


def leaf_volumes(database):
    """Expand nested BLAST aliases in declared order; reject cycles/duplicates."""
    result=[]
    def visit(prefix,parents):
        prefix=Path(prefix).resolve()
        if prefix in parents:raise ValueError('Cyclic BLAST alias: '+str(prefix))
        alias=Path(str(prefix)+'.pal')
        if alias.is_file():
            match=re.search(r'^DBLIST\s+(.+)$',alias.read_text(),re.M)
            if not match:raise ValueError('BLAST alias has no DBLIST: '+str(alias))
            names=shlex.split(match.group(1))
            if not names:raise ValueError('Empty BLAST alias: '+str(alias))
            for name in names:visit(prefix.parent/name,parents|{prefix})
        else:
            if not all(Path(str(prefix)+ext).is_file() for ext in ('.pin','.phr','.psq')):
                raise ValueError('Incomplete BLAST volume: '+str(prefix))
            result.append(str(prefix))
    visit(database,set())
    if len(set(result))!=len(result):raise ValueError('Duplicate volume in BLAST aliases')
    return result


def parallel_tasks(scheduler,volume_count):
    value=scheduler.get('max_parallel_jobs',volume_count)
    if not isinstance(value,int) or isinstance(value,bool) or value<1:
        raise ValueError('max_parallel_jobs must be a positive integer')
    return min(value,volume_count)


def submit(config):
    settings = json.loads(config.read_text())
    if not isinstance(settings['search_settings'].get('no_ranking'),bool):
        raise ValueError('search_settings.no_ranking must be explicitly true or false')
    effective_letters = settings.get('effective_database_letters')
    if effective_letters is not None and (not isinstance(effective_letters, int) or isinstance(effective_letters, bool) or effective_letters < 1):
        raise ValueError('effective_database_letters must be a positive integer')
    scratch_root = settings.get('scratch_root')
    if scratch_root is not None and not Path(scratch_root).is_absolute():
        raise ValueError('scratch_root must be an absolute path')
    database = Path(settings["database"]).resolve()
    query = Path(settings["query"]).resolve()
    diamond = Path(settings["diamond"]).resolve()
    output = Path(settings["output_root"]).resolve()
    columns=output_columns(settings)
    threads = int(settings["threads"])
    if threads < 1 or not query.is_file() or not diamond.is_file():
        raise ValueError("Invalid threads, query or DIAMOND executable")
    output.mkdir(parents=True, exist_ok=True)
    # Nested all-member aliases must resolve to physical volumes, not 12 huge jobs.
    names=leaf_volumes(database)
    max_parallel=parallel_tasks(settings['scheduler'],len(names))
    volumes=[]
    print(json.dumps(dict(stage='reading_volume_metadata',volumes=len(names),max_parallel_jobs=max_parallel)),flush=True)
    metadata_workers=int(settings.get('metadata_workers',1))
    if metadata_workers<1:raise ValueError('metadata_workers must be positive')
    def describe(prefix):
        info=subprocess.check_output([str(diamond),'dbinfo','--db',prefix],text=True,stderr=subprocess.DEVNULL)
        return dict(prefix=prefix,sequences=int(re.search(r'Sequences\s+(\d+)',info).group(1)),letters=int(re.search(r'Letters\s+(\d+)',info).group(1)))
    with ThreadPoolExecutor(max_workers=metadata_workers) as pool:
        for i,volume in enumerate(pool.map(describe,names)):
            volumes.append(volume)
            if (i+1)%50==0:print(json.dumps(dict(stage='reading_volume_metadata',processed=i+1,total=len(names))),flush=True)
    alias=Path(str(database)+'.pal')
    if alias.is_file():
        for label,column in [('NSEQ','sequences'),('LENGTH','letters')]:
            match=re.search(r'^'+label+r'\s+(\d+)',alias.read_text(),re.M)
            if match and int(match.group(1))!=sum(v[column] for v in volumes):
                raise ValueError('Master alias '+label+' differs from summed volume metadata')
    run = output / (settings['run_prefix'] + '_' + datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
    run.mkdir()
    (run / 'logs').mkdir()
    shutil.copy2(query, run / 'query.faa')
    shutil.copy2(__file__, run / 'runner.py')
    shutil.copy2(diamond, run / 'diamond-blast')
    shutil.copy2(config, run / 'submit_config.json')
    manifest = dict(created=now(), query_source=str(query), query_sha256=hashlib.sha256(query.read_bytes()).hexdigest(),
                    run_protocol='uniform-v1',diamond_sha256=hashlib.sha256(diamond.read_bytes()).hexdigest(),
                    config_sha256=hashlib.sha256(config.read_bytes()).hexdigest(),
                    search_settings=settings['search_settings'], resource_monitor=settings['resource_monitor'],
                    threads=threads, max_parallel_jobs=max_parallel, volumes=volumes, full_database_letters=sum(v['letters'] for v in volumes),
                    effective_database_letters=effective_letters if effective_letters is not None else sum(v['letters'] for v in volumes),
                    scratch_root=scratch_root,
                    full_database_sequences=sum(v['sequences'] for v in volumes), columns=columns,
                    coverage_policy='Report qlen, slen, qcovhsp and scovhsp for every hit; no coverage filter',
                    diamond_version=subprocess.check_output([str(diamond),'version'],text=True).strip(),runner_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    save(run / 'manifest.json', manifest)
    for mode in ['worker', 'merge']:
        script = run / (mode + '.sh')
        script.write_text('#!/bin/bash\nset -eu\nexec ' + shlex.quote(settings['python']) + ' ' +
                          shlex.quote(str(run / 'runner.py')) + ' ' + mode + ' ' + shlex.quote(str(run)) + '\n')
    scheduler = settings['scheduler']
    base = [scheduler['qsub'], '-clear', '-terse', '-P', scheduler['project'], '-q', scheduler['queue'], '-S', scheduler['shell'],
            '-wd', str(run), '-o', str(run / 'logs'), '-e', str(run / 'logs')]
    array = base + ['-N', 'diamond_shards', '-t', '1-%d' % len(volumes), '-tc', str(max_parallel),
                    '-pe', scheduler['parallel_environment'], str(threads), '-l', scheduler['worker_resources'], str(run / 'worker.sh')]
    array_id = subprocess.check_output(array, text=True).strip().split('.')[0]
    save(run / 'submission.json', dict(array_job_id=array_id, array_command=array, status='array_submitted'))
    merge_command = base + ['-N', 'diamond_merge', '-hold_jid', array_id,
                            '-l', scheduler['merge_resources'], str(run / 'merge.sh')]
    merge_id = subprocess.check_output(merge_command, text=True).strip()
    save(run / 'submission.json', dict(array_job_id=array_id, merge_job_id=merge_id,
         array_command=array, merge_command=merge_command, status='submitted'))
    print(json.dumps(dict(run=str(run), array_job_id=array_id, merge_job_id=merge_id, shards=len(volumes),
                          threads_per_shard=threads, max_parallel_jobs=max_parallel, max_running_slots=threads*max_parallel), indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['submit', 'worker', 'merge'])
    parser.add_argument('run', nargs='?', type=Path)
    parser.add_argument('--config', type=Path, help='Required for submit; complete paths, scheduler and search settings')
    args = parser.parse_args()
    if args.mode == 'submit':

        if args.config is None:parser.error('--config is required for submit')
        submit(args.config)
    elif args.mode == 'worker':
        if args.run is None:parser.error('run is required for worker')
        worker(args.run, int(os.environ['SGE_TASK_ID']))
    else:
        if args.run is None:parser.error('run is required for merge')
        try:
            merge(args.run)
        except Exception as error:
            save(args.run / 'summary.json', dict(status='failed', error=str(error), finished=now()))
            raise
