#!/usr/bin/env python3
"""Download MGnify representatives, build a DIAMOND database, and submit a search."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('fasta', 'database', 'diamond', 'status'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--expected-md5', required=True)
    p.add_argument('--expected-bytes', type=int, required=True)
    p.add_argument('--expected-sequences', type=int, required=True)
    p.add_argument('--source-url', required=True, help='Pinned release URL for provenance')
    p.add_argument('--curl', type=Path, help='curl executable; required to start or resume a download')
    p.add_argument('--download-retries', type=int, help='Number of curl retries')
    p.add_argument('--retry-delay', type=int, help='Seconds between curl retries')
    p.add_argument('--threads', type=int, required=True)
    p.add_argument('--download-pid', type=int,
                   help='Existing download process; wait for it to exit before verification')
    p.add_argument('--poll-seconds', type=int, help='Wait interval, required with --download-pid')
    for name in ('query', 'hits', 'qsub', 'search-stdout', 'search-stderr',
                 'search-worker', 'search-python', 'search-completion'):
        p.add_argument('--' + name, type=Path)
    for name in ('queue', 'project', 'parallel-environment', 'resources', 'sensitivity'):
        p.add_argument('--' + name)
    for name in ('search-threads', 'dbsize', 'max-target-seqs', 'max-hsps', 'index-chunks'):
        p.add_argument('--' + name, type=int)
    p.add_argument('--evalue', type=float)
    p.add_argument('--block-size', type=float)
    p.add_argument('--no-ranking', action='store_true')
    p.add_argument('--remove-fasta-after-validation', action='store_true',
                   help='Delete the compressed FASTA only after database count validation')
    a = p.parse_args()
    if not re.fullmatch(r'[0-9a-fA-F]{32}', a.expected_md5):
        p.error('expected-md5 must be a hexadecimal MD5 digest')
    if min(a.expected_bytes, a.expected_sequences, a.threads) < 1:
        p.error('numeric arguments must be positive')
    if a.download_pid is not None and (a.download_pid < 1 or not a.poll_seconds or a.poll_seconds < 1):
        p.error('a positive --poll-seconds is required with --download-pid')
    if a.curl and (a.download_retries is None or a.download_retries < 0 or
                   a.retry_delay is None or a.retry_delay < 0):
        p.error('--curl requires explicit nonnegative --download-retries and --retry-delay')
    search_keys = ('query', 'hits', 'qsub', 'search_stdout', 'search_stderr',
                   'search_worker', 'search_python', 'search_completion', 'queue',
                   'project', 'parallel_environment', 'resources', 'sensitivity',
                   'search_threads', 'dbsize', 'max_target_seqs', 'max_hsps',
                   'index_chunks', 'evalue', 'block_size')
    if a.query and any(getattr(a, key) is None for key in search_keys):
        p.error('search requires every search, scheduler, output and parameter argument')
    if a.query and (not a.query.is_file() or a.hits.exists() or
                    min(a.search_threads, a.dbsize, a.index_chunks, a.evalue, a.block_size) <= 0 or
                    min(a.max_target_seqs, a.max_hsps) < 0):
        p.error('invalid query, existing output, or invalid search settings')
    if a.query and a.sensitivity not in ('sensitive','more-sensitive','very-sensitive','ultra-sensitive'):
        p.error('unsupported DIAMOND sensitivity')
    if a.database.suffix != '.dmnd':
        p.error('database path must end in .dmnd')
    if len({a.fasta.resolve(), a.database.resolve(), a.status.resolve()}) != 3:
        p.error('FASTA, database, and status paths must be different')
    if a.database.exists():
        raise FileExistsError('Database already exists: ' + str(a.database))
    if a.status.exists():
        raise FileExistsError('Status file already exists: ' + str(a.status))
    building = a.database.with_name(a.database.stem + '.building.dmnd')
    if building.exists():
        raise FileExistsError('Partial database exists; inspect it before retrying: ' + str(building))
    if not a.database.parent.is_dir() or not a.status.parent.is_dir():
        raise FileNotFoundError('Database and status parent directories must already exist')
    data = dict(status='waiting_for_download' if a.download_pid else 'checking_input',
                fasta=str(a.fasta), database=str(a.database), source_url=a.source_url,
                download_pid=a.download_pid, expected_bytes=a.expected_bytes,
                expected_md5=a.expected_md5.lower(), expected_sequences=a.expected_sequences)

    def save():
        temporary = a.status.with_suffix(a.status.suffix + '.partial')
        temporary.write_text(json.dumps(data, indent=2) + '\n')
        temporary.replace(a.status)

    try:
        save()
        while a.download_pid:
            try:
                os.kill(a.download_pid, 0)
            except ProcessLookupError:
                break
            time.sleep(a.poll_seconds)
        if not a.download_pid:
            current_size = a.fasta.stat().st_size if a.fasta.exists() else 0
            if current_size > a.expected_bytes:
                raise RuntimeError('Existing FASTA exceeds the expected release file size')
            if current_size < a.expected_bytes:
                if not a.curl:
                    raise RuntimeError('An incomplete FASTA requires an explicit --curl executable')
                data['status'] = 'downloading'; save()
                subprocess.run([str(a.curl), '--fail', '--location', '--continue-at', '-',
                                '--retry', str(a.download_retries), '--retry-connrefused',
                                '--retry-delay', str(a.retry_delay),
                                '--output', str(a.fasta), a.source_url], check=True)
        if not a.fasta.is_file() or a.fasta.stat().st_size != a.expected_bytes:
            raise RuntimeError('Download ended without the expected complete file size')
        data['status'] = 'verifying_md5'; save()
        digest = hashlib.md5()
        with a.fasta.open('rb') as stream:
            while chunk := stream.read(8 * 1024 * 1024):
                digest.update(chunk)
        data['observed_md5'] = digest.hexdigest()
        if digest.hexdigest() != a.expected_md5.lower():
            raise RuntimeError('FASTA does not match the published MD5 checksum')
        data['status'] = 'building'; save()
        command = [str(a.diamond), 'makedb', '--in', str(a.fasta), '--db', str(building),
                   '--threads', str(a.threads), '--tmpdir', str(a.database.parent)]
        data['command'] = command; save()
        subprocess.run(command, check=True)
        info = subprocess.run([str(a.diamond), 'dbinfo', '--db', str(building)],
                              check=True, text=True, capture_output=True)
        match = re.search(r'^\s*Sequences\s+([\d,]+)\s*$', info.stdout, re.MULTILINE)
        if not match or int(match.group(1).replace(',', '')) != a.expected_sequences:
            raise RuntimeError('DIAMOND sequence count is missing or differs from release statistics')
        building.replace(a.database)
        data.update(status='complete', database_bytes=a.database.stat().st_size,
                    observed_sequences=a.expected_sequences, dbinfo=info.stdout,
                    fasta_removed=False)
        save()
        if a.remove_fasta_after_validation:
            a.fasta.unlink()
            data['fasta_removed'] = True
            save()
        if a.query:
            fields=['qseqid','sseqid','pident','length','mismatch','gapopen','qstart','qend',
                    'sstart','send','evalue','bitscore','qlen','slen','qcovhsp','scovhsp']
            search=[str(a.diamond),'blastp','--query',str(a.query),'--db',str(a.database),
                    '--threads',str(a.search_threads),'--'+a.sensitivity,'--evalue',str(a.evalue),
                    '--dbsize',str(a.dbsize),'--max-target-seqs',str(a.max_target_seqs),
                    '--max-hsps',str(a.max_hsps),'--block-size',str(a.block_size),
                    '--index-chunks',str(a.index_chunks),'--tmpdir',str(a.database.parent),
                    '--out',str(a.hits),'--outfmt','6',*fields]
            if a.no_ranking:search.append('--no-ranking')
            worker=[str(a.search_python),str(a.search_worker),'--diamond',str(a.diamond),
                    '--query',str(a.query),'--database',str(a.database),'--hits',str(a.hits),
                    '--status',str(a.search_completion),'--scratch',str(a.database.parent),
                    '--threads',str(a.search_threads),'--dbsize',str(a.dbsize),
                    '--max-target-seqs',str(a.max_target_seqs),'--max-hsps',str(a.max_hsps),
                    '--index-chunks',str(a.index_chunks),'--evalue',str(a.evalue),
                    '--block-size',str(a.block_size),'--sensitivity',a.sensitivity]
            if a.no_ranking:worker.append('--no-ranking')
            job=[str(a.qsub),'-terse','-cwd','-P',a.project,'-q',a.queue,
                 '-pe',a.parallel_environment,str(a.search_threads),'-l',a.resources,
                 '-N','mgnify_reps','-o',str(a.search_stdout),'-e',str(a.search_stderr),
                 '-b','y',*worker]
            data.update(status='submitting_search',search_command=search,output_columns=fields,
                        scheduler_command=job);save()
            submitted=subprocess.run(job,check=True,text=True,capture_output=True)
            job_id=submitted.stdout.strip()
            if not re.fullmatch(r'\d+',job_id):
                raise RuntimeError('Scheduler did not return a numeric job ID: '+job_id)
            data.update(status='search_submitted',search_job_id=job_id);save()
    except Exception as error:
        data.update(status='failed', error=type(error).__name__ + ': ' + str(error))
        save()
        raise


if __name__ == '__main__':
    main()
