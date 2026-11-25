#!/usr/bin/env python3
"""Submit every protein in a FASTA to MPI Toolkit DIAMOND-DeepClust."""
import argparse
from collections import Counter
import hashlib
import json
import re
import sys
import time
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from Bio import SeqIO


def get(url, timeout):
    with urlopen(url, timeout=timeout) as response:
        return response.read()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fasta', type=Path, required=True, help='Full protein FASTA')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--resume-job', help='Resume a previously recorded job ID; do not submit again')
    mode.add_argument('--overwrite', action='store_true', help='Replace existing files for this output prefix and submit a new job')
    p.add_argument('--identity', type=int, required=True)
    p.add_argument('--coverage', type=int, required=True)
    p.add_argument('--base-url', required=True)
    p.add_argument('--output-prefix', type=Path, required=True)
    p.add_argument('--http-timeout', type=float, required=True)
    p.add_argument('--poll-seconds', type=float, required=True)
    p.add_argument('--max-wait-seconds', type=float, required=True)
    a = p.parse_args()
    if min(a.http_timeout, a.poll_seconds, a.max_wait_seconds) <= 0:
        p.error('timeouts and poll interval must be positive')
    records = list(SeqIO.parse(a.fasta, 'fasta'))
    if not records:
        raise ValueError('input FASTA contains no proteins')
    wanted = {r.id for r in records}
    input_counts = Counter(r.id for r in records)
    a.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    paths = {k: Path(str(a.output_prefix)+suffix) for k, suffix in {
        'input': '.input.faa', 'job': '.job.json', 'clusters': '.clusters.tsv',
        'representatives': '.representatives.faa', 'result': '.result.json'}.items()}
    existing = [str(x) for x in paths.values() if x.exists()]
    if existing and not a.resume_job and not a.overwrite:
        raise FileExistsError('Output already exists; refusing to submit again: '+', '.join(existing))
    if a.resume_job and paths['result'].exists():
        raise FileExistsError('Validated result already exists: '+str(paths['result']))
    # The original sequences, including non-standard symbols, are submitted unchanged.
    from io import StringIO
    buf = StringIO()
    SeqIO.write(records, buf, 'fasta')
    fasta = buf.getvalue()
    base = a.base_url.rstrip('/')
    config = json.loads(get(base+'/api/tools/diamond_deepclust/', a.http_timeout))
    params = {p['name']: p for section in config['sections'] for p in section['parameters']}
    for name, value in [('diamond_min_seqid', a.identity), ('diamond_min_aln_cov', a.coverage)]:
        allowed = {str(o['value']) for o in params[name]['options']}
        if str(value) not in allowed:
            raise ValueError(f'{name}={value} is not offered by the service: {sorted(allowed)}')
    if a.resume_job:
        receipt = json.loads(paths['job'].read_text())
        job = str(a.resume_job)
        if (receipt['job_id'] != job or receipt['service'] != base or
            receipt['identity_percent'] != a.identity or receipt['coverage_percent'] != a.coverage or
            receipt['input_sha256'] != hashlib.sha256(fasta.encode()).hexdigest()):
            raise ValueError('Resume options or input differ from the saved job receipt')
        print('Resuming existing job:', job, flush=True)
    else:
        if a.overwrite:
            for path in paths.values():
                if path.exists() and path.resolve() == a.fasta.resolve():
                    raise ValueError(f'input FASTA is also an output file: {path}')
            for path in paths.values():
                if path.exists():
                    print('Replacing existing output:', path, flush=True)
                    path.unlink()
        paths['input'].write_text(fasta)
        body = json.dumps({'alignment': fasta, 'diamond_min_seqid': str(a.identity),
                           'diamond_min_aln_cov': str(a.coverage)}).encode()
        print(f'Submitting {len(records)} proteins; identity={a.identity}%, coverage={a.coverage}%.', flush=True)
        req = Request(base+'/api/jobs/?'+urlencode({'toolName': 'diamond_deepclust'}), data=body,
                      headers={'Content-Type': 'application/json'}, method='POST')
        # Do not retry a submission: a network failure may occur after job creation.
        with urlopen(req, timeout=a.http_timeout) as response:
            reply = json.load(response)
        if not reply.get('successful') or not re.fullmatch(r'[A-Za-z0-9_-]+', str(reply.get('jobID', ''))):
            raise RuntimeError('Submission rejected: '+json.dumps(reply))
        job = str(reply['jobID'])
        receipt = {'job_id': job, 'service': base, 'identity_percent': a.identity,
                   'coverage_percent': a.coverage, 'protein_count': len(records),
                   'input_sha256': hashlib.sha256(fasta.encode()).hexdigest(), 'submission_response': reply}
        paths['job'].write_text(json.dumps(receipt, indent=2)+'\n')
        print('Submitted job:', job, '; receipt:', paths['job'], flush=True)
    deadline = time.monotonic()+a.max_wait_seconds
    pending_started = False
    while time.monotonic() < deadline:
        info = json.loads(get(f'{base}/api/jobs/{job}', a.http_timeout))
        print('Service status:', info.get('status'), flush=True)
        status = info.get('status')
        if status == 7 and not pending_started:
            print(f'MPI reports a pending job; requesting start for {job}.', flush=True)
            start_reply = json.loads(get(f'{base}/api/jobs/{job}/start', a.http_timeout))
            print('MPI start response:', json.dumps(start_reply), flush=True)
            pending_started = True
        if status == 4:
            raise RuntimeError(f'MPI reported an error for job {job}; inspect {base}/jobs/{job}')
        if status == 8:
            raise RuntimeError(f'MPI reported a submission limit for job {job}')
        if status != 5:
            time.sleep(min(a.poll_seconds, max(0, deadline-time.monotonic())))
            continue
        try:
            clusters = get(f'{base}/api/jobs/{job}/results/files/{job}.clu', a.http_timeout)
            reps = get(f'{base}/api/jobs/{job}/results/files/{job}.fas', a.http_timeout)
        except HTTPError as exc:
            if exc.code not in (404, 425):
                raise
            time.sleep(min(a.poll_seconds, max(0, deadline-time.monotonic())))
            continue
        if not clusters or not reps:
            time.sleep(min(a.poll_seconds, max(0, deadline-time.monotonic())))
            continue
        from io import StringIO
        rep_records = list(SeqIO.parse(StringIO(reps.decode()), 'fasta'))
        rep_ids = [r.id for r in rep_records]
        if not rep_ids or len(set(rep_ids)) != len(rep_ids) or not set(rep_ids) <= wanted:
            raise ValueError('Representative FASTA contains missing, duplicate, or unexpected IDs')
        # The first two non-tab lines are service counts; subsequent lines are rep/member pairs.
        pairs = [line.split('\t') for line in clusters.decode().splitlines() if '\t' in line]
        if any(len(x) != 2 for x in pairs) or Counter(x[1] for x in pairs) != input_counts:
            raise ValueError('Cluster assignments do not account for every input protein exactly once')
        if not {x[0] for x in pairs} <= set(rep_ids):
            raise ValueError('Assignments refer to representatives missing from the result FASTA')
        paths['clusters'].write_bytes(clusters)
        paths['representatives'].write_bytes(reps)
        receipt.update(representative_count=len(rep_ids), assignment_count=len(pairs), status=info.get('status'),
                       representative_sha256=hashlib.sha256(reps).hexdigest(), clusters_sha256=hashlib.sha256(clusters).hexdigest())
        paths['result'].write_text(json.dumps(receipt, indent=2)+'\n')
        print(f'Complete: {len(rep_ids)} representatives and {len(pairs)} assignments. Results: {paths["representatives"]}, {paths["clusters"]}', flush=True)
        return
    raise TimeoutError(f'Job {job} did not produce both files within the requested wait; receipt: {paths["job"]}')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)
