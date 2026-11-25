"""MPI Toolkit submission, polling and result download for protein search tools."""
import argparse
import hashlib
import json
import re
import sys
import time
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen


def fetch(url, timeout):
    with urlopen(url, timeout=timeout) as response:
        return response.read()


def main(tool):
    parser = argparse.ArgumentParser(description=f'Submit {tool} to the MPI Bioinformatics Toolkit.')
    parser.add_argument('--input', type=Path, required=True, help='Sequence or alignment file')
    parser.add_argument('--output-dir', type=Path, required=True, help='New directory for receipt and results')
    parser.add_argument('--base-url', required=True, help='MPI Toolkit base URL')
    parser.add_argument('--parameter', action='append', default=[], metavar='NAME=VALUE',
                        help='Override an MPI parameter; repeat as needed')
    parser.add_argument('--http-timeout', type=float, required=True)
    parser.add_argument('--poll-seconds', type=float, required=True)
    parser.add_argument('--max-wait-seconds', type=float, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--resume-job', help='Poll a previously submitted job without submitting again')
    mode.add_argument('--overwrite', action='store_true', help='Replace existing results in the output directory and submit a new job')
    args = parser.parse_args()
    if min(args.http_timeout, args.poll_seconds, args.max_wait_seconds) <= 0:
        parser.error('timeouts and polling interval must be positive')
    base = args.base_url.rstrip('/')
    input_text = args.input.read_text()
    if not input_text.strip():
        raise ValueError('input is empty')
    if tool == 'hhpred':
        lines = input_text.splitlines()
        headers = [line for line in lines if line.lstrip().startswith('>')]
        if len(headers) > 1:
            raise ValueError('HHpred headerless input requires a single FASTA record')
        input_text = '\n'.join(line for line in lines if not line.lstrip().startswith('>'))
        if not input_text.strip():
            raise ValueError('HHpred input contains no sequence')
        print('HHpred: submitting sequence without a FASTA header.', flush=True)
    config = json.loads(fetch(f'{base}/api/tools/{tool}/', args.http_timeout))
    params = {p['name']: p for section in config['sections'] for p in section.get('parameters', [])}
    if tool == 'hhpred' and 'hhsuitedb' in params:
        selector = params['hhsuitedb']
        if selector.get('nameProteomes'):
            params[selector['nameProteomes']] = {'default': '', 'options': selector.get('optionsProteomes', [])}
    chosen = {name: p['default'] for name, p in params.items() if name != 'alignment' and p.get('default') is not None}
    for item in args.parameter:
        if '=' not in item:
            parser.error('each --parameter must be NAME=VALUE')
        name, value = item.split('=', 1)
        if name not in params or name == 'alignment':
            raise ValueError(f'unknown or reserved parameter: {name}')
        options = params[name].get('options', [])
        if options and value != '' and value not in {str(x['value']) for x in options}:
            raise ValueError(f'{name}: value is not offered by the service: {value}')
        chosen[name] = value
    fingerprint = hashlib.sha256(input_text.encode()).hexdigest()
    receipt_path = args.output_dir / 'job.json'
    manifest_path = args.output_dir / 'result.json'
    if args.resume_job:
        receipt = json.loads(receipt_path.read_text())
        if (str(receipt['job_id']) != args.resume_job or receipt['tool'] != tool or
            receipt['base_url'] != base or receipt['input_sha256'] != fingerprint or
            receipt['parameters'] != chosen):
            raise ValueError('resume arguments differ from the job receipt')
        if manifest_path.exists():
            raise FileExistsError(f'completed result already exists: {manifest_path}')
        job_id = args.resume_job
        print(f'Resuming {tool} job {job_id}', flush=True)
    else:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        existing = list(args.output_dir.iterdir())
        if existing and not args.overwrite:
            raise FileExistsError(f'output directory is not empty: {args.output_dir}; use --overwrite to replace prior results')
        if existing:
            known = {'job.json', 'result.json', 'service_results.json'}
            if manifest_path.is_file():
                manifest = json.loads(manifest_path.read_text())
                for name in manifest.get('results', {}):
                    if Path(name).name != name:
                        raise ValueError(f'unsafe result filename in manifest: {name}')
                    known.add(name)
            unknown = [path.name for path in existing if path.name not in known or not path.is_file()]
            if unknown:
                raise ValueError(f'output directory contains files not identified as prior results: {unknown}')
            for path in existing:
                if path.resolve() == args.input.resolve():
                    raise ValueError(f'input file is also an output file: {path}')
            for path in existing:
                print('Replacing existing output:', path, flush=True)
                path.unlink()
        print('Parameters:', json.dumps(chosen, sort_keys=True), flush=True)
        payload = dict(chosen, alignment=input_text)
        request = Request(f'{base}/api/jobs/?'+urlencode({'toolName': tool}),
                          data=json.dumps(payload).encode(), headers={'Content-Type': 'application/json'}, method='POST')
        # A failed POST may still create a job. Never retry it silently.
        with urlopen(request, timeout=args.http_timeout) as response:
            reply = json.load(response)
        if not reply.get('successful') or not re.fullmatch(r'[A-Za-z0-9_-]+', str(reply.get('jobID', ''))):
            raise RuntimeError('submission rejected: '+json.dumps(reply))
        job_id = str(reply['jobID'])
        receipt = {'tool': tool, 'job_id': job_id, 'base_url': base, 'parameters': chosen,
                   'input_sha256': fingerprint, 'submission_response': reply}
        receipt_path.write_text(json.dumps(receipt, indent=2)+'\n')
        print(f'Submitted {tool} job {job_id}; receipt: {receipt_path}', flush=True)
    deadline = time.monotonic() + args.max_wait_seconds
    pending_started = False
    while time.monotonic() < deadline:
        info = json.loads(fetch(f'{base}/api/jobs/{job_id}', args.http_timeout))
        status = info.get('status')
        print(f'{tool} job {job_id}: status {status}', flush=True)
        if status == 7 and not pending_started:
            print(f'MPI reports a pending job; requesting start for {job_id}.', flush=True)
            start_response = json.loads(fetch(f'{base}/api/jobs/{job_id}/start', args.http_timeout))
            print('MPI start response:', json.dumps(start_response), flush=True)
            pending_started = True
        if status == 4:
            raise RuntimeError(f'MPI reported an error for {tool} job {job_id}; inspect {base}/jobs/{job_id}')
        if status == 8:
            raise RuntimeError(f'MPI reported a submission limit for {tool} job {job_id}')
        if status != 5:
            time.sleep(min(args.poll_seconds, max(0, deadline-time.monotonic())))
            continue
        files = set()
        for view in info.get('views', []):
            name = view.get('filename')
            if isinstance(name, str) and name:
                name = name.replace(':jobID', job_id)
                if '/' in name or '\\' in name or ':' in name or name in ('.', '..'):
                    raise ValueError(f'unsupported result filename from service: {name}')
                files.add(name)
        if len(files) > 50:
            raise RuntimeError(f'service advertised {len(files)} files; refusing to create more than 50')
        print('Service result files:', ', '.join(sorted(files)) or '(structured results only)', flush=True)
        structured = fetch(f'{base}/api/jobs/{job_id}/results/', args.http_timeout)
        parsed_results = json.loads(structured)
        if not isinstance(parsed_results, dict):
            raise ValueError('structured MPI result is not a JSON object')
        structured_path = args.output_dir / 'service_results.json'
        if structured_path.exists() and structured_path.read_bytes() != structured:
            raise FileExistsError(f'existing structured result differs: {structured_path}')
        if not structured_path.exists():
            structured_path.write_bytes(structured)
        result = {'service_results.json': {'bytes': len(structured), 'sha256': hashlib.sha256(structured).hexdigest()}}
        for name in sorted(files):
            try:
                contents = fetch(f'{base}/api/jobs/{job_id}/results/files/{quote(name)}', args.http_timeout)
            except HTTPError as exc:
                raise RuntimeError(f'failed to retrieve advertised result {name}: HTTP {exc.code}') from exc
            if not contents:
                raise RuntimeError(f'advertised result is empty: {name}')
            path = args.output_dir / name
            if path.exists() and path.read_bytes() != contents:
                raise FileExistsError(f'existing result differs: {path}')
            if not path.exists():
                path.write_bytes(contents)
            result[name] = {'bytes': len(contents), 'sha256': hashlib.sha256(contents).hexdigest()}
        receipt['results'] = result
        receipt['status'] = status
        manifest_path.write_text(json.dumps(receipt, indent=2)+'\n')
        print(f'Completed {tool} job {job_id}: {len(result)} result files in {args.output_dir}', flush=True)
        return
    raise TimeoutError(f'{tool} job {job_id} did not complete within the requested wait; resume using {receipt_path}')


def cli(tool):
    try:
        main(tool)
    except Exception as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)
