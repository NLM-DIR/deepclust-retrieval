#!/usr/bin/env python3
"""Replay original DIAMOND shard commands with explicitly configured diagnostic options."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import time


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    parser.add_argument('--task', type=int)
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text())
    number = args.task if args.task is not None else int(os.environ['SGE_TASK_ID'])
    task = config['tasks'][number - 1]
    root = Path(config['output'])
    original_path = Path(task['original_receipt'])
    original = json.loads(original_path.read_text())
    name = task['name']
    receipt = root / (name + '.complete.json')
    if receipt.exists():
        raise RuntimeError('Completed diagnostic exists; refusing overwrite')
    output = root / (name + '.tsv')
    argv = list(original['command'])
    argv[argv.index('--out') + 1] = str(output)
    scratch = root / (name + '.tmp')
    scratch.mkdir(exist_ok=True)
    argv[argv.index('--tmpdir') + 1] = str(scratch)
    argv.extend(task['extra_options'])
    started = time.time()
    record = dict(task=task, command=argv, hostname=socket.gethostname(),
                  job_id=os.environ.get('JOB_ID'), started=started,
                  original_receipt_sha256=digest(original_path),
                  executable_sha256=digest(argv[0]), config_sha256=digest(args.config),
                  script_sha256=digest(__file__))
    (root / (name + '.started.json')).write_text(json.dumps(record, indent=2) + '\n')
    with (root / (name + '.log')).open('w') as log:
        result = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT)
    record.update(returncode=result.returncode, elapsed_seconds=time.time() - started)
    if result.returncode:
        (root / (name + '.failed.json')).write_text(json.dumps(record, indent=2) + '\n')
        raise RuntimeError(f'DIAMOND returned {result.returncode}')
    manifest = json.loads(Path(config['manifest']).read_text())
    with output.open() as stream:
        rows = list(csv.DictReader(stream, delimiter='\t', fieldnames=manifest['columns']))
    expected = json.loads(Path(config['source_presence']).read_text())['records']
    wanted = {r['accession'] for r in expected if r['source_volume'] == original['volume']['prefix']}
    observed = {r['sseqid'] for r in rows}
    record.update(alignment_rows=len(rows), expected_missing_proteins=len(wanted),
                  recovered=sorted(wanted & observed), still_missing=sorted(wanted - observed),
                  output_sha256=digest(output), log_sha256=digest(root / (name + '.log')))
    receipt.write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps({k:record[k] for k in ('alignment_rows', 'elapsed_seconds', 'recovered', 'still_missing')}))
    scratch.rmdir()


if __name__ == '__main__':
    main()
