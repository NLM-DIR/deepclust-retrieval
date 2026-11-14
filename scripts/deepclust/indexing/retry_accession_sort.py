#!/usr/bin/env python3
"""Retry explicitly listed failed buckets with a memory preflight and no repartitioning."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import xml.etree.ElementTree as ET

import scripts.deepclust.indexing.build_accession_index as index
def retry(config, array_task):
    attempt = Path(config['attempt_directory'])
    root = Path(config['index_directory'])
    task = config['tasks'][array_task - 1]
    if not 1 <= task <= 256:
        raise ValueError('Invalid bucket')
    bucket = f'{task - 1:02x}'
    original = json.loads((root / 'config.json').read_text())
    if Path(original['output']) != root or root.is_symlink():
        raise RuntimeError('Index path mismatch')
    frozen_path = root / 'worker.py'
    if index.sha(frozen_path) != config['expected_worker_sha256']:
        raise RuntimeError('Frozen original worker changed')
    settings = dict(original, max_memory_fraction=config['max_memory_fraction'])
    memory = index.memory_preflight(settings)
    state = dict(status='preflight', original_task=task, started=time.time(),
                 memory=memory, job_id=os.environ.get('JOB_ID'))
    status = attempt / f'task_{task:03d}.json'
    index.save(status, state)
    x = ET.fromstring(subprocess.check_output([config['qstat'], '-xml', '-u', config['user']], text=True))
    for job in x.findall('.//job_list'):
        if job.findtext('JB_job_number') == config['original_sort_job']:
            if job.attrib.get('state') == 'running' and job.findtext('tasks') == str(task):
                raise RuntimeError('Original bucket task is still running')
    receipt = root / 'receipts' / f'bucket_{bucket}.json'
    out = root / 'buckets' / f'{bucket}.parquet'
    if receipt.exists():
        saved = json.loads(receipt.read_text())
        if saved['status'] != 'complete' or index.sha(out) != saved['sha256']:
            raise RuntimeError('Existing bucket failed verification')
        state.update(status='already_complete', finished=time.time())
        index.save(status, state)
        return
    if out.exists():
        raise RuntimeError('Published bucket without receipt requires inspection; refusing overwrite')
    partial = out.with_suffix('.partial.parquet')
    scratch = root / 'scratch' / ('bucket_' + bucket)
    if partial.is_symlink() or scratch.is_symlink():
        raise RuntimeError('Unexpected symlink in retry outputs')
    removed = 0
    if partial.exists():
        removed += partial.stat().st_size
        partial.unlink()
    if scratch.exists():
        removed += sum(p.stat().st_size for p in scratch.rglob('*') if p.is_file())
        shutil.rmtree(scratch)
    state.update(status='running', removed_unpublished_bytes=removed)
    index.save(status, state)
    spec = importlib.util.spec_from_file_location('frozen_accession_worker', frozen_path)
    frozen = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(frozen)
    try:
        frozen.sort_bucket(original, task)
    except Exception as error:
        state.update(status='failed', error=str(error), finished=time.time())
        index.save(status, state)
        raise
    state.update(status='complete', receipt=str(receipt), finished=time.time())
    index.save(status, state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    parser.add_argument('--task', type=int)
    args = parser.parse_args()
    retry(json.loads(Path(args.config).read_text()), args.task or int(os.environ['SGE_TASK_ID']))


if __name__ == '__main__':
    main()
