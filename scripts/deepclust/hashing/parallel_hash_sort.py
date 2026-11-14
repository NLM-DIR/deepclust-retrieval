#!/usr/bin/env python3
"""Add A10 sorting to a running sequential job, preserving the active A20 sort.

A10 uses isolated outputs. Once the original controller has atomically published
A20, its process group is stopped to prevent its queued duplicate A10 stage.
The A10 result is then promoted and the normal resumable driver runs comparisons.
All job paths and the original PID are explicit arguments/configuration.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import threading
import time
import pyarrow.parquet as pq

from scripts.deepclust.hashing.hash_all_deepclust import atomic_json, fingerprint, sort_final


def alive(pid):
    try:
        return Path(f'/proc/{pid}/stat').read_text().split(') ',1)[1][0]!='Z'
    except FileNotFoundError:return False


def publish(output, isolated, receipt):
    final=output/'deepclust.all.A10.sha256.sorted.gz'
    if final.with_suffix('.json').exists():
        raise FileExistsError('Another A10 result is already published')
    source=isolated/'deepclust.all.A10.sha256.sorted.gz'
    if fingerprint(source)!=receipt['output']:raise ValueError('Isolated result changed')
    source.replace(final)
    receipt=dict(receipt,output=fingerprint(final))
    atomic_json(final.with_suffix('.json'),receipt)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--original-pid',type=int,required=True)
    args=parser.parse_args();config=json.loads(args.config.read_text())
    output=Path(config['output_dir']);isolated=output/'parallel_A10';isolated.mkdir(exist_ok=True)
    lock=(isolated/'.run.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    pid=args.original_pid
    cmdline=Path(f'/proc/{pid}/cmdline').read_bytes().split(b'\0')
    if (not any(x.endswith(b'/hash_all_deepclust.py') for x in cmdline) or
        os.fsencode(str(args.config)) not in cmdline or os.getpgid(pid)!=pid):
        raise ValueError('Original PID/config/process-group identity does not match')
    input_identity=json.loads((output/'input.json').read_text())
    receipts=[json.loads(p.read_text()) for p in sorted((output/'chunks').glob('*.json'))]
    expected=(input_identity['rowgroups']+input_identity['rowgroups_per_chunk']-1)//input_identity['rowgroups_per_chunk']
    if len(receipts)!=expected:raise ValueError('Hashing has not completed')
    start=0
    for receipt in receipts:
        if receipt['source_row_start']!=start:raise ValueError('Nonconsecutive source chunks')
        start+=receipt['rows']
        for a in (20,10):
            if (output/receipt[f'A{a}']['name']).stat().st_size!=32*receipt['rows']:
                raise ValueError('Truncated hash chunk')
    source=pq.ParquetFile(input_identity['source']['path'])
    if start!=sum(source.metadata.row_group(i).num_rows for i in range(input_identity['rowgroups'])):
        raise ValueError('Unexpected row count')
    chunks=isolated/'chunks'
    if not chunks.exists():chunks.symlink_to((output/'chunks').resolve(),target_is_directory=True)
    (isolated/'bin').mkdir(exist_ok=True)
    stopped=threading.Event()
    for sig in (signal.SIGTERM,signal.SIGINT):signal.signal(sig,lambda *_:stopped.set())
    status_path=output/'parallel_sort_status.json'
    def status(state,**extra):
        value=dict(status=state,pid=os.getpid(),original_pid=pid,updated=time.time(),**extra)
        atomic_json(status_path,value);print(json.dumps(value),flush=True)
    handoff=False;last=0
    with ThreadPoolExecutor(max_workers=1) as pool:
        future=pool.submit(sort_final,config,isolated,10,receipts,output/'bin/binary_to_hex',stopped)
        while not (handoff and future.done()):
            if stopped.is_set():raise InterruptedError('Parallel sorter interrupted')
            if future.done():future.result()
            a20=output/'deepclust.all.A20.sha256.sorted.json'
            if a20.exists() and not handoff:
                saved=json.loads(a20.read_text())
                if saved['status']!='complete' or fingerprint(output/'deepclust.all.A20.sha256.sorted.gz')!=saved['output']:
                    stopped.set()
                    raise ValueError('A20 completion receipt is invalid')
                status('handing_off_controller_A20_complete')
                if alive(pid):os.killpg(pid,signal.SIGTERM)
                deadline=time.monotonic()+30
                while alive(pid) and time.monotonic()<deadline:time.sleep(0.25)
                if alive(pid):
                    stopped.set()
                    raise RuntimeError('Original controller did not stop; no A10 promotion attempted')
                handoff=True
            if not handoff and not alive(pid):
                stopped.set();raise RuntimeError('Original controller exited before A20 completed')
            if time.monotonic()-last>=config['heartbeat_seconds']:
                status('A10_complete_waiting_for_A20' if future.done() else
                       'A10_sorting_A20_complete' if handoff else 'A20_and_A10_sorting')
                last=time.monotonic()
            time.sleep(1)
        result=future.result()
    publish(output,isolated,result)
    status('both_sorts_complete_resuming_comparisons')
    command=[sys.executable,'-u',str(Path(__file__).with_name('hash_all_deepclust.py')),
             '--config',str(args.config)]
    child=subprocess.Popen(command)
    atomic_json(output/'comparison_resume.launch.json',dict(pid=child.pid,command=command,started=time.time()))
    rc=child.wait()
    status('complete' if rc==0 else 'comparison_controller_failed',returncode=rc)
    if rc:raise SystemExit(rc)


if __name__=='__main__':main()
