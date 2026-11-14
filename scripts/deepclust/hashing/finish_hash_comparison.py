#!/usr/bin/env python3
"""Adopt an existing sorted-hash comparison without repeating its computation.

Used when the orchestration controller is retired to cancel a later stage.
The worker PID and Linux start ticks prevent adoption of a reused PID.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import json
from pathlib import Path
import time

from scripts.deepclust.hashing.hash_all_deepclust import atomic_json, fingerprint


def worker_alive(pid, start_ticks):
    try:
        fields=Path(f'/proc/{pid}/stat').read_text().split(') ',1)[1].split()
        return int(fields[19])==start_ticks and fields[0]!='Z'
    except FileNotFoundError:return False


def validate_result(result, sorted_receipt, reference, binary):
    if (result['query_unique_hashes']!=sorted_receipt['unique_hashes'] or
        result['query_text_sha256']!=sorted_receipt['text_sha256'] or
        result['reference_unique_hashes']!=reference['manifest']['unique_hashes'] or
        fingerprint(binary)!=reference['binary']):
        raise ValueError('Comparison result/source identity mismatch')
    q=result['query_unique_hashes'];r=result['reference_unique_hashes'];c=result['common']
    if (not 0<=c<=min(q,r) or result['query_only']!=q-c or
        result['reference_only']!=r-c or result['union']!=q+r-c):
        raise ValueError('Invalid comparison set counts')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--alphabet',type=int,choices=(10,20),required=True)
    p.add_argument('--worker-pid',type=int,required=True)
    p.add_argument('--worker-start-ticks',type=int,required=True)
    p.add_argument('--heartbeat-seconds',type=float,required=True)
    a=p.parse_args()
    if a.heartbeat_seconds<=0:p.error('Heartbeat must be positive')
    output=a.output_dir.resolve(strict=True)
    receipt=json.loads((output/f'deepclust.all.A{a.alphabet}.sha256.sorted.json').read_text())
    query=Path(receipt['output']['path'])
    if fingerprint(query)!=receipt['output']:raise ValueError('Sorted query changed')
    reference=json.loads((output/'comparison_references.json').read_text())[str(a.alphabet)]
    binary=Path(reference['binary']['path'])
    partial=output/f'comparison.A{a.alphabet}.json.partial'
    final=output/f'comparison.A{a.alphabet}.json'
    expected=[str(output/'bin/hash_set_overlap'),str(query),str(binary),str(partial),
              str(output/f'comparison.A{a.alphabet}.progress.json')]
    if worker_alive(a.worker_pid,a.worker_start_ticks):
        actual=Path(f'/proc/{a.worker_pid}/cmdline').read_bytes().rstrip(b'\0').split(b'\0')
        if actual!=[x.encode() for x in expected]:raise ValueError('Worker command mismatch')
    def status(state):
        value=dict(status=state,updated=time.time(),alphabet=a.alphabet,
                   reference=reference['label'],worker_pid=a.worker_pid,
                   A10_cancelled=(output.parent/'A10_cancelled.json').exists())
        atomic_json(output/'status.json',value);print(json.dumps(value),flush=True)
    status(f'comparing_A{a.alphabet}_with_{reference["label"]}')
    try:
        while worker_alive(a.worker_pid,a.worker_start_ticks):
            time.sleep(a.heartbeat_seconds)
            status(f'comparing_A{a.alphabet}_with_{reference["label"]}')
        result=json.loads((final if final.exists() else partial).read_text())
        validate_result(result,receipt,reference,binary)
        if fingerprint(query)!=receipt['output']:raise ValueError('Sorted query changed during comparison')
        result.update(reference_label=reference['label'],
                      counting_unit='distinct whole-sequence SHA-256 hashes, not accession rows')
        atomic_json(final,result)
        status('complete')
    except BaseException:
        status('comparison_failed');raise


if __name__=='__main__':main()
