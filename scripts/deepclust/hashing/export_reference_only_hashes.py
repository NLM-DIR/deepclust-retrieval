#!/usr/bin/env python3
"""Export sorted reference hashes absent from a sorted DeepClust hash list.

No protein sequences are rehashed. An explicit decoder command can parallelize
gzip reading. Publish only after all pipeline stages and set identities validate.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import selectors
import signal
import subprocess
import threading
import time

from scripts.deepclust.hashing.hash_all_deepclust import atomic_json,fingerprint
from scripts.deepclust.hashing.finish_hash_comparison import validate_result

ROOT=Path(__file__).resolve().parents[3]


def run(config):
    output=Path(config['output_dir']).resolve();output.mkdir(parents=True,exist_ok=True)
    lock=(output/'.run.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    query_receipt=json.loads(Path(config['query_receipt']).read_text())
    query=Path(query_receipt['output']['path'])
    if fingerprint(query)!=query_receipt['output']:raise ValueError('Sorted query fingerprint mismatch')
    directory=Path(config['reference_index']);manifest=json.loads((directory/'manifest.json').read_text())
    if manifest.get('alphabet',20)!=query_receipt['input']['alphabet']:
        raise ValueError('Reference/query alphabet mismatch')
    binary=directory/'hashes.bin';reference=dict(binary=fingerprint(binary),manifest=manifest,label=config['reference_label'])
    if binary.stat().st_size!=32*manifest['unique_hashes']:raise ValueError('Reference binary size mismatch')
    cpp=ROOT/'src/deepclust/hash_set_overlap.cpp'
    identity=dict(query=query_receipt,reference=reference,native_source_sha256=hashlib.sha256(cpp.read_bytes()).hexdigest())
    final=output/'reference_only.sha256.sorted.gz';receipt=output/'counts.json'
    if receipt.exists():
        saved=json.loads(receipt.read_text())
        if saved['input']!=identity or fingerprint(final)!=saved['output']:raise ValueError('Completed output identity mismatch')
        return saved
    identity_path=output/'input.json'
    if identity_path.exists() and json.loads(identity_path.read_text())!=identity:raise ValueError('Input identity changed')
    atomic_json(identity_path,identity)
    helper=output/'hash_reference_only'
    subprocess.run([config['cxx'],'-O3','-std=c++17','-static-libstdc++','-static-libgcc',str(cpp),'-lz','-lcrypto','-o',str(helper)],check=True)
    partial=final.with_name(final.name+'.partial');progress=output/'progress.json';raw=output/'comparison.json.partial'
    decoder_command=[x.replace('{input}',str(query)) for x in config['decoder_command']]
    if not decoder_command or '{input}' not in config['decoder_command']:raise ValueError('Explicit decoder input placeholder required')
    processes=[];stop=threading.Event();started=time.monotonic()
    for sig in (signal.SIGTERM,signal.SIGINT):signal.signal(sig,lambda *_:stop.set())
    def status(state,lines=0):
        value=dict(status=state,pid=os.getpid(),updated=time.time(),reference=config['reference_label'],
                   reference_only_hashes_written=lines,elapsed_seconds=time.monotonic()-started)
        if progress.exists():value['comparison']=json.loads(progress.read_text())
        atomic_json(output/'status.json',value);print(json.dumps(value),flush=True)
    status('starting')
    try:
        with (output/'pipeline.log').open('ab') as log,partial.open('wb') as sink:
            decoder=subprocess.Popen(decoder_command,stdout=subprocess.PIPE,stderr=log);processes.append(decoder)
            compare=subprocess.Popen([str(helper),'-',str(binary),str(raw),str(progress),'-'],stdin=decoder.stdout,
                                     stdout=subprocess.PIPE,stderr=log);processes.append(compare);decoder.stdout.close()
            compress=subprocess.Popen([config['pigz'],'-'+str(config['gzip_level']),'-p',str(config['compression_threads'])],
                                      stdin=subprocess.PIPE,stdout=sink,stderr=log);processes.append(compress)
            selector=selectors.DefaultSelector();selector.register(compare.stdout,selectors.EVENT_READ)
            count=0;digest=hashlib.sha256();last=time.monotonic()
            while True:
                if stop.is_set():raise InterruptedError('Reference-only export interrupted')
                if time.monotonic()-last>=config['heartbeat_seconds']:
                    status('exporting',count);last=time.monotonic()
                if not selector.select(timeout=1):continue
                block=compare.stdout.read1(4<<20)
                if not block:break
                count+=block.count(b'\n');digest.update(block);compress.stdin.write(block)
            selector.close();compare.stdout.close();compress.stdin.close()
            codes=[p.wait() for p in reversed(processes)]
            if any(codes):raise RuntimeError(f'Export pipeline failed {codes}; see pipeline.log')
        result=json.loads(raw.read_text());validate_result(result,query_receipt,reference,binary)
        if fingerprint(query)!=query_receipt['output'] or count!=result['reference_only']:
            raise ValueError('Input changed or exported line count differs from reference-only count')
        partial.replace(final)
        saved=dict(status='complete',input=identity,reference_label=config['reference_label'],
                   counts=result,output=fingerprint(final),output_text_sha256=digest.hexdigest(),
                   output_lines=count,format='Sorted unique lowercase SHA-256 hex, one per line, gzip',
                   completed=time.time())
        atomic_json(receipt,saved);raw.unlink();status('complete',count);return saved
    except BaseException:
        status('failed');raise
    finally:
        for p in processes:
            if p.poll() is None:p.terminate()
        for p in processes:
            try:p.wait(timeout=10)
            except subprocess.TimeoutExpired:p.kill();p.wait()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args()
    config=json.loads(a.config.read_text())
    for key in ('heartbeat_seconds','compression_threads'):
        if config[key]<=0:raise ValueError(key+' must be positive')
    run(config)


if __name__=='__main__':main()
