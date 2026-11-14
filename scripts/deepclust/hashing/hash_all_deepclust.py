#!/usr/bin/env python3
"""Resume dual SHA-256 hashing of every Parquet protein, then external sort.

All input paths, columns and resource settings come from an explicit JSON job
configuration. Binary chunk order preserves physical source-row provenance.
No representative extraction or protein deduplication precedes hashing.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
import ctypes
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import selectors
import subprocess
import threading
import time

import pyarrow as pa
import pyarrow.parquet as pq

from scripts.deepclust.hashing.protein_alphabets import alphabet_spec, translation_table

ROOT = Path(__file__).resolve().parents[3]


def atomic_json(path, value):
    temp = path.with_name(path.name+'.partial')
    temp.write_text(json.dumps(value, indent=2)+'\n')
    temp.replace(path)


def fingerprint(path):
    stat = path.stat()
    return dict(path=str(path.resolve()), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def load_native(path):
    lib = ctypes.CDLL(str(path))
    lib.hash_batch.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_uint64,
                              ctypes.c_void_p, ctypes.c_uint64, ctypes.c_uint64,
                              ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
    lib.hash_batch.restype = ctypes.c_int
    lib.hash_error.restype = ctypes.c_char_p
    return lib


def hashes(lib, array, table):
    if array.null_count:
        raise ValueError('Null protein sequence')
    if not (pa.types.is_string(array.type) or pa.types.is_large_string(array.type)):
        raise TypeError('Sequence column must be Arrow string or large_string')
    _, offsets, data = array.buffers()
    a20 = ctypes.create_string_buffer(32*len(array))
    a10 = ctypes.create_string_buffer(32*len(array))
    rc = lib.hash_batch(offsets.address, int(pa.types.is_large_string(array.type)),
                        array.offset, data.address if data else 0, data.size if data else 0,
                        len(array), table, a20, a10)
    if rc:
        raise ValueError(lib.hash_error().decode())
    return a20.raw, a10.raw


def sort_final(config, output, alphabet, shards, helper, stop):
    final = output/f'deepclust.all.A{alphabet}.sha256.sorted.gz'
    receipt = final.with_suffix('.json')
    identity = dict(alphabet=alphabet, encoding=alphabet_spec(alphabet),
                    chunks=len(shards), sequences=sum(x['rows'] for x in shards))
    if receipt.exists():
        saved = json.loads(receipt.read_text())
        if saved['input'] != identity or fingerprint(final) != saved['output']:
            raise ValueError('Sorted output identity changed')
        return saved
    partial = final.with_name(final.name+'.partial')
    scratch = Path(config['scratch_dir'])/f'sort.A{alphabet}'
    scratch.mkdir(parents=True, exist_ok=True)
    # Only this job owns this directory; preserve it on errors for inspection.
    wrapper = output/'bin'/'sort-zstd'
    import shlex
    wrapper.write_text('#!/bin/sh\nexec '+shlex.quote(config['zstd'])+' -q -1 "$@"\n')
    wrapper.chmod(0o700)
    processes=[]
    try:
        with (output/f'sort.A{alphabet}.log').open('ab') as log, partial.open('wb') as sink:
            cat = subprocess.Popen([config['cat'], '--', *[str(output/x[f'A{alphabet}']['name']) for x in shards]],
                                   stdout=subprocess.PIPE, stderr=log); processes.append(cat)
            decode = subprocess.Popen([str(helper)], stdin=cat.stdout, stdout=subprocess.PIPE, stderr=log)
            processes.append(decode); cat.stdout.close()
            sort = subprocess.Popen([config['sort'], '-u', '-S', config['sort_memory'],
                                     '--parallel='+str(config['sort_threads']), '-T', str(scratch),
                                     '--compress-program='+str(wrapper)], stdin=decode.stdout,
                                    stdout=subprocess.PIPE, stderr=log, env=dict(os.environ, LC_ALL='C'))
            processes.append(sort); decode.stdout.close()
            compress = subprocess.Popen([config['pigz'], '-'+str(config['gzip_level']),
                                          '-p', str(config['compression_threads'])],
                                         stdin=subprocess.PIPE, stdout=sink, stderr=log)
            processes.append(compress)
            unique=0; digest=hashlib.sha256(); last=time.monotonic()
            selector=selectors.DefaultSelector();selector.register(sort.stdout,selectors.EVENT_READ)
            while True:
                if stop.is_set():
                    raise InterruptedError('Sort interrupted; hashing chunks remain reusable')
                if time.monotonic()-last >= config['heartbeat_seconds']:
                    atomic_json(output/'sort_status.json', dict(alphabet=alphabet, unique_hashes_written=unique,
                                                                updated=time.time(), status='sorting'))
                    last=time.monotonic()
                if not selector.select(timeout=1):continue
                block=sort.stdout.read1(4<<20)
                if not block:break
                unique += block.count(b'\n'); digest.update(block); compress.stdin.write(block)
            selector.close()
            sort.stdout.close(); compress.stdin.close()
            codes=[p.wait() for p in reversed(processes)]
            if any(codes): raise RuntimeError(f'Sort pipeline failed: {codes}; see sort log')
        if not unique or unique > identity['sequences']: raise ValueError('Invalid sorted hash count')
        partial.replace(final)
        result=dict(status='complete', input=identity, output=fingerprint(final),
                    unique_hashes=unique, text_sha256=digest.hexdigest(), completed=time.time(),
                    format='LC_ALL=C sorted unique lowercase SHA-256 hex; one per line; gzip')
        atomic_json(receipt,result)
        shutil.rmtree(scratch)
        return result
    finally:
        for p in processes:
            if p.poll() is None:p.terminate()
        for p in processes:p.wait()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args(); config=json.loads(args.config.read_text())
    for key in ('workers','rowgroups_per_chunk','batch_size','heartbeat_seconds','sort_threads','compression_threads'):
        if config[key] <= 0:raise ValueError(key+' must be positive')
    source=Path(config['parquet']).resolve(strict=True); output=Path(config['output_dir']).resolve()
    output.mkdir(parents=True,exist_ok=True); (output/'chunks').mkdir(exist_ok=True)
    (output/'bin').mkdir(exist_ok=True)
    lock=(output/'.run.lock').open('a'); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    parquet=pq.ParquetFile(source)
    stop_rg=config.get('stop_rowgroup',parquet.metadata.num_row_groups)
    if not 0 < stop_rg <= parquet.metadata.num_row_groups:raise ValueError('Invalid stop_rowgroup')
    cpp=ROOT/'src/deepclust/parquet_sha256.cpp'
    identity=dict(source=fingerprint(source), sequence_column=config['sequence_column'],
                  rowgroups=stop_rg, rowgroups_per_chunk=config['rowgroups_per_chunk'],
                  encoding={str(a):alphabet_spec(a) for a in (20,10)},
                  native_source_sha256=hashlib.sha256(cpp.read_bytes()).hexdigest())
    manifest=output/'input.json'
    if manifest.exists() and json.loads(manifest.read_text())!=identity:
        raise ValueError('Input/encoding/chunk identity changed; use a new output directory')
    atomic_json(manifest,identity); atomic_json(output/'job_config.json',config)
    references={}
    for alphabet,reference in config.get('compare_references',{}).items():
        directory=Path(reference['index_dir']).resolve(strict=True)
        saved=json.loads((directory/'manifest.json').read_text())
        if saved.get('alphabet',20)!=int(alphabet):raise ValueError('Reference alphabet mismatch')
        binary=directory/'hashes.bin'
        if binary.stat().st_size!=32*saved['unique_hashes']:raise ValueError('Reference size mismatch')
        references[alphabet]=dict(label=reference['label'],binary=fingerprint(binary),manifest=saved)
    reference_receipt=output/'comparison_references.json'
    if reference_receipt.exists() and json.loads(reference_receipt.read_text())!=references:
        raise ValueError('Comparison references changed; preserve the original job configuration')
    atomic_json(reference_receipt,references)
    library=output/'bin'/'parquet_sha256.so'; helper=output/'bin'/'binary_to_hex'
    if not library.exists():
        subprocess.run([config['cxx'],'-O3','-std=c++17','-static-libstdc++','-static-libgcc',
                        '-shared','-fPIC',str(cpp),'-lcrypto','-o',str(library)],check=True)
    if not helper.exists():
        subprocess.run([config['cxx'],'-O3','-std=c++17','-static-libstdc++','-static-libgcc',
                        '-DBINARY_TO_HEX',str(cpp),'-lcrypto','-o',str(helper)],check=True)
    lib=load_native(library); table=ctypes.create_string_buffer(translation_table(10))
    starts=[0]
    for i in range(stop_rg):starts.append(starts[-1]+parquet.metadata.row_group(i).num_rows)
    chunks=[(i,start,min(start+config['rowgroups_per_chunk'],stop_rg)) for i,start in
            enumerate(range(0,stop_rg,config['rowgroups_per_chunk']))]
    completed={}; mutex=threading.Lock(); live={}; stop=threading.Event(); local=threading.local()
    import signal
    for sig in (signal.SIGINT,signal.SIGTERM):signal.signal(sig,lambda *_:stop.set())
    for i,start,end in chunks:
        receipt=output/'chunks'/f'{i:06d}.json'
        if receipt.exists():
            saved=json.loads(receipt.read_text())
            if saved['rowgroups']!=[start,end] or saved['rows']!=starts[end]-starts[start]:
                raise ValueError('Chunk receipt range mismatch')
            for a in (20,10):
                f=output/saved[f'A{a}']['name']
                if f.stat().st_size!=32*saved['rows']:raise ValueError('Truncated completed chunk')
            completed[i]=saved
    def work(chunk):
        i,start,end=chunk
        if not hasattr(local,'parquet'):local.parquet=pq.ParquetFile(source)
        paths={a:output/'chunks'/f'{i:06d}.A{a}.bin' for a in (20,10)}
        partials={a:p.with_suffix('.bin.partial') for a,p in paths.items()}
        rows=0; checks={a:hashlib.sha256() for a in paths}; begin=time.monotonic()
        with partials[20].open('wb') as f20,partials[10].open('wb') as f10:
            for rg in range(start,end):
                if stop.is_set():return None
                for batch in local.parquet.iter_batches(row_groups=[rg],columns=[config['sequence_column']],
                                                       batch_size=config['batch_size'],use_threads=False):
                    h20,h10=hashes(lib,batch.column(0),table)
                    f20.write(h20); f10.write(h10); checks[20].update(h20);checks[10].update(h10)
                    rows+=len(batch)
                with mutex:live[i]=rows
        if rows!=starts[end]-starts[start]:raise ValueError('Chunk row count mismatch')
        result=dict(rows=rows,rowgroups=[start,end],source_row_start=starts[start],
                    seconds=time.monotonic()-begin)
        for a,p in paths.items():
            partials[a].replace(p)
            result[f'A{a}']=dict(name=str(p.relative_to(output)),bytes=p.stat().st_size,
                                  sha256=checks[a].hexdigest())
        atomic_json(output/'chunks'/f'{i:06d}.json',result)
        with mutex:live.pop(i,None)
        return i,result
    begin=time.monotonic(); initially=sum(x['rows'] for x in completed.values())
    def status(state):
        committed=sum(x['rows'] for x in completed.values())
        with mutex:inflight=sum(live.values())
        elapsed=time.monotonic()-begin; rate=(committed+inflight-initially)/elapsed if elapsed else 0
        data=dict(status=state,pid=os.getpid(),updated=time.time(),chunks_complete=len(completed),
                  chunks_total=len(chunks),rows_complete=committed,rows_in_flight=inflight,
                  rows_total=starts[-1],rows_per_second=rate,
                  estimated_remaining_seconds=(starts[-1]-committed-inflight)/rate if rate else None)
        atomic_json(output/'status.json',data);print(json.dumps(data),flush=True)
    try:
        remaining=iter(x for x in chunks if x[0] not in completed)
        with ThreadPoolExecutor(max_workers=config['workers']) as pool:
            pending=set()
            def fill():
                while len(pending)<config['workers'] and not stop.is_set():
                    item=next(remaining,None)
                    if item is None:break
                    pending.add(pool.submit(work,item))
            fill(); last=time.monotonic();status('hashing')
            while pending:
                ready,_=wait(pending,timeout=config['heartbeat_seconds'],return_when=FIRST_COMPLETED)
                for future in ready:
                    pending.remove(future)
                    try:result=future.result()
                    except BaseException:stop.set();raise
                    if result:completed[result[0]]=result[1]
                fill()
                if time.monotonic()-last>=config['heartbeat_seconds']:
                    status('hashing');last=time.monotonic()
        if stop.is_set():status('interrupted');return
        if fingerprint(source)!=identity['source']:raise ValueError('Source changed during hashing')
        status('hashes_complete')
        if config['sort_final']:
            shards=[completed[i] for i,_,_ in chunks]
            sorted_results={}
            for alphabet in (20,10):
                status(f'sorting_A{alphabet}')
                sorted_results[str(alphabet)]=sort_final(config,output,alphabet,shards,helper,stop)
            if references:
                overlap=output/'bin'/'hash_set_overlap'
                subprocess.run([config['cxx'],'-O3','-std=c++17','-static-libstdc++','-static-libgcc',
                                str(ROOT/'src/deepclust/hash_set_overlap.cpp'),'-lz','-lcrypto','-o',str(overlap)],check=True)
                for alphabet,reference in references.items():
                    status(f'comparing_A{alphabet}_with_{reference["label"]}')
                    result=output/f'comparison.A{alphabet}.json'
                    if result.exists():continue
                    binary=Path(reference['binary']['path'])
                    if fingerprint(binary)!=reference['binary']:raise ValueError('Reference binary changed')
                    temporary=result.with_suffix('.json.partial')
                    subprocess.run([str(overlap),str(output/f'deepclust.all.A{alphabet}.sha256.sorted.gz'),
                                    str(binary),str(temporary),str(output/f'comparison.A{alphabet}.progress.json')],check=True)
                    checked=json.loads(temporary.read_text())
                    if (checked['query_unique_hashes']!=sorted_results[alphabet]['unique_hashes'] or
                        checked['query_text_sha256']!=sorted_results[alphabet]['text_sha256'] or
                        checked['reference_unique_hashes']!=reference['manifest']['unique_hashes'] or
                        fingerprint(binary)!=reference['binary']):raise ValueError('Comparison validation failed')
                    checked['reference_label']=reference['label']
                    checked['counting_unit']='distinct whole-sequence SHA-256 hashes, not accession rows'
                    atomic_json(result,checked)
        status('complete')
    except BaseException:
        stop.set();status('failed');raise


if __name__=='__main__':main()
