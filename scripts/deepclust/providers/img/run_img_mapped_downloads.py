#!/usr/bin/env python3
"""Download explicit mapped scaffolds in bounded batches without reading a cart."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
from scripts.deepclust.providers.img.download_img_scaffolds import verify_saved
from scripts.deepclust.providers.img.img_missing_fasta import verified_entries,load_report,publish_report,validate_missing
from scripts.deepclust.common.nucleotide_common import write_json, now


def run(cfg):
    root=Path(cfg['output']);root.mkdir(parents=True,exist_ok=True)
    with (root/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        raw=Path(cfg['input']).read_bytes();entries=json.loads(raw)
        if len({(e['taxon'],e['scaffold']) for e in entries})!=len(entries):raise ValueError('Duplicate scaffold input')
        if not 1<=cfg['batch_size']<=cfg['max_batch_size']:raise ValueError('Batch size exceeds explicit configured maximum')
        identity=dict(config=cfg,input_sha256=hashlib.sha256(raw).hexdigest())
        if (root/'request.json').exists():
            if json.loads((root/'request.json').read_text())!=identity:raise ValueError('Frozen input or configuration changed')
        else:write_json(root/'request.json',identity)
        state=dict(started=now(),requested_scaffolds=len(entries),completed_batches=0,completed_scaffolds=0,unavailable_scaffolds=0,processed_scaffolds=0,batch_size=cfg['batch_size'],browser_cart_read=False,browser_cart_mutated=False)
        def report(stage,**extra):
            state.update(stage=stage,updated=now(),**extra);write_json(root/'status.json',state);print(json.dumps(state),flush=True)
        outputs=[]
        try:
            for number,start in enumerate(range(0,len(entries),cfg['batch_size']),1):
                batch=entries[start:start+cfg['batch_size']];out=root/'batches'/('%03d'%number);out.mkdir(parents=True,exist_ok=True)
                snapshot=out/'snapshot.json'
                if snapshot.exists():
                    if json.loads(snapshot.read_text())!=batch:raise ValueError('Frozen batch changed')
                else:write_json(snapshot,batch)
                job=dict(cfg['download'],snapshot=str(snapshot),output=str(out/'download'),selection_source='official_mapping',clear_downloaded_entries=False)
                write_json(out/'config.json',job)
                report('downloading',active_batch=number,active_batch_scaffolds=len(batch),transfer_status=str(Path(job['output'])/'status.json'))
                receipt=Path(job['output'])/'download_verified.json';fasta=Path(job['output'])/'full_scaffolds.fna'
                if receipt.exists():
                    saved=json.loads(receipt.read_text())
                    if hashlib.sha256(fasta.read_bytes()).hexdigest()!=saved['fasta_sha256']:raise ValueError('Completed batch checksum mismatch')
                    available,missing=verified_entries(Path(job['output']),batch);verify_saved(fasta,available)
                else:
                    command=[cfg['python'],str(Path(__file__).with_name('download_img_scaffolds.py')),'--config',str(out/'config.json')]
                    with (out/'worker.log').open('ab') as log:p=subprocess.run(command,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
                    if p.returncode:
                        detail=json.loads((Path(job['output'])/'status.json').read_text());raise RuntimeError(json.dumps(detail))
                    if not receipt.exists():raise ValueError('Child produced no verified DNA receipt')
                    available,missing=verified_entries(Path(job['output']),batch);verify_saved(fasta,available)
                if missing:publish_report(root/'unavailable_scaffolds.tsv',missing.values())
                outputs.append(fasta);state['completed_batches']+=1;state['completed_scaffolds']+=len(available);state['unavailable_scaffolds']+=len(missing);state['processed_scaffolds']+=len(batch);report('batch_complete')
            target=root/'full_scaffolds.fna';temporary=target.with_suffix('.partial');digest=hashlib.sha256()
            with temporary.open('wb') as f:
                for path in outputs:
                    with path.open('rb') as source:
                        for block in iter(lambda:source.read(1024*1024),b''):f.write(block);digest.update(block)
            temporary.replace(target)
            unavailable=set(validate_missing(load_report(root/'unavailable_scaffolds.tsv'),entries))
            if state['completed_scaffolds']+len(unavailable)!=len(entries):raise ValueError('Final DNA and unavailable records do not account for requested scaffolds')
            write_json(root/'completion.json',dict(completed=now(),requested_scaffolds=len(entries),scaffolds=state['completed_scaffolds'],unavailable_scaffolds=state['unavailable_scaffolds'],nucleotides=sum(e['length'] for e in entries if (e['taxon'],e['scaffold']) not in unavailable),fasta_sha256=digest.hexdigest(),browser_cart_read=False,browser_cart_mutated=False));report('complete')
        except Exception as e:
            report('stopped_on_problem',failure=type(e).__name__,detail=str(e));raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();run(json.loads(a.config.read_text()))
