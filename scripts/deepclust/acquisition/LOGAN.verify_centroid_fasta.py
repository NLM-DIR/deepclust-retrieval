"""Verify and count the downloaded centroid FASTA by streaming its split zstd parts."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import time


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--wait',action='store_true')
    args=parser.parse_args();root=args.root.resolve();receipt=root/'fasta_verification.json'
    if receipt.exists() and json.loads(receipt.read_text()).get('status')=='complete':
        print('FASTA already verified.',flush=True);return
    state={'status':'waiting_for_verified_parts','started_utc':datetime.now(timezone.utc).isoformat(),'compressed_only':True}
    def save():
        temporary=receipt.with_suffix('.tmp');temporary.write_text(json.dumps(state,indent=2)+'\n');temporary.replace(receipt)
    save()
    while True:
        download=json.loads((root/'download.json').read_text())
        if download['status']=='complete':break
        if not args.wait:raise RuntimeError('Parts are not ready; use --wait')
        time.sleep(10)
    parts=[]
    for name,item in sorted(download['parts'].items()):
        part=root/'downloads'/name
        if item['status']!='verified' or part.stat().st_size!=item['bytes']:raise ValueError('Part differs from verified download: '+name)
        parts.append(part)
    assert len(parts)==5
    source=Path(__file__).resolve().parents[3]/'src/deepclust/fasta_stream_audit.cpp'
    audit=root/'validation/fasta_stream_audit';audit.parent.mkdir(exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17',str(source),'-lcrypto','-o',str(audit)],check=True)
    progress=root/'fasta_stream_counts.json';probes=root/'validation/centroid_first10.faa'
    state['status']='verifying_full_FASTA_stream';save()
    procs=[]
    try:
        with (root/'fasta_verification.log').open('ab') as log:
            cat=subprocess.Popen(['cat',*map(str,parts)],stdout=subprocess.PIPE,stderr=log);procs.append(cat)
            zstd=subprocess.Popen(['zstd','-dc'],stdin=cat.stdout,stdout=subprocess.PIPE,stderr=log);procs.append(zstd);cat.stdout.close()
            scan=subprocess.Popen([str(audit),str(progress),str(probes)],stdin=zstd.stdout,stdout=log,stderr=log);procs.append(scan);zstd.stdout.close()
            codes=[p.wait() for p in reversed(procs)]
        if any(codes):raise RuntimeError('FASTA verification pipeline failed: '+str(codes))
        counts=json.loads(progress.read_text());assert counts['complete']
        if counts['md5']!=download['expected_fasta_md5']:raise ValueError('Uncompressed FASTA differs from publisher MD5')
        state.update(status='complete',counts=counts,publisher_md5_verified=True,zstd_stream_integrity_verified=True,completed_utc=datetime.now(timezone.utc).isoformat(),validation_fasta=str(probes))
        save();print('Full centroid FASTA verified:',counts,flush=True)
    except Exception as exc:
        state.update(status='failed',error=str(exc));save();raise
    finally:
        for p in reversed(procs):
            if p.poll() is None:p.terminate();p.wait()


if __name__=='__main__':main()
