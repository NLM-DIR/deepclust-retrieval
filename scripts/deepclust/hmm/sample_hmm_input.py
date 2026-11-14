#!/usr/bin/env python3
"""Briefly observe HMMER stdin reads; detach tracer without signalling HMMER."""

import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import re
import signal
import subprocess
import tempfile
import time


def main():
    p=argparse.ArgumentParser();p.add_argument('--table',required=True);p.add_argument('--strace',required=True)
    p.add_argument('--seconds',type=float,required=True);p.add_argument('--scratch',required=True)
    args=p.parse_args();found=[]
    if not 0<args.seconds<=10:p.error('--seconds must be greater than zero and at most ten')
    for path in Path('/proc').glob('[0-9]*'):
        try:
            if (path/'comm').read_text().strip()=='hmmscan' and args.table in (path/'cmdline').read_bytes().decode().split('\0'):
                found.append(int(path.name))
        except (FileNotFoundError,PermissionError,ProcessLookupError):pass
    if len(found)!=1:raise RuntimeError('Expected exactly one matching HMMER process')
    pid=found[0];started=datetime.now(timezone.utc).isoformat()
    with tempfile.TemporaryDirectory(prefix='hmm-input-probe-',dir=args.scratch) as directory:
        trace=Path(directory)/'trace';errors=Path(directory)/'stderr'
        with errors.open('wb') as err:
            tracer=subprocess.Popen([args.strace,'-qq','-p',str(pid),'-e','trace=read','-e','read=0','-s','0','-o',str(trace)],stderr=err)
            try:time.sleep(args.seconds)
            finally:
                if tracer.poll() is None:tracer.send_signal(signal.SIGINT)
                try:tracer.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    tracer.kill();tracer.wait()  # Tracer only; never signal HMMER.
        text=trace.read_text() if trace.exists() else ''
        chunks=[]
        for line in text.splitlines():
            match=re.match(r'^\s*\|\s*[0-9a-f]+\s+((?:[0-9a-f]{2}\s+){1,16})',line)
            if match:chunks.append(bytes.fromhex(match.group(1)))
        data=b''.join(chunks)
        ids=[x.decode() for x in re.findall(rb'>([^\s>]+)[\s]',data)]
        # Confirm attachment was removed and HMMER is still present.
        status=Path(f'/proc/{pid}/status').read_text()
        tracer_pid=int(re.search(r'^TracerPid:\s+(\d+)',status,re.M)[1])
        if tracer_pid:raise RuntimeError('Tracer remains attached')
        print(json.dumps(dict(pid=pid,started=started,finished=datetime.now(timezone.utc).isoformat(),
                              sampled_headers=ids[-5:],header_count=len(ids),stdin_bytes_observed=len(data),tracer_returncode=tracer.returncode,
                              stderr=errors.read_text(),hmmer_still_present=True,tracer_detached=True)),flush=True)


if __name__=='__main__':main()
