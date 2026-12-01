#!/usr/bin/env python3
"""Submit AlphaFold ZIP top models to a specified Foldseek Server database."""
import argparse
import json
import time
import uuid
import zipfile
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen


def get_json(url):
    with urlopen(url, timeout=60) as r:
        return json.load(r)


def submit(base, model, databases, mode):
    boundary = '----foldseek' + uuid.uuid4().hex
    def field(name, value, filename=None):
        header = f'Content-Disposition: form-data; name="{name}"'
        if filename:
            header += f'; filename="{filename}"\r\nContent-Type: application/octet-stream'
        return (f'--{boundary}\r\n{header}\r\n\r\n'.encode() + value + b'\r\n')
    body = (field('q', model, 'model.cif') + field('mode', mode.encode())
            + b''.join(field('database[]', database.encode()) for database in databases)
            + f'--{boundary}--\r\n'.encode())
    request = Request(base.rstrip('/') + '/api/ticket', data=body,
                      headers={'Content-Type': f'multipart/form-data; boundary={boundary}'})
    with urlopen(request, timeout=120) as response:
        return json.load(response)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--zip', type=Path, action='append', required=True)
    p.add_argument('--base-url', required=True)
    p.add_argument('--database', action='append', required=True)
    p.add_argument('--mode', required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--poll-seconds', type=int, required=True)
    p.add_argument('--max-wait-seconds', type=int, required=True)
    a = p.parse_args()
    if a.poll_seconds < 1 or a.max_wait_seconds < 1:
        p.error('poll and wait must be positive')
    with a.output.open('x') as out:
        for path in a.zip:
            with zipfile.ZipFile(path) as z:
                models = [x for x in z.namelist() if x.endswith('_model_0.cif')]
                if len(models) != 1:
                    raise ValueError(f'{path}: expected one top-ranked model')
                model = z.read(models[0])
            ticket = submit(a.base_url, model, a.database, a.mode)
            out.write(json.dumps({'input': str(path), 'ticket': ticket}) + '\n'); out.flush()
            tid = ticket.get('id')
            if not tid:
                raise ValueError(f'No Foldseek ticket ID: {ticket}')
            print(f'{path.name}: ticket {tid}', flush=True)
            deadline = time.monotonic() + a.max_wait_seconds
            while True:
                status = get_json(a.base_url.rstrip('/') + '/api/ticket/' + quote(tid))
                state = status.get('status')
                if state == 'COMPLETE':
                    break
                if state in ('ERROR', 'UNKNOWN') or time.monotonic() >= deadline:
                    raise RuntimeError(f'{tid}: {status}')
                time.sleep(a.poll_seconds)
            result = get_json(a.base_url.rstrip('/') + '/api/result/' + quote(tid) + '/0')
            out.write(json.dumps({'input': str(path), 'database': a.database,
                                  'mode': a.mode, 'ticket_id': tid, 'result': result}) + '\n')
            out.flush()
            print(f'{path.name}: completed', flush=True)


if __name__ == '__main__':
    main()
