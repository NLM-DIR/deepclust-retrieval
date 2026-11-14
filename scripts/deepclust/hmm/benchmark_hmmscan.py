#!/usr/bin/env python3
"""Bounded farm benchmark of hmmscan threading and model placement, without FASTA files."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import tempfile
import time


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sample(cfg):
    records = []; provenance = []
    for volume in cfg['sample_volumes']:
        proc = subprocess.Popen([cfg['blastdbcmd'], '-db', volume, '-entry', 'all', '-outfmt', '%f'],
                                stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        current = []; count = 0
        try:
            for line in proc.stdout:
                if line.startswith(b'>') and current:
                    seq = b''.join(current[1:]).replace(b'\n', b'').replace(b'\r', b'')
                    if len(seq) <= cfg['length_limit']:
                        records.append(b''.join(current)); count += 1
                    if count == cfg['records_per_volume']:
                        break
                    current = []
                current.append(line)
        finally:
            proc.stdout.close()
            if proc.poll() is None: proc.terminate()
            proc.wait()
        if count != cfg['records_per_volume']:
            raise ValueError('Insufficient sample records')
        provenance.append(dict(volume=volume, sampled_records=count))
    controls = subprocess.check_output([cfg['hmmemit'], '-c', cfg['model']])
    data = b''.join(records) + controls
    return data, provenance, sum(line.startswith(b'>') for line in controls.splitlines())


def canonical(path):
    lines = []
    for line in path.read_text().splitlines():
        if line.strip() and not line.startswith('#'): lines.append(' '.join(line.split()))
    return '\n'.join(sorted(lines)).encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--config', required=True)
    cfg = json.loads(Path(parser.parse_args().config).read_text())
    out = Path(cfg['output']); out.mkdir(exist_ok=False)
    data, provenance, controls = sample(cfg)
    result = dict(status='running', host=socket.getfqdn(), sample_records=sum(p['sampled_records'] for p in provenance),
                  consensus_controls=controls, sample_bytes=len(data), sample_sha256=digest(data),
                  sources=provenance, configuration=cfg, cases=[])
    with tempfile.TemporaryDirectory(prefix='hmmscan-benchmark-', dir=os.environ[cfg['scratch_env']]) as tmp:
        local = Path(tmp) / 'model.hmm'
        for suffix in ['', '.h3m', '.h3i', '.h3f', '.h3p']:
            source = Path(cfg['model'] + suffix); target = Path(str(local) + suffix)
            shutil.copyfile(source, target)
            if digest(source.read_bytes()) != digest(target.read_bytes()): raise ValueError('Staging checksum mismatch')
        baseline = None
        for repeat in range(cfg['repeats']):
            for case in cfg['cases']:
                name = f"{case['name']}.{repeat + 1}"; model = local if case['placement'] == 'local' else Path(cfg['model'])
                hits = out / (name + '.hits.tbl'); domains = out / (name + '.domains.tbl')
                resources = out / (name + '.resources.txt')
                cmd = [cfg['time'], '-v', '-o', str(resources), cfg['hmmscan'], '--qformat', 'fasta',
                       '--cpu', str(case['cpu']), '-Z', str(cfg['model_count']), '--cut_ga', '--noali',
                       '--tblout', str(hits), '--domtblout', str(domains), '-o', '/dev/null', str(model), '-']
                start = time.monotonic(); run = subprocess.run(cmd, input=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                elapsed = time.monotonic() - start
                if run.returncode: raise RuntimeError(run.stderr.decode(errors='replace'))
                normalized = [canonical(hits), canonical(domains)]
                if baseline is None: baseline = normalized
                identical = normalized == baseline
                if not identical: raise ValueError('Hit or domain records differ from baseline')
                result['cases'].append(dict(name=name, cpu=case['cpu'], placement=case['placement'], seconds=elapsed,
                                           proteins_per_second=(result['sample_records'] + controls) / elapsed,
                                           identical_to_baseline=identical,
                                           hits=len(normalized[0].splitlines()), domains=len(normalized[1].splitlines()),
                                           hits_sha256=digest(normalized[0]), domains_sha256=digest(normalized[1])))
                (out/'receipt.json').write_text(json.dumps(result, indent=2)+'\n')
                print(json.dumps(result['cases'][-1]), flush=True)
    result['status'] = 'complete'; result['temporary_model_files_removed'] = True
    (out/'receipt.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__': main()
