#!/usr/bin/env python3
"""Save NR volume names and file size/mtime fingerprints for an A20 scan."""
import argparse
import glob
import json
import shlex
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--alias', required=True, type=Path)
p.add_argument('--volumes-output', required=True, type=Path)
p.add_argument('--snapshot-output', required=True, type=Path)
a = p.parse_args()
if a.volumes_output.exists() or a.snapshot_output.exists():
    raise FileExistsError('Refusing to overwrite an output')
lines = [line for line in a.alias.read_text().splitlines() if line.startswith('DBLIST ')]
if len(lines) != 1:
    raise ValueError('Expected one DBLIST')
names = shlex.split(lines[0])[1:]
if not names or len(names) != len(set(names)):
    raise ValueError('Empty or duplicate volume list')
volumes = [str((a.alias.parent / name).resolve()) for name in names]
snapshot = {}
for volume in volumes:
    files = sorted(glob.glob(volume + '.*'))
    if not files:
        raise ValueError('No files for ' + volume)
    snapshot[volume] = []
    for name in files:
        stat = Path(name).stat()
        snapshot[volume].append({'path': name, 'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns})
with a.volumes_output.open('x') as f:
    json.dump(volumes, f, indent=2)
    f.write('\n')
with a.snapshot_output.open('x') as f:
    json.dump(snapshot, f, separators=(',', ':'))
    f.write('\n')
print('Recorded', len(volumes), 'volumes')
