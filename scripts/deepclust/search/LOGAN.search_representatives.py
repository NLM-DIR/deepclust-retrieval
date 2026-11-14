#!/usr/bin/env python3
"""Wait for a validated representative BLAST database and run DIAMOND."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting

import argparse
import hashlib
import json
import math
from pathlib import Path
import shlex
import subprocess
import time
from datetime import datetime, timezone


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--query', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=default_value(__file__, 'threads'))
    parser.add_argument('--diamond', type=Path, required=True)
    parser.add_argument('--evalue',type=float,default=default_value(__file__,'evalue'))
    parser.add_argument('--max-target-seqs',type=int,default=default_value(__file__,'max_target_seqs'))
    parser.add_argument('--max-hsps',type=int,default=default_value(__file__,'max_hsps'))
    parser.add_argument('--sensitivity',choices=['fast','mid-sensitive','sensitive','more-sensitive','very-sensitive','ultra-sensitive'],default=default_value(__file__,'sensitivity'))
    parser.add_argument('--ranking',action=argparse.BooleanOptionalAction,default=default_value(__file__,'ranking'),help='Enable adaptive ranking; --no-ranking disables it')
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be positive')
    if not math.isfinite(args.evalue) or args.evalue <= 0:
        parser.error('--evalue must be finite and positive')
    args.output_dir.mkdir(parents=True, exist_ok=False)
    scratch = args.output_dir / 'scratch'
    scratch.mkdir()
    state_path = args.output_dir / 'search.json'
    state = {'status': 'waiting_for_validated_database',
             'started_utc': datetime.now(timezone.utc).isoformat(),
             'query': str(args.query.resolve()),
             'query_sha256': hashlib.sha256(args.query.read_bytes()).hexdigest(),
             'threads': args.threads, 'evalue': args.evalue,
             'max_target_seqs': args.max_target_seqs, 'max_hsps': args.max_hsps,'sensitivity':args.sensitivity,
             'no_ranking':not args.ranking}

    def save():
        temporary = state_path.with_suffix('.json.tmp')
        temporary.write_text(json.dumps(state, indent=2) + '\n')
        temporary.replace(state_path)

    save()
    try:
        while True:
            reconstruction = json.loads((args.root / 'reconstruction.json').read_text())
            if reconstruction['status'] == 'failed':
                raise RuntimeError(f'Database reconstruction failed: {reconstruction.get("error")}')
            if reconstruction['status'] == 'complete':
                break
            time.sleep(15)
        fields = ['qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen',
                  'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore',
                  'qlen', 'slen', 'qcovhsp', 'scovhsp']
        output = args.output_dir / 'all_hits.tsv'
        command = [str(args.diamond), 'blastp', '--db', reconstruction['database_prefix'],
                   '--query', str(args.query), '--threads', str(args.threads),
                   '--'+args.sensitivity, '--evalue', str(args.evalue), '--max-target-seqs', str(args.max_target_seqs),
                   '--max-hsps', str(args.max_hsps), '--tmpdir', str(scratch), '--out', str(output),
                   '--outfmt', '6', *fields]
        if not args.ranking:
            command.insert(2,'--no-ranking')
        (args.output_dir / 'command.sh').write_text(shlex.join(command) + '\n')
        state.update(status='running', command=command, columns=fields,
                     search_started_utc=datetime.now(timezone.utc).isoformat())
        save()
        with (args.output_dir / 'diamond.log').open('w') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        subjects = set()
        count = 0
        digest = hashlib.sha256()
        with output.open('rb') as handle:
            for line in handle:
                digest.update(line)
                row = line.decode().rstrip('\n').split('\t')
                if len(row) != len(fields):
                    raise ValueError(f'Invalid output row: {row}')
                evalue=float(row[10]);coverage=[float(row[14]),float(row[15])]
                if (not math.isfinite(evalue) or not 0 <= evalue <= args.evalue
                    or any(not math.isfinite(v) or not 0 <= v <= 100 for v in coverage)
                    or int(row[12]) <= 0 or int(row[13]) <= 0):
                    raise ValueError(f'Invalid output row: {row}')
                subjects.add(row[1])
                count += 1
        state.update(status='complete', alignment_rows=count,
                     distinct_subjects=len(subjects), output_sha256=digest.hexdigest(),
                     completed_utc=datetime.now(timezone.utc).isoformat())
        save()
        print(json.dumps(state, indent=2), flush=True)
    except Exception as error:
        state.update(status='failed', error=str(error))
        save()
        raise


if __name__ == '__main__':
    main()
