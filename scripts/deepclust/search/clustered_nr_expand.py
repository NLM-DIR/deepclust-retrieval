#!/usr/bin/env python3
"""Expand hit ClusteredNR representatives using SQLite and retrieve NR members."""
import argparse
import csv
import json
from pathlib import Path
import sqlite3
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('hits', 'membership-db', 'nr-db', 'blastdbcmd', 'output-dir'):
        parser.add_argument('--' + name, required=True)
    args = parser.parse_args()
    output = Path(args.output_dir)
    output.mkdir(parents=True, exist_ok=True)
    names = ['membership.tsv', 'members.txt', 'members.faa', 'missing_representatives.txt',
             'missing_members.txt', 'blastdbcmd.log', 'expansion.json']
    if any((output / name).exists() for name in names):
        raise FileExistsError('Output exists; choose an empty output directory')
    with open(args.hits, newline='') as handle:
        rows = csv.DictReader(handle, delimiter='\t')
        if not rows.fieldnames or 'sseqid' not in rows.fieldnames:
            raise ValueError('Representative hits must have an sseqid header')
        representatives = {row['sseqid'] for row in rows}
    db = sqlite3.connect(Path(args.membership_db).resolve().as_uri() + '?mode=ro', uri=True)
    members = set()
    missing_representatives = []
    with (output / 'membership.tsv').open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['representative_accession', 'member_accession'])
        for representative in sorted(representatives):
            cursor = db.execute('SELECT DISTINCT c.member_accession FROM Representative r '
                                'JOIN ClusterInfo c ON c.representative_id=r.id '
                                'WHERE r.accession=? ORDER BY c.member_accession', (representative,))
            count = 0
            for (member,) in cursor:
                writer.writerow((representative, member))
                members.add(member)
                count += 1
            if not count:
                missing_representatives.append(representative)
    db.close()
    (output / 'missing_representatives.txt').write_text(''.join(x + '\n' for x in missing_representatives))
    (output / 'members.txt').write_text(''.join(x + '\n' for x in sorted(members)))
    found = set()
    returncode = 0
    with (output / 'members.faa').open('w') as fasta, (output / 'blastdbcmd.log').open('w') as log:
        if members:
            command = [args.blastdbcmd, '-db', args.nr_db, '-dbtype', 'prot', '-entry_batch',
                       str(output / 'members.txt'), '-target_only', '-outfmt', '%a\t%s']
            proc = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log, text=True)
            for line in proc.stdout:
                accession, sequence = line.rstrip('\n').split('\t', 1)
                if accession not in members or accession in found or not sequence:
                    proc.kill()
                    proc.wait()
                    raise ValueError('Unexpected or duplicate NR accession: ' + accession)
                found.add(accession)
                fasta.write('>' + accession + '\n' + sequence + '\n')
            returncode = proc.wait()
    missing = members - found
    (output / 'missing_members.txt').write_text(''.join(x + '\n' for x in sorted(missing)))
    summary = {'representatives': len(representatives), 'representatives_without_members': len(missing_representatives),
               'distinct_member_accessions': len(members), 'retrieved_members': len(found),
               'missing_members': len(missing), 'blastdbcmd_exit_code': returncode}
    (output / 'expansion.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary))
    if returncode and not missing:
        raise RuntimeError('blastdbcmd failed; inspect blastdbcmd.log')
    if missing_representatives or missing:
        sys.exit(2)


if __name__ == '__main__':
    main()
