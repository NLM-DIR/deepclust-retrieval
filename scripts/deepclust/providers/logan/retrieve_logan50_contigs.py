#!/usr/bin/env python3
"""Read LOGAN50 protein IDs on stdin and write distinct complete v1.0 contigs as FASTA."""
import re
import hashlib
import io
import json
import sqlite3
import subprocess
import sys
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, source_setting
from scripts.deepclust.providers.logan.merc_logan_tblastn import prepare_database


def stream_selected(by_run, base, checkpoint, fasta, mapping):
    """Stream original run archives, retaining only requested complete contigs."""
    import requests
    import zstandard
    identity = hashlib.sha256(json.dumps(by_run, sort_keys=True).encode()).hexdigest()
    db = sqlite3.connect(checkpoint)
    db.execute('CREATE TABLE IF NOT EXISTS metadata (key TEXT PRIMARY KEY, value TEXT)')
    db.execute('CREATE TABLE IF NOT EXISTS contigs (run TEXT, id TEXT, header TEXT, sequence TEXT, PRIMARY KEY(run,id))')
    db.execute('CREATE TABLE IF NOT EXISTS completed (run TEXT PRIMARY KEY, etag TEXT, bytes INTEGER)')
    previous = db.execute("SELECT value FROM metadata WHERE key='identity'").fetchone()
    if previous and previous[0] != identity:
        raise ValueError('Checkpoint belongs to different requested contigs')
    db.execute("INSERT OR IGNORE INTO metadata VALUES ('identity',?)", (identity,))
    db.commit()
    with requests.Session() as session:
        for number, (run, contigs) in enumerate(sorted(by_run.items()), 1):
            if db.execute('SELECT 1 FROM completed WHERE run=?', (run,)).fetchone():
                continue
            url = f'{base.rstrip("/")}/{run}/{run}.contigs.fa.zst'
            with session.get(url, stream=True, timeout=(15, 120)) as response:
                response.raise_for_status()
                size = int(response.headers['Content-Length'])
                etag = response.headers.get('ETag')
                if not etag:
                    raise ValueError('Source has no ETag: ' + run)
                found = {}
                with zstandard.ZstdDecompressor().stream_reader(response.raw, read_across_frames=True) as reader:
                    with io.TextIOWrapper(reader, encoding='utf-8') as lines:
                        header = None
                        sequence = []
                        def retain():
                            if header is not None and header.split()[0] in contigs:
                                identifier = header.split()[0]
                                if identifier in found:
                                    raise ValueError('Duplicate source contig: ' + identifier)
                                found[identifier] = (header, ''.join(sequence))
                        for line in lines:
                            line = line.strip()
                            if line.startswith('>'):
                                retain(); header = line[1:]; sequence = []
                            elif header is not None and header.split()[0] in contigs:
                                sequence.append(line)
                        retain()
                        if response.raw.tell() != size:
                            raise ValueError(f'{run}: incomplete compressed response')
                missing = set(contigs) - set(found)
                if missing or any(not seq for _, seq in found.values()):
                    raise ValueError(f'{run}: missing or empty selected contigs: {sorted(missing)}')
                with db:
                    db.executemany('INSERT INTO contigs VALUES (?,?,?,?)',
                                   [(run, key, header, seq) for key, (header, seq) in found.items()])
                    db.execute('INSERT INTO completed VALUES (?,?,?)', (run, etag, size))
            print('completed', number, '/', len(by_run), run, 'contigs', len(found), flush=True)
    if fasta.exists() or mapping.exists():
        raise FileExistsError('Final FASTA or mapping already exists')
    with fasta.open('x') as fa, mapping.open('x') as mp:
        mp.write('protein_id\tcontig_id\n')
        for run, contigs in sorted(by_run.items()):
            for contig, proteins in sorted(contigs.items()):
                row = db.execute('SELECT header,sequence FROM contigs WHERE run=? AND id=?', (run, contig)).fetchone()
                if row is None:
                    raise ValueError('Missing checkpoint contig: ' + contig)
                fa.write('>' + row[0] + '\n' + row[1] + '\n')
                for protein in proteins:
                    mp.write(protein + '\t' + contig + '\n')
    db.close()


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache', type=Path, required=True, help='LOGAN nucleotide BLAST cache root')
    parser.add_argument('--stream', action='store_true', help='Stream source archives without building databases')
    parser.add_argument('--checkpoint', type=Path)
    parser.add_argument('--fasta', type=Path)
    parser.add_argument('--mapping', type=Path)
    args = parser.parse_args()
    by_run = {}
    for line_number, line in enumerate(sys.stdin, 1):
        protein = line.strip()
        if not protein:
            continue
        match = re.fullmatch(r'((?:SRR|ERR|DRR)[0-9]+)_([0-9]+)_[0-9]+', protein)
        if not match:
            parser.error(f'Invalid LOGAN50 protein ID on line {line_number}: {protein}')
        run, number = match.groups()
        by_run.setdefault(run, {}).setdefault(f'{run}_{number}', []).append(protein)
    base = source_setting(__file__, 'LOGAN_CONTIGS_BASE')
    if args.stream:
        if not all((args.checkpoint, args.fasta, args.mapping)):
            parser.error('--stream requires --checkpoint, --fasta and --mapping')
        stream_selected(by_run, base, args.checkpoint, args.fasta, args.mapping)
        return
    options = SimpleNamespace(cache=args.cache / 'c1.0', existing_contigs=None, verify_cache=False)
    for run, contigs in by_run.items():
        with redirect_stdout(sys.stderr):
            prefix, _, _ = prepare_database(options, run, {}, contigs_base=base)
        subprocess.run(['blastdbcmd', '-db', str(prefix), '-dbtype', 'nucl',
                        '-entry_batch', '-', '-outfmt', '%f'],
                       input='\n'.join(contigs) + '\n', text=True, check=True)


if __name__ == '__main__':
    main()
