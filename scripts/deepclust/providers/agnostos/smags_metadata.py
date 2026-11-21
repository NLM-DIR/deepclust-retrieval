"""Exact SMAGs GFF relationships for AGNOSTOS Tara protein IDs.

The source archive is permanent. No nucleotide download or translation is done
here. GFF feature ends are NOT full contig lengths.
"""
if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))

import argparse
from contextlib import closing
import fcntl
import json
from pathlib import Path
import re
import sqlite3
import tarfile
import time
from urllib.parse import unquote

from scripts.deepclust.common.nucleotide_common import now, write_json


def native_id(protein):
    match = re.fullmatch(r'AGNOSTOS_(mRNA\.(TARA_[A-Z]+_\d+_MAG_\d+)_\d+\.\d+\.\d+)_assembled_CDS', protein)
    return (match[1], match[2]) if match else None


def parse_row(line):
    if line.startswith('#') or not line.strip():
        return None
    fields = line.rstrip('\r\n').split('\t')
    if len(fields) != 9:
        raise ValueError('Malformed GFF row')
    if fields[2] != 'mRNA':
        return None
    attributes = dict(part.split('=', 1) for part in fields[8].split(';') if '=' in part)
    if not attributes.get('ID'):
        raise ValueError('GFF mRNA missing ID')
    start, end = int(fields[3]), int(fields[4])
    if start < 1 or end < start:
        raise ValueError('Invalid GFF coordinates')
    return unquote(attributes['ID']), unquote(fields[0]), start, end, fields[6]


def build(config):
    from scripts.deepclust.providers.agnostos.agnostos_source_contigs import fetch
    cache, destination = Path(config['cache']), Path(config['index'])
    cache.mkdir(parents=True, exist_ok=True)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with Path(str(destination)+'.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if destination.exists():
            with closing(sqlite3.connect(destination.resolve().as_uri()+'?mode=ro', uri=True)) as db:
                saved = json.loads(db.execute("SELECT value FROM metadata WHERE key='config'").fetchone()[0])
                if saved != config or db.execute("SELECT value FROM metadata WHERE key='complete'").fetchone() != ('1',):
                    raise ValueError('Existing index is incompatible or incomplete')
            return
        archive = fetch(cache, config['archive_url'], expected_bytes=config['archive_bytes'])
        if config.get('archive_md5'):
            receipt = json.loads(Path(str(archive)+'.json').read_text())
            if receipt['md5'] != config['archive_md5']:
                raise ValueError('Published SMAGs archive checksum mismatch')
        partial = Path(str(destination)+'.building')
        db = sqlite3.connect(partial)
        db.execute('PRAGMA temp_store=MEMORY')
        db.execute('PRAGMA cache_size=-'+str(int(config['sqlite_cache_kib'])))
        db.execute('CREATE TABLE IF NOT EXISTS metadata(key TEXT PRIMARY KEY,value TEXT) WITHOUT ROWID')
        db.execute('CREATE TABLE IF NOT EXISTS links(gene_id TEXT,contig_id TEXT,start INTEGER,end INTEGER,strand TEXT,'
                   'PRIMARY KEY(gene_id,contig_id,start,end,strand)) WITHOUT ROWID')
        old = db.execute("SELECT value FROM metadata WHERE key='config'").fetchone()
        if old and json.loads(old[0]) != config:
            db.close()
            raise ValueError('Partial index configuration changed')
        db.execute('INSERT OR REPLACE INTO metadata VALUES (?,?)', ('config', json.dumps(config, sort_keys=True)))
        previous = db.execute("SELECT value FROM metadata WHERE key='checkpoint'").fetchone()
        checkpoint = json.loads(previous[0]) if previous else dict(line=0, mrna_rows=0)
        db.commit()
        batch, count, last = [], checkpoint['mrna_rows'], time.monotonic()
        def flush(number):
            with db:
                db.executemany('INSERT OR IGNORE INTO links VALUES (?,?,?,?,?)', batch)
                db.execute('INSERT OR REPLACE INTO metadata VALUES (?,?)',
                           ('checkpoint', json.dumps(dict(line=number, mrna_rows=count))))
            batch.clear()
        try:
            seen = False
            with tarfile.open(archive, 'r|gz') as tar:
                for member in tar:
                    if member.name != config['archive_member']:
                        continue
                    if seen or not member.isfile() or member.size != config['gff_bytes']:
                        raise ValueError('Unexpected GFF archive member')
                    seen = True
                    with tar.extractfile(member) as handle:
                        for number, line in enumerate(handle, 1):
                            if number <= checkpoint['line']:
                                continue
                            row = parse_row(line.decode('utf-8'))
                            if row:
                                batch.append(row); count += 1
                            if len(batch) >= config['batch_rows']:
                                flush(number)
                            if time.monotonic()-last >= config['progress_seconds']:
                                status = dict(status='indexing', lines=number, mrna_rows=count, updated=now())
                                write_json(Path(str(destination)+'.status.json'), status)
                                print(json.dumps(status), flush=True); last = time.monotonic()
                        flush(number)
            if not seen:
                raise ValueError('Expected GFF absent from archive')
            unique = db.execute('SELECT COUNT(*) FROM links').fetchone()[0]
            with db:
                db.execute("INSERT OR REPLACE INTO metadata VALUES ('complete','1')")
            db.close()
            partial.replace(destination)
            receipt = dict(status='complete', input_mrna_rows=count, unique_relationships=unique,
                           duplicate_rows=count-unique, lines=number, archive=str(archive), config=config,
                           index_bytes=destination.stat().st_size, completed=now(), translation_performed=False)
            write_json(Path(str(destination)+'.complete.json'), receipt)
            write_json(Path(str(destination)+'.status.json'), receipt)
            print(json.dumps(receipt), flush=True)
        except BaseException:
            db.close()
            raise


def lookup(proteins, index):
    """One read-only batch lookup; retain ambiguous gene-to-contig relationships."""
    parsed = {p: native_id(p) for p in proteins}
    parsed = {p: value for p, value in parsed.items() if value}
    result = {p: [] for p in parsed}
    with closing(sqlite3.connect(Path(index).resolve().as_uri()+'?mode=ro', uri=True)) as db:
        if db.execute("SELECT value FROM metadata WHERE key='complete'").fetchone() != ('1',):
            raise ValueError('SMAGs index incomplete')
        config = json.loads(db.execute("SELECT value FROM metadata WHERE key='config'").fetchone()[0])
        db.execute('PRAGMA temp_store=MEMORY')
        db.execute('CREATE TEMP TABLE requested(protein TEXT,gene_id TEXT,assembly TEXT)')
        db.executemany('INSERT INTO requested VALUES (?,?,?)', ((p,*v) for p,v in parsed.items()))
        for p, assembly, gene, contig, start, end, strand in db.execute(
                'SELECT q.protein,q.assembly,l.gene_id,l.contig_id,l.start,l.end,l.strand '
                'FROM requested q JOIN links l ON l.gene_id=q.gene_id'):
            # Do not attach a duplicate short ID from a different genome.
            if not contig.startswith(assembly+'_'):
                continue
            result[p].append(dict(gene_id=gene,contig_id=contig,assembly=assembly,start=start,end=end,
                strand=strand,source_url=config['archive_url'],
                contig_url=config['contigs_url']+assembly+'.fa'))
    return result


def cached_lengths(proteins, path):
    """Read full lengths from verified sequence-cache observations, without DNA IO."""
    result = {}
    with closing(sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro', uri=True)) as db:
        db.execute('PRAGMA temp_store=MEMORY')
        db.execute('CREATE TEMP TABLE requested(protein TEXT PRIMARY KEY)')
        db.executemany('INSERT OR IGNORE INTO requested VALUES (?)', ((p,) for p in proteins))
        for protein, length, payload in db.execute(
                'SELECT m.protein,s.length,m.evidence FROM requested q JOIN mappings m ON m.protein=q.protein '
                'JOIN sequences s ON s.digest=m.digest WHERE m.provider=? AND m.kind=?',
                ('agnostos','full_source_assembly_contig')):
            evidence=json.loads(payload)
            if evidence.get('evidence') != 'SMAGs_v1_exact_GFF_mRNA_ID':
                continue
            key=(protein,evidence['source_contig_id'],evidence['sample_id'])
            if key in result and result[key] != length:
                raise ValueError('Conflicting cached SMAGs full contig lengths')
            result[key]=length
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    args = parser.parse_args()
    build(json.loads(args.config.read_text()))
