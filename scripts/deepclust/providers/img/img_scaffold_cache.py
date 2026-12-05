"""Release- and taxon-scoped cache of selected, validated full IMG scaffolds."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

import fcntl
import hashlib
from scripts.deepclust.common.fasta_storage import open_source, write_record
import io
import json
from pathlib import Path
import sqlite3
import time

from scripts.deepclust.common.nucleotide_common import fasta_records, validate_nucleotide


class ScaffoldCache:
    def __init__(self, root):
        self.root = Path(root) / 'scaffolds'
        for name in ('objects', 'locks'):
            (self.root / name).mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(self.root / 'cache.sqlite', timeout=120)
        self.db.execute('PRAGMA journal_mode=WAL')
        self.db.executescript('''
            CREATE TABLE IF NOT EXISTS records(
                release TEXT, taxon TEXT, scaffold TEXT, length INTEGER,
                sequence_sha256 TEXT, object_sha256 TEXT, source TEXT,
                evidence TEXT, updated REAL,
                PRIMARY KEY(release,taxon,scaffold));
            CREATE TABLE IF NOT EXISTS links(
                release TEXT, taxon TEXT, gene TEXT, scaffold TEXT, evidence TEXT,
                PRIMARY KEY(release,taxon,gene,scaffold));
            CREATE INDEX IF NOT EXISTS links_gene ON links(release,gene,taxon);
            CREATE TABLE IF NOT EXISTS aliases(
                release TEXT, alias TEXT, taxon TEXT,
                PRIMARY KEY(release,alias,taxon));
            CREATE TABLE IF NOT EXISTS gene_metadata(
                release TEXT,taxon TEXT,gene TEXT,scaffold TEXT,length INTEGER,evidence TEXT,
                PRIMARY KEY(release,taxon,gene,scaffold));
        ''')
        self.db.commit()

    def put(self, release, taxon, scaffold, sequence, expected_length, genes, source, evidence, aliases=()):
        if not release or not str(taxon).isdigit() or not scaffold or any(c.isspace() for c in scaffold):
            raise ValueError('A release, numeric IMG taxon and exact scaffold ID are required')
        sequence = sequence.upper()
        validate_nucleotide(sequence)
        if not expected_length or len(sequence) != int(expected_length):
            raise ValueError('Full scaffold length differs from official scaffold metadata')
        if not genes:
            raise ValueError('No official gene-to-scaffold mapping supplied')
        sequence_sha = hashlib.sha256(sequence.encode()).hexdigest()
        content = ('>' + scaffold + '\n' + '\n'.join(sequence[i:i+80] for i in range(0, len(sequence), 80)) + '\n').encode()
        object_sha = hashlib.sha256(content).hexdigest()
        key = hashlib.sha256(json.dumps([release, str(taxon), scaffold]).encode()).hexdigest()
        with (self.root / 'locks' / (key + '.lock')).open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            old = self.db.execute('SELECT sequence_sha256 FROM records WHERE release=? AND taxon=? AND scaffold=?',
                                  (release, str(taxon), scaffold)).fetchone()
            if old and old[0] != sequence_sha:
                raise ValueError('Conflicting sequence for the same release/taxon/scaffold; use the correct release')
            path = self.root / 'objects' / object_sha
            if path.exists():
                with open_source(path) as handle: data = handle.read()
                if hashlib.sha256(data).hexdigest() != object_sha:
                    raise ValueError('Scaffold cache object checksum mismatch')
            else:
                temp = path.with_suffix('.partial')
                write_record(temp, content)
                temp.replace(path)
            with self.db:
                self.db.execute('INSERT OR IGNORE INTO records VALUES (?,?,?,?,?,?,?,?,?)',
                                (release, str(taxon), scaffold, len(sequence), sequence_sha, object_sha,
                                 source, json.dumps(evidence, sort_keys=True), time.time()))
                for gene in set(genes):
                    self.db.execute('INSERT OR IGNORE INTO links VALUES (?,?,?,?,?)',
                                    (release, str(taxon), gene, scaffold, json.dumps(evidence, sort_keys=True)))
                for alias in set(aliases) | {str(taxon), 'IMG_' + str(taxon)}:
                    self.db.execute('INSERT OR IGNORE INTO aliases VALUES (?,?,?)', (release, alias, str(taxon)))

    def taxa(self, release, alias):
        return {r[0] for r in self.db.execute('SELECT taxon FROM aliases WHERE release=? AND alias=?', (release, alias))}

    def gene_taxa(self, release, gene):
        return {r[0] for r in self.db.execute('SELECT DISTINCT taxon FROM links WHERE release=? AND gene=?', (release, gene))}

    def remember_mapping(self, release, record):
        self.db.execute('INSERT OR REPLACE INTO gene_metadata VALUES (?,?,?,?,?,?)',
            (release,record['taxon'],record['gene'],record['scaffold'],record['length'],json.dumps(record['evidence'],sort_keys=True)))

    def metadata(self, release, taxon, gene):
        rows=self.db.execute('SELECT taxon,scaffold,length,evidence FROM gene_metadata WHERE release=? AND gene=?'+
                             (' AND taxon=?' if taxon else ''),(release,gene,taxon) if taxon else (release,gene)).fetchall()
        return [dict(taxon=t,gene=gene,scaffold=s,length=n,evidence=json.loads(e),url=json.loads(e).get('source','')) for t,s,n,e in rows]

    def get(self, release, taxon, gene):
        rows = self.db.execute('''SELECT r.scaffold,r.length,r.sequence_sha256,r.object_sha256,r.source,l.evidence
            FROM records r JOIN links l USING(release,taxon,scaffold)
            WHERE l.release=? AND l.taxon=? AND l.gene=? ORDER BY r.scaffold''',
                               (release, str(taxon), gene)).fetchall()
        result = []
        for scaffold, length, seq_sha, object_sha, source, evidence in rows:
            path = self.root / 'objects' / object_sha
            if not path.is_file():
                continue
            with open_source(path) as handle:
                content = handle.read()
            if hashlib.sha256(content).hexdigest() != object_sha:
                raise ValueError('Scaffold cache object checksum mismatch')
            records = list(fasta_records(io.StringIO(content.decode())))
            if len(records) != 1 or records[0][0] != scaffold or len(records[0][1]) != length:
                raise ValueError('Cached scaffold identity or full length failed validation')
            sequence = records[0][1]
            if hashlib.sha256(sequence.encode()).hexdigest() != seq_sha:
                raise ValueError('Cached scaffold sequence checksum mismatch')
            result.append(dict(nucleotide_id=scaffold, header=scaffold, sequence=sequence,
                source_url=source, project='IMG_' + str(taxon), source_file_id='IMG_scaffold_export',
                nucleotide_version=release, cache_object=str(path), source_object_sha256=object_sha,
                sequence_kind='full_assembly_contig', evidence=json.loads(evidence)))
        return result
