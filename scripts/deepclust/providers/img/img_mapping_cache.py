#!/usr/bin/env python3
"""Permanent, provenance-preserving IMG protein-to-nucleotide relationships."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
from collections import defaultdict
import csv
import datetime
import hashlib
import json
from pathlib import Path
import sqlite3

from scripts.deepclust.providers.img.img_scaffold_web import safe_url
from scripts.deepclust.common.nucleotide_common import now, write_json


class MappingCache:
    def __init__(self, path, timeout):
        self.path=Path(path);self.path.parent.mkdir(parents=True,exist_ok=True)
        # Each mapping thread owns a connection. Shutdown closes it only after
        # the thread pool has joined, so close may run on the coordinator thread.
        self.db=sqlite3.connect(self.path,timeout=timeout,check_same_thread=False)
        self.db.row_factory=sqlite3.Row
        self.db.executescript('''
        CREATE TABLE IF NOT EXISTS relationships(
          digest TEXT PRIMARY KEY,provider TEXT,protein TEXT,native TEXT,taxon TEXT,
          contig TEXT,kind TEXT,release TEXT,quality TEXT,length INTEGER,
          evidence_json TEXT,first_seen TEXT,last_seen TEXT);
        CREATE INDEX IF NOT EXISTS relationship_protein ON relationships(provider,protein);
        CREATE INDEX IF NOT EXISTS relationship_native ON relationships(provider,taxon,native);
        CREATE TABLE IF NOT EXISTS complete_lookups(
          taxon TEXT,native TEXT,digest TEXT,source TEXT,links_json TEXT,verified_at TEXT,
          PRIMARY KEY(taxon,native));
        CREATE TABLE IF NOT EXISTS imports(
          sha256 TEXT PRIMARY KEY,path TEXT,provider TEXT,rows_read INTEGER,
          resolved_rows INTEGER,imported_at TEXT);
        CREATE TABLE IF NOT EXISTS protein_annotations(
          digest TEXT PRIMARY KEY,taxon TEXT NOT NULL,native TEXT NOT NULL,
          gene_name TEXT NOT NULL,gene_name_display TEXT NOT NULL,source TEXT NOT NULL,
          evidence_json TEXT NOT NULL,observed_at TEXT NOT NULL);
        CREATE INDEX IF NOT EXISTS annotation_identity ON
          protein_annotations(taxon,native,observed_at);
        CREATE TABLE IF NOT EXISTS protein_taxa(
          protein TEXT,native TEXT,taxon TEXT,source TEXT,evidence_json TEXT,verified_at TEXT,
          PRIMARY KEY(protein,native,taxon,source));
        ''')

    def store_taxon(self, protein, native, taxon, source, evidence):
        if not protein or not native or not str(taxon).isdigit():
            raise ValueError('Taxon observation requires exact protein/native identifiers and numeric taxon')
        with self.db:
            self.db.execute('INSERT INTO protein_taxa VALUES (?,?,?,?,?,?) '
                'ON CONFLICT(protein,native,taxon,source) DO UPDATE SET '
                'evidence_json=excluded.evidence_json,verified_at=excluded.verified_at',
                (protein,native,str(taxon),safe_url(source),json.dumps(evidence,sort_keys=True),now()))

    def taxa(self, protein, native):
        return {row[0] for row in self.db.execute(
            'SELECT taxon FROM protein_taxa WHERE protein=? AND native=?', (protein,native))}

    def store_annotation(self, taxon, native, annotation, source, evidence, observed_at=None):
        """Keep versioned official names independently of scaffold availability."""
        taxon = str(taxon)
        if not taxon.isdigit() or not native or any(c.isspace() for c in native):
            raise ValueError('Annotation requires an exact taxon/native identity')
        values = []
        for field in ('gene_name', 'gene_name_display'):
            value = annotation.get(field) or ''
            if not isinstance(value, str):
                raise ValueError('Protein annotation must be text')
            values.append(value.strip() if value.strip() != '-' else '')
        if not any(values):
            return False  # An empty/missing name never replaces a saved annotation.
        stamp = datetime.datetime.fromisoformat(observed_at or now())
        if stamp.tzinfo is None:
            raise ValueError('Annotation observation time needs an explicit timezone')
        timestamp = stamp.astimezone(datetime.timezone.utc).isoformat()
        body = dict(taxon=taxon,native=native,gene_name=values[0],gene_name_display=values[1],
                    source=safe_url(source),evidence=evidence)
        digest = hashlib.sha256(json.dumps(body,sort_keys=True).encode()).hexdigest()
        with self.db:
            self.db.execute('INSERT INTO protein_annotations VALUES (?,?,?,?,?,?,?,?) '
                'ON CONFLICT(digest) DO UPDATE SET observed_at=MAX(protein_annotations.observed_at,excluded.observed_at)',
                (digest,taxon,native,*values,body['source'],json.dumps(evidence,sort_keys=True),timestamp))
        return True

    def annotation(self, taxon, native):
        row = self.db.execute('SELECT gene_name,gene_name_display,source,observed_at,digest '
            'FROM protein_annotations WHERE taxon=? AND native=? '
            'ORDER BY observed_at DESC,digest DESC LIMIT 1',(str(taxon),native)).fetchone()
        return dict(row) if row else None

    def _record(self, provider, protein, native, taxon, contig, length, kind, release, quality, evidence):
        if not protein or not native or not taxon or not contig or int(length)<=0:
            raise ValueError('Resolved mapping lacks an exact identifier or full record length')
        body=json.dumps(dict(provider=provider,protein=protein,native=native,taxon=taxon,
            contig=contig,length=int(length),kind=kind,release=release,quality=quality,evidence=evidence),sort_keys=True)
        digest=hashlib.sha256(body.encode()).hexdigest();timestamp=now()
        self.db.execute('INSERT INTO relationships VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?) '
            'ON CONFLICT(digest) DO UPDATE SET last_seen=excluded.last_seen',
            (digest,provider,protein,native,taxon,contig,kind,release,quality,int(length),
             json.dumps(evidence,sort_keys=True),timestamp,timestamp))

    def observe(self, provider, protein, native, taxon, contig, length, kind, release, quality, evidence):
        with self.db:self._record(provider,protein,native,taxon,contig,length,kind,release,quality,evidence)

    def remember(self, row, links, source, verified_now=True, evidence_kind=None):
        # Only a full, successfully validated official detail response establishes
        # a complete lookup. Imported partial observations are retained separately.
        if not links or any(not x.get('length') for x in links):
            raise ValueError('Complete lookup has no verified full-length scaffold links')
        identity=sorted({(x['scaffold'],int(x['length'])) for x in links})
        links=[dict(scaffold=x['scaffold'],length=int(x['length']),url=safe_url(x['url'])) for x in links]
        digest=hashlib.sha256(json.dumps(identity).encode()).hexdigest()
        taxon,native=str(row['taxon']),row['native']
        with self.db:
            self.db.execute('BEGIN IMMEDIATE')
            old=self.db.execute('SELECT digest FROM complete_lookups WHERE taxon=? AND native=?',(taxon,native)).fetchone()
            if old and old['digest']!=digest:
                raise ValueError('Conflicting complete IMG protein-to-scaffold relationships')
            for link in links:
                evidence=dict(row,scaffold=link['scaffold'],length=int(link['length']),
                    mapping_evidence=evidence_kind or ('official_detail_response' if verified_now else 'reused_complete_mapping_cache'),
                    mapping_source=safe_url(source),scaffold_source=safe_url(link['url']))
                self._record('IMG',row['protein'],native,taxon,link['scaffold'],link['length'],
                    'original_scaffold','','verified',evidence)
            if verified_now:
                self.db.execute('INSERT INTO complete_lookups VALUES (?,?,?,?,?,?) '
                    'ON CONFLICT(taxon,native) DO UPDATE SET verified_at=excluded.verified_at',
                    (taxon,native,digest,safe_url(source),json.dumps(links),now()))

    def lookup(self, taxon, native):
        r=self.db.execute('SELECT source,links_json FROM complete_lookups WHERE taxon=? AND native=?',
            (str(taxon),native)).fetchone()
        if r:
            result=dict(source=r['source'],links=json.loads(r['links_json']),complete=True)
            annotation=self.annotation(taxon,native)
            if annotation:result['annotation']=annotation
            return result
        rows=self.db.execute("SELECT contig,length,MIN(digest) AS digest FROM relationships "
            "WHERE provider='IMG' AND taxon=? AND native=? AND quality='verified' "
            "AND kind='original_scaffold' GROUP BY contig,length",(str(taxon),native)).fetchall()
        # A single consistent imported relationship is reusable as known evidence,
        # without pretending the old export captured a complete detail response.
        # Multiple/conflicting versioned parents require a fresh official lookup.
        if len(rows)==1:
            r=rows[0];source='img-mapping-cache:sha256:'+r['digest']
            result=dict(source=source,links=[dict(scaffold=r['contig'],length=r['length'],url=source)],complete=False)
            annotation=self.annotation(taxon,native)
            if annotation:result['annotation']=annotation
            return result
        return None

    def stats(self):
        if self.db.in_transaction:return self._stats()
        self.db.execute('BEGIN')
        try:return self._stats()
        finally:self.db.rollback()

    def _stats(self):
        return dict(observations=self.db.execute('SELECT COUNT(*) FROM relationships').fetchone()[0],
            distinct_proteins=self.db.execute('SELECT COUNT(DISTINCT protein) FROM relationships').fetchone()[0],
            verified_proteins=self.db.execute("SELECT COUNT(DISTINCT protein) FROM relationships WHERE quality='verified'").fetchone()[0],
            distinct_links=self.db.execute('SELECT COUNT(*) FROM (SELECT DISTINCT provider,protein,taxon,contig,kind,release,quality FROM relationships)').fetchone()[0],
            complete_native_lookups=self.db.execute('SELECT COUNT(*) FROM complete_lookups').fetchone()[0],
            groups=[dict(r) for r in self.db.execute('SELECT provider,quality,kind,COUNT(*) AS observations,COUNT(DISTINCT protein) AS proteins '
                'FROM relationships GROUP BY provider,quality,kind')])

    def close(self):self.db.close()


def import_file(cache, spec):
    path=Path(spec['path']);digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if cache.db.execute('SELECT 1 FROM imports WHERE sha256=?',(digest,)).fetchone():
        return dict(path=str(path),sha256=digest,already_imported=True)
    counts=dict(rows_read=0,resolved_rows=0);complete=defaultdict(list)
    with path.open() as f:
        rows=(json.loads(line) for line in f if line.strip()) if spec['format']=='jsonl' else csv.DictReader(f,delimiter='\t')
        with cache.db:
            for row in rows:
                counts['rows_read']+=1
                provider=spec['provider'];quality='verified';release='';kind='original_scaffold'
                if spec['format']=='jsonl':
                    protein=row.get('protein');native=row.get('native') or row.get('native_id');taxon=row.get('taxon')
                    contig=row.get('scaffold');length=row.get('length')
                elif provider=='IMG':
                    if row.get('img_status')!='found':continue
                    protein=row.get('member_id') or row.get('protein') or row.get('sseqid')
                    native=row.get('img_native_gene');project=row.get('img_project','')
                    # This is an explicitly stored canonical project namespace,
                    # not a deduction from a protein/scaffold name.
                    taxon=project.removeprefix('IMG_') if project.startswith('IMG_') and project[4:].isdigit() else spec.get('project_taxa',{}).get(project)
                    contig=row.get('img_contig_id');length=row.get('img_contig_length');release=row.get('img_nucleotide_version','')
                    if row.get('imgvr_status')=='legacy_id_candidate':quality='candidate'
                else:
                    if row.get('imgvr_exported')!='1' or not row.get('imgvr_record_id'):continue
                    protein=row.get('member_id') or row.get('sseqid');native=row.get('imgvr_native_gene');taxon=row.get('imgvr_taxon')
                    contig=row['imgvr_record_id'];length=row.get('imgvr_length');release=row.get('imgvr_release','')
                    kind=row.get('imgvr_sequence_kind','unspecified_viral_record')
                    if row.get('imgvr_status')=='legacy_id_candidate' or row.get('imgvr_taxon_ambiguous')=='1' or row.get('imgvr_contig_ambiguous')=='1':quality='candidate'
                if not (protein and native and taxon and contig and length):
                    raise ValueError('Resolved source row could not be normalized; source preserved, import stopped')
                cache._record(provider,protein,native,str(taxon),contig,int(length),kind,release,quality,row)
                counts['resolved_rows']+=1
                if spec.get('complete_online_sets'):
                    complete[(str(taxon),native,protein)].append(row)
    for (taxon,native,protein),rows in complete.items():
        links=[dict(scaffold=r['scaffold'],length=int(r['length']),url=r['scaffold_source']) for r in rows]
        cache.remember(dict(protein=protein,native=native,taxon=taxon),links,rows[0]['mapping_source'])
    with cache.db:
        cache.db.execute('INSERT INTO imports VALUES (?,?,?,?,?,?)',
            (digest,str(path),provider,counts['rows_read'],counts['resolved_rows'],now()))
    return dict(path=str(path),sha256=digest,**counts)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    cfg=json.loads(parser.parse_args().config.read_text());cache=MappingCache(cfg['mapping_cache'],cfg['mapping_cache_timeout_seconds'])
    try:
        imports=[]
        for spec in cfg['inputs']:
            receipt=import_file(cache,spec);imports.append(receipt)
            write_json(cfg['report'],dict(updated=now(),stage='importing',database=cfg['mapping_cache'],imports=imports))
            print(json.dumps(receipt),flush=True)
        write_json(cfg['report'],dict(completed=now(),database=cfg['mapping_cache'],imports=imports,**cache.stats()))
        print(json.dumps(cache.stats()),flush=True)
    finally:cache.close()
