#!/usr/bin/env python3
"""Index original MGYP gene headers from checksum-verified historical exports."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import collections
import fcntl
import hashlib
import json
from pathlib import Path
import re
import sqlite3

from scripts.deepclust.common.nucleotide_common import now,write_json
from scripts.deepclust.common.script_config import ArgumentParser


PRODIGAL=re.compile(r'^>(ERZ\d+)\.(.+)_(\d+)\s+#\s*(\d+)\s*#\s*(\d+)\s*#\s*(-?1)\s*#\s*(.*)$')
FGS=re.compile(r'^>(ERZ\d+)\.(.+)_(\d+)_(\d+)_([+-])(?:\s.*)?$')


def parse_header(header):
    match=PRODIGAL.fullmatch(header)
    if match:
        assembly,contig,gene,start,end,strand,text=match.groups()
        attributes=dict(item.split('=',1) for item in text.split(';') if '=' in item)
        identifier=attributes.get('ID');ordinal=None
        if identifier:
            native=re.fullmatch(r'(\d+)_(\d+)',identifier)
            if not native or native[2]!=gene:raise ValueError('Prodigal gene ID conflicts with FASTA header')
            ordinal=int(native[1])
        caller='Prodigal' if identifier else 'coordinate_header';strand=int(strand)
    else:
        match=FGS.fullmatch(header)
        if not match:raise ValueError('Unsupported legacy gene-header syntax')
        assembly,contig,start,end,strand=match.groups();strand=1 if strand=='+' else -1
        identifier=ordinal=None;attributes={};caller='FragGeneScan'
    start,end=int(start),int(end)
    if not 1<=start<=end:raise ValueError('Invalid original gene coordinates')
    return dict(assembly_accession=assembly,legacy_contig_id=assembly+'.'+contig,
                start=start,end=end,strand=strand,caller=caller,caller_gene_id=identifier,
                caller_sequence_number=ordinal,attributes=attributes,original_header=header)


def split_headers(value):
    if not value.startswith('>'):raise ValueError('Missing original FASTA header marker')
    entries=value.split(',>');entries=[entries[0]]+['>'+part for part in entries[1:]]
    if any(entry.count('>')!=1 for entry in entries):raise ValueError('Unsupported original-header list delimiter')
    return entries


def version_key(release,source):
    return hashlib.sha256(json.dumps([release,source['name'],source['md5']],separators=(',',':')).encode()).hexdigest()


def ingest(scan_path,matches,ids_path,archive_path,cache):
    scan=json.loads(scan_path.read_text());archive=json.loads(archive_path.read_text());source=scan['source'];release=scan['release']
    spec=archive['source'];identity=spec['source']
    if (source['md5'],source['bytes'],source['url'])!=(spec['md5'],identity['bytes'],identity['url']):raise ValueError('Source validation receipts disagree')
    if Path(scan['cached_path']).resolve()!=Path(archive['path']).resolve():raise ValueError('Source archive paths disagree')
    if Path(archive['path']).stat().st_size!=source['bytes'] or scan['scan']['input_bytes']!=source['bytes']:raise ValueError('Source archive size differs')
    request_sha=hashlib.sha256(ids_path.read_bytes()).hexdigest()
    if request_sha!=scan['ids_sha256']:raise ValueError('ID request differs from completed scan')
    ids=set()
    for item in ids_path.read_text().splitlines():
        if not re.fullmatch(r'\d{1,12}',item):raise ValueError('Invalid numeric MGYP ID')
        ids.add('MGYP'+item.zfill(12))
    if len(ids)!=scan['scan']['requested_ids']:raise ValueError('Requested-ID count differs from completed scan')
    filtered_sha=hashlib.sha256(matches.read_bytes()).hexdigest();parser_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    version=version_key(release,source);build=hashlib.sha256((version+request_sha+filtered_sha+parser_sha).encode()).hexdigest()
    cache.mkdir(parents=True,exist_ok=True)
    with (cache/'writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        with sqlite3.connect(cache/'headers.sqlite') as db:
            db.execute('PRAGMA journal_mode=WAL')
            db.executescript('''CREATE TABLE IF NOT EXISTS sources(version TEXT PRIMARY KEY,release TEXT,name TEXT,md5 TEXT,metadata TEXT);
              CREATE TABLE IF NOT EXISTS builds(id TEXT PRIMARY KEY,receipt TEXT);
              CREATE TABLE IF NOT EXISTS headers(version TEXT,protein TEXT,digest TEXT,payload TEXT,PRIMARY KEY(version,protein,digest));
              CREATE TABLE IF NOT EXISTS searched(version TEXT,protein TEXT,locations INTEGER,unparsed INTEGER,PRIMARY KEY(version,protein));
              CREATE TABLE IF NOT EXISTS observations(build TEXT,row_number INTEGER,header_number INTEGER,protein TEXT,digest TEXT,raw_header TEXT,error TEXT,PRIMARY KEY(build,row_number,header_number));''')
            prior=db.execute('SELECT receipt FROM builds WHERE id=?',(build,)).fetchone()
            if prior:return json.loads(prior[0])
            locations=collections.Counter();digests=collections.defaultdict(set);failures=collections.Counter();rows=entries=0
            db.execute('INSERT OR IGNORE INTO sources VALUES (?,?,?,?,?)',(version,release,source['name'],source['md5'],json.dumps(source)))
            with matches.open() as inp:
                for row_number,line in enumerate(inp,1):
                    protein,value=line.rstrip('\n').split('\t',1);rows+=1
                    if protein not in ids:raise ValueError('Unexpected protein in filtered source')
                    for header_number,header in enumerate(split_headers(value)):
                        entries+=1;digest=hashlib.sha256(header.encode()).hexdigest();error=None
                        try:
                            payload=parse_header(header);payload.update(protein_id=protein,release=release,source_version=version,source_url=source['url'],source_md5=source['md5'])
                            db.execute('INSERT OR REPLACE INTO headers VALUES (?,?,?,?)',(version,protein,digest,json.dumps(payload)))
                            locations[protein]+=1;digests[protein].add(digest)
                        except ValueError as exc:error=str(exc);failures[protein]+=1
                        db.execute('INSERT INTO observations VALUES (?,?,?,?,?,?,?)',(build,row_number,header_number,protein,digest,header,error))
            if rows!=scan['scan']['matched_rows']:raise ValueError('Filtered row count differs from completed source scan')
            db.executemany('INSERT OR REPLACE INTO searched VALUES (?,?,?,?)',[(version,p,len(digests[p]),failures[p]) for p in sorted(ids)])
            receipt=dict(completed=now(),release=release,source=source,source_version=version,requested=len(ids),matched_source_rows=rows,header_observations=entries,parsed_observations=sum(locations.values()),distinct_locations=sum(map(len,digests.values())),unparsed_observations=sum(failures.values()),proteins_with_parsed_headers=len(locations),scan_receipt=str(scan_path.resolve()),filtered_sha256=filtered_sha,ids_sha256=request_sha,archive_sha256=archive['sha256'],parser_sha256=parser_sha,build=build)
            db.execute('INSERT INTO builds VALUES (?,?)',(build,json.dumps(receipt)));db.commit()
        write_json(cache/(build+'.complete.json'),receipt);return receipt


def lookup(cache,protein,release,sources):
    if not re.fullmatch(r'MGYP\d{12}',protein):raise ValueError('Invalid MGYP accession')
    database=cache/'headers.sqlite';locations=[];completed=unparsed=0
    if database.exists():
        with sqlite3.connect(database.resolve().as_uri()+'?mode=ro',uri=True) as db:
            for source in sources:
                version=version_key(release,source)
                searched=db.execute('SELECT unparsed FROM searched WHERE version=? AND protein=?',(version,protein)).fetchone()
                if searched is None:continue
                completed+=1;unparsed+=searched[0]
                locations.extend(json.loads(row[0]) for row in db.execute('SELECT payload FROM headers WHERE version=? AND protein=?',(version,protein)))
    return dict(protein=protein,locations=locations,searched_sources=completed,expected_sources=len(sources),unparsed_headers=unparsed,source_scans_complete=completed==len(sources) and bool(sources),complete=completed==len(sources) and bool(sources) and unparsed==0)


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ['scan-complete','matches','ids','archive-complete','cache']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args();print(json.dumps(ingest(args.scan_complete,args.matches,args.ids,args.archive_complete,args.cache)))


if __name__=='__main__':main()
