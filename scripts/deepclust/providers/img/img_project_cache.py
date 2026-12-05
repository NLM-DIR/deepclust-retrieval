#!/usr/bin/env python3
"""Persistent IMG project/file cache; downloaded content is checksum-addressed."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import sqlite3
import time
import urllib.parse

import requests
from scripts.deepclust.common.fasta_storage import bgzip_file, logical_record, open_source




def digest_file(path, algorithm='sha256'):
    digest = hashlib.new(algorithm)
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 2**20), b''):
            digest.update(block)
    return digest.hexdigest()


def publish_object(root, partial, role):
    """Publish verified transport bytes as the cache representation for this role."""
    nucleotide = role in ('nucleotide', 'selected_nucleotide', 'nucleotide_gzip')
    staged = partial
    if nucleotide:
        staged = Path(str(partial) + '.bgz')
        bgzip_file(partial, staged)
    sha = digest_file(staged)
    target = root / 'objects' / (sha + ('.bgz' if nucleotide else ''))
    if target.exists() and digest_file(target) != sha:
        raise ValueError('Existing object checksum mismatch')
    if nucleotide:
        Path(str(staged) + '.gzi').replace(str(target) + '.gzi')
    if target.exists():
        staged.unlink()
    else:
        staged.replace(target)
    if nucleotide:
        partial.unlink()
    return target, sha


class ProjectCache:
    def __init__(self, root, readonly=False):
        self.root = Path(root)
        if readonly:
            database=self.root/'cache.sqlite'
            if not database.is_file():raise FileNotFoundError(database)
            self.db=sqlite3.connect(database.resolve().as_uri()+'?mode=ro',uri=True,timeout=120)
            self.verified=set()
            return
        for name in ['catalogue', 'projects', 'objects', 'partial', 'locks']:
            (self.root / name).mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(self.root / 'cache.sqlite', timeout=120)
        self.db.execute('PRAGMA journal_mode=WAL')
        self.db.executescript('''
            CREATE TABLE IF NOT EXISTS projects(project_key TEXT PRIMARY KEY, metadata TEXT);
            CREATE TABLE IF NOT EXISTS aliases(alias TEXT PRIMARY KEY, project_key TEXT);
            CREATE TABLE IF NOT EXISTS files(project_key TEXT, version_key TEXT PRIMARY KEY,
                file_id TEXT, name TEXT, role TEXT, bytes INTEGER, md5 TEXT, sha256 TEXT,
                object_path TEXT, state TEXT, source_url TEXT, updated REAL);
            CREATE INDEX IF NOT EXISTS files_project ON files(project_key, role);
            CREATE TABLE IF NOT EXISTS project_files(project_key TEXT,version_key TEXT,role TEXT,
                PRIMARY KEY(project_key,version_key,role));
            CREATE TABLE IF NOT EXISTS inventories(project_key TEXT, file_id TEXT,
                file_name TEXT, file_status TEXT, metadata TEXT, checked REAL,
                PRIMARY KEY(project_key,file_id));
            CREATE TABLE IF NOT EXISTS genes(project_key TEXT, gene_id TEXT, contig_id TEXT,
                nucleotide_version TEXT, PRIMARY KEY(project_key,gene_id,contig_id,nucleotide_version));
            CREATE TABLE IF NOT EXISTS sequences(project_key TEXT, nucleotide_version TEXT,
                contig_id TEXT, offset INTEGER, bytes INTEGER, length INTEGER,
                PRIMARY KEY(project_key,nucleotide_version,contig_id));
            CREATE TABLE IF NOT EXISTS indexes(project_key TEXT, gff_version TEXT,
                nucleotide_version TEXT, status TEXT, updated REAL,
                PRIMARY KEY(project_key,gff_version,nucleotide_version));
        ''')
        self.db.commit()
        self.verified = set()

    def project(self, alias, img_taxon_id=None, metadata=None):
        catalogue=self.root/'catalogue'/'metadata.sqlite'
        if img_taxon_id is None and str(alias).startswith('Ga') and catalogue.exists():
            connection=sqlite3.connect('file:'+str(catalogue)+'?mode=ro',uri=True)
            row=connection.execute('SELECT img_taxon_ids,metadata FROM analysis_projects WHERE gold_id=?',(str(alias),)).fetchone()
            connection.close()
            if row:
                taxa=re.findall(r'\d+',row[0] or '')
                if len(taxa)==1:img_taxon_id=taxa[0]
                if metadata is None:metadata=json.loads(row[1])
        found = self.db.execute('SELECT project_key FROM aliases WHERE alias=?', (str(alias),)).fetchone()
        taxon_found=self.db.execute('SELECT project_key FROM aliases WHERE alias=?',(str(img_taxon_id),)).fetchone() if img_taxon_id else None
        key = taxon_found[0] if taxon_found else found[0] if found else ('IMG_' + str(img_taxon_id) if img_taxon_id else str(alias))
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', key):
            raise ValueError('Invalid project identifier')
        # Serialize the SQLite metadata update and its JSON mirror per project.
        # Parallel provider jobs must not replace the same temporary file.
        with (self.root/'locks'/('project-'+key+'.lock')).open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            self.db.execute('INSERT OR IGNORE INTO projects VALUES (?,?)', (key, json.dumps(metadata or {})))
            if metadata:
                self.db.execute('UPDATE projects SET metadata=? WHERE project_key=?', (json.dumps(metadata), key))
            for value in [alias, img_taxon_id]:
                if value is not None:
                    prior = self.db.execute('SELECT project_key FROM aliases WHERE alias=?', (str(value),)).fetchone()
                    if prior and prior[0] != key:
                        raise ValueError('Conflicting project alias: ' + str(value))
                    self.db.execute('INSERT OR IGNORE INTO aliases VALUES (?,?)', (str(value), key))
            self.db.commit()
            directory = self.root / 'projects' / key
            directory.mkdir(exist_ok=True)
            if metadata:
                temp = directory / 'metadata.json.tmp'
                temp.write_text(json.dumps(metadata, indent=2) + '\n')
                temp.replace(directory / 'metadata.json')
            return key

    def record_inventory(self, project, records):
        for record in records:
            self.db.execute('INSERT OR REPLACE INTO inventories VALUES (?,?,?,?,?,?)',
                            (project, record['_id'], record.get('file_name',''), record.get('file_status',''),
                             json.dumps(record), time.time()))
        self.db.commit()

    def cached(self, version_key, verify=True):
        row = self.db.execute("SELECT object_path,bytes,sha256 FROM files WHERE version_key=? AND state='complete'", (version_key,)).fetchone()
        if not row:
            return None
        path = Path(row[0])
        if not path.exists() or path.stat().st_size != row[1]:
            raise ValueError('Cached object missing or size changed: ' + version_key)
        if verify and version_key not in self.verified:
            if digest_file(path) != row[2]:
                raise ValueError('Cached object checksum mismatch: ' + version_key)
            self.verified.add(version_key)
        return path

    def fetch(self, project, file_id, url, name, role, expected_size=None, expected_md5=None, auth_headers=None,
              acquisition_mode=None, jgi_context=None):
        version = hashlib.sha256((str(file_id) + ':' + (expected_md5 or '') + ':' + str(expected_size)).encode()).hexdigest()
        with (self.root / 'locks' / (version + '.lock')).open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            old = self.cached(version)
            if old:
                self.link(project,version,old,name,role)
                return version, old, True
            partial = self.root / 'partial' / (version + '.partial')
            wrapped_archive = None
            offset = partial.stat().st_size if partial.exists() else 0
            parsed = urllib.parse.urlparse(url)
            mode=acquisition_mode or default_value(__file__, 'acquisition_mode')
            if parsed.hostname in source_setting(__file__, 'whole_project_hosts') and role in ('bundle','nucleotide','gff') and mode!='whole_project':
                raise ValueError('Whole-project IMG file acquisition is disabled; retrieve selected full scaffolds instead')
            if parsed.scheme == 'file':
                source = Path(urllib.parse.unquote(parsed.path))
                import shutil
                with source.open('rb') as inp, partial.open('ab' if offset else 'wb') as out:
                    inp.seek(offset)
                    shutil.copyfileobj(inp, out, 2**20)
            else:
                headers = {'Accept-Encoding': 'identity',**(auth_headers or {})}
                if offset:
                    headers['Range'] = 'bytes=%s-' % offset
                response = requests.get(url, headers=headers, stream=True, timeout=(15, 120),allow_redirects=not bool(auth_headers))
                if jgi_context and response.status_code in (404,500,502,503,504):
                    response.close()
                    from scripts.deepclust.providers.img.jgi_zip_transport import download_member
                    wrapped_archive=download_member(jgi_context,partial,auth_headers or {})
                else:
                    if auth_headers and 300<=response.status_code<400:
                        response.close()
                        raise ValueError('Authenticated download redirected; verify target before following')
                    if response.status_code == 416 and expected_size is not None and offset == expected_size:
                        response.close()
                    else:
                        response.raise_for_status()
                        if offset and response.status_code == 206:
                            if not response.headers.get('Content-Range','').startswith('bytes %s-' % offset):
                                raise ValueError('Server resumed at an incorrect byte offset')
                            mode = 'ab'
                        else:
                            mode = 'wb'
                        with partial.open(mode) as out:
                            for chunk in response.iter_content(2**20):
                                if chunk:
                                    out.write(chunk)
                            out.flush()
                            os.fsync(out.fileno())
                        response.close()
            size = partial.stat().st_size
            if expected_size is not None and size != expected_size:
                raise ValueError('Downloaded file size mismatch; partial retained for resume')
            md5 = digest_file(partial, 'md5')
            if expected_md5 and md5.lower() != expected_md5.lower():
                raise ValueError('Downloaded file MD5 mismatch; file not accepted into cache')
            object_path, sha = publish_object(self.root, partial, role)
            size = object_path.stat().st_size
            safe_url = urllib.parse.urlunparse(parsed._replace(query='', fragment=''))
            if wrapped_archive is not None:
                safe_url=source_setting('jgi_zip_transport.py','endpoint')
            self.db.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',
                            (project, version, str(file_id), name, role, size, md5, sha, str(object_path), 'complete', safe_url, time.time()))
            self.db.commit()
            self.link(project,version,object_path,name,role)
            self.verified.add(version)
            if wrapped_archive is not None:
                wrapped_archive.unlink()
            return version, object_path, False

    def link(self,project,version,path,name,role):
        # The files table retains the actual object path; project membership is
        # represented in SQLite without a second filesystem path or link.
        self.db.execute('INSERT OR IGNORE INTO project_files VALUES (?,?,?)',(project,version,role))
        self.db.commit()

    def cached_source_pair(self, alias):
        """Return a compatible cached annotation/assembly pair, without indexing.

        Absence is distinct from corrupt objects: corrupt selected sources raise.
        Existing gene and sequence indexes are neither required nor modified.
        """
        from scripts.deepclust.providers.img.img_file_selection import select_project_files
        row = self.db.execute('SELECT project_key FROM aliases WHERE alias=?', (alias,)).fetchone()
        key = row[0] if row else alias
        candidates = [dict(file_id=v, file_name=n, role=r, bytes=b, file_status='RESTORED')
                      for v,n,r,b in self.db.execute(
                          "SELECT version_key,name,role,bytes FROM files WHERE project_key=? "
                          "AND state='complete' AND role IN ('gff','nucleotide')", (key,))]
        try:
            selected = select_project_files(candidates)
        except ValueError:
            return None
        versions = {f['role']:f['file_id'] for f in selected}
        return self.prepare_sources(key, versions)

    def prepare_sources(self, project, versions):
        """Materialize and verify explicit source versions; never build gene indexes."""
        from scripts.deepclust.providers.img.img_file_selection import select_project_files
        if 'bundle' in versions:
            versions = self.unpack_bundle(project, versions['bundle'])
        candidates = []
        for role in ('gff', 'nucleotide'):
            version = versions[role]
            row = self.db.execute('SELECT project_key,name,role FROM files WHERE version_key=?', (version,)).fetchone()
            if not row or row[0] != project or row[2] != role:
                raise ValueError('Source version does not belong to expected project/role')
            if self.cached(version) is None:
                raise ValueError('Source version is not complete')
            candidates.append(dict(file_id=version,file_name=row[1],role=role,file_status='RESTORED'))
        select_project_files(candidates)
        return dict(project_key=project, gff_version=versions['gff'], nucleotide_version=versions['nucleotide'])

    def has_compatible_index(self, alias):
        row = self.db.execute('SELECT project_key FROM aliases WHERE alias=?', (alias,)).fetchone()
        key = row[0] if row else alias
        for (version,) in self.db.execute("SELECT i.nucleotide_version FROM indexes i JOIN files f ON f.version_key=i.nucleotide_version WHERE i.project_key=? AND i.status='complete' AND f.state='complete' AND f.role='nucleotide'", (key,)).fetchall():
            if self._indexed_pair_error(key, version) is None:
                return True
        return False

    def _indexed_pair_error(self, project, nucleotide_version):
        if not self.db.execute('SELECT 1 FROM genes WHERE project_key=? AND nucleotide_version=? LIMIT 1', (project,nucleotide_version)).fetchone():
            return 'GFF contains no indexed CDS identifiers'
        # Check each distinct scaffold once, rather than repeating a FASTA lookup
        # for every alias of every CDS on that scaffold.
        missing = self.db.execute("SELECT g.contig_id FROM (SELECT DISTINCT contig_id FROM genes WHERE project_key=? AND nucleotide_version=?) g WHERE NOT EXISTS (SELECT 1 FROM sequences s WHERE s.project_key=? AND s.nucleotide_version=? AND s.contig_id=g.contig_id) LIMIT 1", (project,nucleotide_version,project,nucleotide_version)).fetchone()
        return 'GFF scaffold absent from paired FASTA: '+missing[0] if missing else None

    def index_project(self, project, gff_version, nucleotide_version):
        token=hashlib.sha256((project+gff_version+nucleotide_version).encode()).hexdigest()
        with (self.root/'locks'/('index_'+token+'.lock')).open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            try:
                return self._index_project(project,gff_version,nucleotide_version)
            except Exception:
                self.db.rollback()
                raise

    def unpack_bundle(self,project,bundle_version):
        import tarfile
        import shutil
        path=self.cached(bundle_version)
        if not path:raise ValueError('Bundle is not cached')
        extracted={'gff':[],'nucleotide':[]}
        with tarfile.open(path,'r|*') as archive:
            for member in archive:
                if not member.isfile():continue
                name=Path(member.name).name
                lower=name.lower()
                role='gff' if lower.endswith('.gff') else 'nucleotide' if lower.endswith('.fna') and not any(x in lower for x in ['genes.','cds.','unassembled']) else None
                if role is None:continue
                derived_id=bundle_version+':'+member.name
                temporary=self.root/'partial'/('unpack_'+hashlib.sha256(derived_id.encode()).hexdigest())
                with archive.extractfile(member) as inp,temporary.open('wb') as out:
                    shutil.copyfileobj(inp,out,2**20)
                version,_,_=self.fetch(project,derived_id,temporary.as_uri(),name,role,member.size)
                temporary.unlink()
                extracted[role].append((name,version))
        if not all(extracted.values()):raise ValueError('Bundle does not contain both genomic FNA and GFF')
        from scripts.deepclust.providers.img.img_file_selection import select_project_files
        candidates=[dict(role=role,file_name=name,file_id=version,file_status='RESTORED',bytes=0)
                    for role,items in extracted.items() for name,version in items]
        selected={item['role']:item['file_id'] for item in select_project_files(candidates)}
        return selected

    def _index_project(self, project, gff_version, nucleotide_version):
        state = self.db.execute('SELECT status FROM indexes WHERE project_key=? AND gff_version=? AND nucleotide_version=?',
                                (project,gff_version,nucleotide_version)).fetchone()
        if state and state[0] == 'complete':
            error = self._indexed_pair_error(project,nucleotide_version)
            if error:
                raise ValueError('Existing index is incompatible: '+error)
            return
        cache_kib = int(default_value(__file__, 'index_cache_kib'))
        if cache_kib <= 0:
            raise ValueError('Index SQLite cache size must be positive')
        self.db.execute('PRAGMA cache_size=-%d' % cache_kib)
        gff = self.cached(gff_version)
        fasta = self.cached(nucleotide_version)
        if not gff or not fasta:
            raise ValueError('Both GFF and nucleotide FASTA must be cached before indexing')
        # FASTA indexing uses byte offsets into the immutable cached object.
        with open_source(fasta) as handle:
            key, start, length = None, 0, 0
            while True:
                position = handle.tell()
                line = handle.readline()
                if not line or line.startswith(b'>'):
                    if key is not None:
                        self.db.execute('INSERT OR REPLACE INTO sequences VALUES (?,?,?,?,?,?)',
                                        (project,nucleotide_version,key,start,position-start,length))
                    if not line:
                        break
                    key,start,length = line[1:].split()[0].decode(),position,0
                else:
                    length += len(line.strip())
        cds_count = 0
        with gff.open() as handle:
            for line in handle:
                if line.startswith('#'):
                    continue
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 9 or fields[2] != 'CDS':
                    continue
                cds_count += 1
                attributes = dict(x.split('=',1) for x in fields[8].split(';') if '=' in x)
                keys = set()
                for name in ['ID','protein_id','locus_tag','Name']:
                    keys.update(urllib.parse.unquote(attributes.get(name,'')).split(','))
                for gene in keys - {''}:
                    self.db.execute('INSERT OR IGNORE INTO genes VALUES (?,?,?,?)', (project,gene,fields[0],nucleotide_version))
        if not cds_count:
            raise ValueError('GFF contains no CDS features; not a protein-to-contig annotation')
        error = self._indexed_pair_error(project,nucleotide_version)
        if error:
            raise ValueError(error)
        self.db.execute('INSERT OR REPLACE INTO indexes VALUES (?,?,?,?,?)', (project,gff_version,nucleotide_version,'complete',time.time()))
        self.db.commit()

    def retrieve_gene(self, alias, gene, nucleotide_version=None):
        key = self.db.execute('SELECT project_key FROM aliases WHERE alias=?', (alias,)).fetchone()
        if not key:
            key=self.db.execute('SELECT project_key FROM projects WHERE project_key=?',(alias,)).fetchone()
        if not key:
            return []
        query='''SELECT g.contig_id,f.object_path,s.offset,s.bytes,s.length,f.file_id,g.nucleotide_version,f.sha256
            FROM genes g JOIN sequences s ON s.project_key=g.project_key AND s.nucleotide_version=g.nucleotide_version AND s.contig_id=g.contig_id
            JOIN files f ON f.version_key=g.nucleotide_version
            WHERE g.project_key=? AND g.gene_id=? AND f.state='complete'
            AND EXISTS (SELECT 1 FROM indexes i WHERE i.project_key=g.project_key
                        AND i.nucleotide_version=g.nucleotide_version AND i.status='complete')'''
        values=[key[0],gene]
        if nucleotide_version:
            query+=' AND g.nucleotide_version=?';values.append(nucleotide_version)
        rows=self.db.execute(query,values).fetchall()
        results = []
        from scripts.deepclust.common.nucleotide_common import fasta_records, validate_nucleotide
        import io
        for contig,path,offset,size,length,file_id,version,object_sha256 in rows:
            records = list(fasta_records(io.StringIO(logical_record(path, offset, size).decode())))
            if len(records) != 1 or records[0][0].split()[0] != contig or len(records[0][1]) != length:
                raise ValueError('Cached full-contig byte index failed validation')
            header,sequence = records[0]
            validate_nucleotide(sequence)
            results.append(dict(nucleotide_id=contig,header=header,sequence=sequence,source_url='https://files.jgi.doe.gov/',
                                project=key[0],source_file_id=file_id,nucleotide_version=version,
                                cache_object=path,source_object_sha256=object_sha256,
                                sequence_kind='full_assembly_contig',evidence='cached_IMG_GFF_gene_scaffold_mapping'))
        return results


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--acquisition-mode',choices=['scaffold_only','whole_project'],
                        default=default_value(__file__, 'acquisition_mode'))
    sub = parser.add_subparsers(dest='command',required=True)
    sub.add_parser('status')
    register = sub.add_parser('register')
    register.add_argument('--project',required=True)
    register.add_argument('--img-taxon-id')
    fetch = sub.add_parser('fetch')
    for name in ['project','file-id','url','name','role']:
        fetch.add_argument('--'+name,required=True)
    fetch.add_argument('--bytes',type=int)
    fetch.add_argument('--md5')
    index = sub.add_parser('index')
    index.add_argument('--project',required=True)
    index.add_argument('--gff-version',required=True)
    index.add_argument('--nucleotide-version',required=True)
    args = parser.parse_args()
    cache = ProjectCache(args.root)
    if args.command == 'status':
        print(json.dumps(dict(root=str(args.root),projects=cache.db.execute('SELECT COUNT(*) FROM projects').fetchone()[0],
              files=cache.db.execute("SELECT COUNT(*) FROM files WHERE state='complete'").fetchone()[0],
              bytes=cache.db.execute("SELECT COALESCE(SUM(bytes),0) FROM files WHERE state='complete'").fetchone()[0]),indent=2))
    elif args.command == 'register':
        print(cache.project(args.project,args.img_taxon_id))
    elif args.command == 'fetch':
        key = cache.project(args.project)
        version,path,reused = cache.fetch(key,args.file_id,args.url,args.name,args.role,args.bytes,args.md5,
                                         acquisition_mode=args.acquisition_mode)
        print(json.dumps(dict(version=version,path=str(path),reused=reused)))
    else:
        cache.index_project(cache.project(args.project),args.gff_version,args.nucleotide_version)


if __name__ == '__main__':
    main()
