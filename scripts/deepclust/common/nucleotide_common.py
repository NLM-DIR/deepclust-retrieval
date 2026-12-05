"""Shared persistence and exact-record retrieval for per-source contig scripts."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from contextlib import closing
import csv
import datetime
import fcntl
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sqlite3
import time
import threading
import urllib.parse
import xml.etree.ElementTree as ET

import requests

SOURCES = ['jgi', 'mgnify', 'agnostos', 'mgv', 'metaclust', 'gpd', 'src', 'nr',
           'metaeuk', 'merc', 'topaz', 'novh3ahu', 'nov2m07a']

MGV_BASE = source_setting(__file__, 'MGV_BASE')
GPD_BASE = source_setting(__file__, 'GPD_BASE')
CONTACT_EMAIL = source_setting(__file__,'CONTACT_EMAIL')
MGNIFY_RELEASE = source_setting('mgnify_bulk_mapping.py','RELEASE')


def now():
    return datetime.datetime.now().astimezone().isoformat()


def source_of(protein):
    if '_JGI_' in protein:
        return 'jgi'
    if protein.startswith('MGV-GENOME-'):
        return 'mgv'
    name = protein.split('_')[0].lower()
    if name not in SOURCES:
        raise ValueError('Unrecognized source: ' + protein)
    return name


def jgi_native(protein):
    """Remove provenance and biome prefixes, preserving the native protein ID."""
    return re.sub(r'^(?:NON_Aquatic_|Aquatic_)','',protein.split('_JGI_')[-1])


def jgi_project(protein):
    native=jgi_native(protein)
    if native.startswith('loc_'):
        return None
    match=re.match(r'^(Ga\d+|JGI\d+J\d+)_',native)
    return match.group(1) if match else native.rsplit('_',1)[0]


def write_json(path, value):
    path = Path(path)
    temp = Path(str(path) + '.tmp')
    temp.write_text(json.dumps(value, indent=2) + '\n')
    temp.replace(path)


class Unresolved(Exception):
    def __init__(self, reason, detail=''):
        self.reason, self.detail = reason, detail
        super().__init__(reason + ': ' + detail)


def fasta_records(handle):
    header, parts = None, []
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if header is not None:
                yield header, ''.join(parts)
            header, parts = line[1:], []
        else:
            if header is None:
                raise ValueError('Response is not FASTA')
            parts.append(line)
    if header is not None:
        yield header, ''.join(parts)


def validate_nucleotide(sequence):
    if not sequence or set(sequence.upper()) - set('ACGTURYSWKMBDHVN'):
        raise ValueError('Empty or invalid nucleotide sequence')


class Client:
    def __init__(self, root, runtime=None, contact_email=None):
        self.runtime = runtime
        self.root = Path(root)
        self.cache = self.root / 'cache'
        self.cache.mkdir(parents=True, exist_ok=True)
        self.rate_cache=Path(os.environ.get('DEEPCLUST_HTTP_RATE_CACHE',str(self.cache)))
        self.rate_cache.mkdir(parents=True,exist_ok=True)
        self.session = requests.Session()
        self.session.headers['User-Agent'] = f'DeepClust-contig-retrieval/1.0 ({contact_email or CONTACT_EMAIL})'

    def option(self, name):
        return self.runtime[name] if self.runtime is not None else default_value(__file__, name)

    def request(self, url, stream=False):
        # Share a host rate limit across all source processes, including NCBI callers.
        host = urllib.parse.urlparse(url).netloc
        pacing=self.option('http_pacing_seconds')
        delay = pacing['ncbi'] if 'ncbi.nlm.nih.gov' in host else pacing['default']
        lock_path = self.rate_cache / ('rate_' + re.sub(r'\W', '_', host))
        attempts=self.option('http_attempts')
        timeout=tuple(self.option('http_timeout_seconds'))
        transient=self.option('http_transient_statuses')
        backoff=self.option('http_backoff_base_seconds')
        if attempts<1:raise ValueError('HTTP attempts must be positive')
        for attempt in range(attempts):
            with lock_path.open('a+') as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                lock.seek(0)
                previous = float(lock.read() or 0)
                time.sleep(max(0, previous + delay - time.time()))
                lock.seek(0)
                lock.truncate()
                lock.write(str(time.time()))
                lock.flush()
            response=None
            try:
                response = self.session.get(url, timeout=timeout, stream=stream)
                if response.status_code in transient:
                    response.close()
                    # Preserve the terminal HTTP status/URL in an exception that
                    # source adapters catch, so other official occurrences run.
                    if attempt==attempts-1:response.raise_for_status()
                    time.sleep(backoff * 2 ** attempt)
                    continue
                response.raise_for_status()
                return response
            except requests.RequestException:
                if response is not None:response.close()
                if attempt == attempts-1:
                    raise
                time.sleep(backoff * 2 ** attempt)
        raise requests.HTTPError('HTTP retry limit: ' + url,response=response)

    def download(self, url, max_bytes=None):
        if url.startswith('file://'):
            return Path(urllib.parse.unquote(urllib.parse.urlparse(url).path))
        key = hashlib.sha256(url.encode()).hexdigest()
        path = self.cache / key
        if path.exists():
            return path
        partial = Path(str(path) + '.partial')
        # Download locks prevent duplicate catalogue transfers from separate adapters.
        with (self.cache / (key + '.lock')).open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if path.exists():
                if max_bytes is not None and path.stat().st_size>max_bytes:
                    raise ValueError('Cached download exceeds explicit byte limit: '+url)
                return path
            attempts=default_value(__file__,'http_attempts')
            if attempts<1:raise ValueError('HTTP attempts must be positive')
            for attempt in range(attempts):
                response=None
                try:
                    response = self.request(url, stream=True)
                    expected=response.headers.get('Content-Length')
                    if max_bytes is not None and expected and int(expected)>max_bytes:
                        raise ValueError('Download exceeds explicit byte limit: '+url)
                    size = 0
                    # Restart incomplete bodies; never append bytes from an
                    # unverified source version or publish a truncated cache.
                    with partial.open('wb') as out:
                        for chunk in response.iter_content(2**20):
                            if chunk:
                                size += len(chunk)
                                if max_bytes is not None and size>max_bytes:
                                    raise ValueError('Download exceeds explicit byte limit: '+url)
                                out.write(chunk)
                        out.flush();os.fsync(out.fileno())
                    if expected and not response.headers.get('Content-Encoding') and size != int(expected):
                        raise requests.exceptions.ChunkedEncodingError('Incomplete download: '+url)
                    final_url=getattr(response,'url',None) or url
                    partial.replace(path)
                    write_json(self.cache / (key + '.json'), dict(url=url,final_url=final_url,bytes=size,downloaded=now()))
                    break
                except (requests.Timeout,requests.ConnectionError,
                        requests.exceptions.ChunkedEncodingError,requests.exceptions.ContentDecodingError):
                    if response is None or attempt==attempts-1:raise
                    time.sleep(default_value(__file__,'http_backoff_base_seconds')*2**attempt)
                finally:
                    if response is not None:response.close()
        return path

    def text(self, url):
        return self.download(url).read_text()

    def json(self, url):
        return json.loads(self.text(url))


from scripts.deepclust.common.fasta_storage import logical_record, open_source, bgzip_writer, block_record


def open_catalogue(path, compressed=False):
    return gzip.open(path, 'rt') if compressed else Path(path).open()


def make_catalogue_index(client, url, compressed=False):
    """Build or reuse a BGZF catalogue and its record index."""
    if url.startswith('file://'):
        local = Path(urllib.parse.unquote(urllib.parse.urlparse(url).path))
        if local.is_file() and (local.suffix in ('.bgz', '.bgzf') or Path(str(local)+'.gzi').is_file()):
            with Path(str(local)+'.index.lock').open('a') as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                return _index_existing_fasta(local)
    key = hashlib.sha256(url.encode()).hexdigest()
    target = client.cache / (key + '.fna.bgzf')
    with (client.cache / (key + '.index.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        idx = Path(str(target) + '.index.sqlite')
        if target.exists() and idx.exists():
            return target, sqlite3.connect(idx)
        downloaded = client.download(url)
        fasta, index = _make_bgzf_catalogue_index(downloaded, target)
        if not url.startswith('file://') and downloaded == client.cache / key:
            downloaded.unlink()
        return fasta, index


def _make_bgzf_catalogue_index(downloaded, target):
    """Stream gzip to BGZF and index record offsets without an uncompressed file."""
    index = Path(str(target) + '.index.sqlite')
    partial = Path(str(target) + '.partial')
    index_partial = Path(str(index) + '.partial')
    block_index = Path(str(partial) + '.gzi')
    for path in (partial, index_partial, block_index):
        if path.exists():
            path.unlink()
    con = sqlite3.connect(index_partial)
    try:
        con.execute('CREATE TABLE records(id TEXT PRIMARY KEY, offset INTEGER, bytes INTEGER, length INTEGER)')
        with open_source(downloaded) as src, bgzip_writer(partial, block_index) as out:
            key = None
            position = offset = record_bytes = length = 0
            for line in src:
                if line.startswith(b'>'):
                    if key is not None:
                        con.execute('INSERT INTO records VALUES (?,?,?,?)', (key, offset, record_bytes, length))
                    key = line[1:].split()[0].decode()
                    offset, record_bytes, length = position, 0, 0
                elif key is None:
                    raise ValueError('FASTA sequence before first header')
                else:
                    length += len(line.strip())
                out.write(line)
                record_bytes += len(line)
                position += len(line)
            if key is None:
                raise ValueError('Empty FASTA catalogue')
            con.execute('INSERT INTO records VALUES (?,?,?,?)', (key, offset, record_bytes, length))
        con.execute('PRAGMA user_version=2')
        con.commit()
    except BaseException:
        con.close()
        for path in (partial, index_partial, block_index):
            path.unlink(missing_ok=True)
        raise
    con.close()
    block_index.replace(str(target) + '.gzi')
    partial.replace(target)
    index_partial.replace(index)
    return target, sqlite3.connect(index)


def _index_existing_fasta(fasta):
    index = Path(str(fasta) + '.index.sqlite')
    if not index.exists():
        temporary = Path(str(index) + '.partial')
        if temporary.exists():
            temporary.unlink()
        con = sqlite3.connect(temporary)
        con.execute('CREATE TABLE records(id TEXT PRIMARY KEY, offset INTEGER, bytes INTEGER, length INTEGER)')
        with open_source(fasta) as handle:
            key, offset, length = None, 0, 0
            while True:
                position = handle.tell()
                line = handle.readline()
                if not line or line.startswith(b'>'):
                    if key is not None:
                        con.execute('INSERT INTO records VALUES (?,?,?,?)', (key, offset, position-offset, length))
                    if not line:
                        break
                    key, offset, length = line[1:].split()[0].decode(), position, 0
                else:
                    length += len(line.strip())
        con.execute('PRAGMA user_version=2')  # logical byte offsets
        con.commit()
        con.close()
        temporary.replace(index)
    return fasta, sqlite3.connect(index)


def catalogue_record(fasta, index, identifier):
    row = index.execute('SELECT offset, bytes, length FROM records WHERE id=?', (identifier,)).fetchone()
    if not row:
        raise Unresolved('missing_catalogue_record', identifier)
    if fasta.name.endswith('.bgzf') and index.execute('PRAGMA user_version').fetchone()[0] != 2:
        text = block_record(fasta, row[0] >> 16, row[0] & 0xffff, row[1]).decode()
    else:
        text = logical_record(fasta, row[0], row[1]).decode()
    records = list(fasta_records(io.StringIO(text)))
    if len(records) != 1 or records[0][0].split()[0] != identifier or len(records[0][1]) != row[2]:
        raise ValueError('Catalogue index validation failed')
    return records[0]


def nucleotide_accession(client, accession):
    url = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?' + urllib.parse.urlencode(
        dict(db='nuccore', id=accession, rettype='fasta', retmode='text', tool='deepclust_contigs', email=CONTACT_EMAIL))
    response = client.request(url)
    try:
        records = list(fasta_records(io.StringIO(response.text)))
    finally:
        response.close()
    if len(records) != 1:
        raise Unresolved('ambiguous_nucleotide_record', accession)
    header, sequence = records[0]
    return dict(nucleotide_id=header.split()[0], header=header, sequence=sequence,
                source_url=url, sequence_kind='full_nucleotide_record', evidence='explicit_nucleotide_accession')


def embedded_accessions(protein):
    if protein.startswith('AGNOSTOS_'):
        protein = re.sub(r'GC[AF]_\d+\.\d+', '', protein)
    found = re.findall(r'(?<![A-Za-z0-9])(?:[A-Z]{2}_)?[A-Z]{0,6}\d{5,}(?:\.\d+)?(?=[_|:]|$)', protein)
    return [x for x in dict.fromkeys(found) if not re.match(r'(?:[SED]R[RSP]|SAM[NED]|GC[AF]_)', x) and re.search('[A-Z]', x)]


def direct_accessions(client, protein, expected):
    if protein.startswith('metaclust_all_'):
        # Only explicitly labelled INSDC header fields are nucleotide accessions.
        # UniParc IDs and JGI project numbers can otherwise look like accessions.
        accessions = list(dict.fromkeys(re.findall(
            r'(?:gb|emb|dbj|tpg|tpe|tpd)\|([A-Z][A-Z_]*\d+\.\d+)\|', protein)))
    elif protein.startswith('AGNOSTOS_'):
        # Environmental C12345678 / SRS / JCVI IDs belong to source assemblies,
        # not Entrez nuccore. Only explicit genome contig accessions go there.
        match = re.fullmatch(r'AGNOSTOS_(?:RS|GB)_GC[AF]_\d+\.\d+_(.+)_\d+_[+-]_\d+_\d+_orf-.+', protein)
        contig = match.group(1) if match else ''
        accessions = [contig] if re.fullmatch(r'[A-Z][A-Z_]{0,10}\d{5,12}\.\d+', contig) else []
    else:
        accessions = embedded_accessions(protein)
    if not accessions:
        raise Unresolved('needs_assembly_contig_mapping', protein)
    return [nucleotide_accession(client, x) for x in accessions]


def map_nr_public(client, protein, expected):
    """Find official nucleotide accessions without fetching nucleotide sequences."""
    accession = protein.removeprefix('NR_')
    # Query IPG before other public checks so it is never skipped on a coded_by success.
    from scripts.deepclust.providers.metaclust.metaclust_genbank import fetch_url
    from scripts.deepclust.providers.ncbi.ncbi_protein_links import single_ipg_links
    ipg_url = fetch_url([accession], 'ipg')
    ipg_rows = []
    ipg_error = None
    try:
        ipg_rows = single_ipg_links(client.text(ipg_url))
    except Exception as error:
        ipg_error = error
    url = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?' + urllib.parse.urlencode(
        dict(db='protein', id=accession, rettype='gb', retmode='xml', tool='deepclust_contigs', email=CONTACT_EMAIL))
    root = ET.fromstring(client.text(url))
    record = next((row for row in root.findall('.//GBSeq')
                   if row.findtext('GBSeq_accession-version') == accession), None)
    if record is None and expected is not None:
        raise Unresolved('protein_record_unavailable',
                         accession + ': NCBI did not return the requested protein accession/version')
    actual = record.findtext('GBSeq_sequence', '').upper() if record is not None else ''
    if expected is not None and (not actual or actual.rstrip('*') != expected.upper().rstrip('*')):
        raise Unresolved('protein_sequence_mismatch',
                         accession + ': NCBI protein sequence does not match the supplied amino-acid sequence')
    coded = [x.findtext('GBQualifier_value', '') for x in (record.findall('.//GBQualifier') if record is not None else [])
             if x.findtext('GBQualifier_name') == 'coded_by']
    ids = list(dict.fromkeys(re.findall(r'([A-Z][A-Z_]*\d+(?:\.\d+)?):', ','.join(coded))))
    coded_ids = set(ids)
    ipg_errors = []
    elink_url = None
    elink_targets = []
    if ipg_error is not None:
        if not ids:
            raise ipg_error
        # Independently established coded_by links survive an incomplete IPG census.
        ipg_errors.append(dict(method='IPG',status='error',reason=str(ipg_error)))
    ids = list(dict.fromkeys(ids + [row['Nucleotide Accession'] for row in ipg_rows]))
    if not ids:
        from scripts.deepclust.providers.ncbi.ncbi_protein_links import elink_rows
        elink_url = source_setting('nr_mapping_audit.py','ELINK') + urllib.parse.urlencode(dict(
            dbfrom='protein',db='nuccore',id=accession,retmode='xml',
            tool='deepclust_contigs',email=CONTACT_EMAIL))
        elink_targets = sorted(elink_rows(client.text(elink_url)))
        if not elink_targets:
            summary_url = source_setting('nr_mapping_audit.py','ESUMMARY') + urllib.parse.urlencode(dict(
                db='protein',id=accession,retmode='json',tool='deepclust_contigs',email=CONTACT_EMAIL))
            summary = client.json(summary_url)
            result = summary.get('result', {})
            if 'uids' not in result:
                raise ValueError('NCBI protein status check failed: ' + str(summary)[:200])
            metadata = next((result[uid] for uid in result['uids']
                             if result[uid].get('accessionversion') == accession), {})
            reason = accession + ': no nucleotide mapping found through coded_by, IPG or direct ELink'
            if metadata.get('comment'):
                reason += '; NCBI: ' + metadata['comment']
            status = ('suppressed_protein_no_nucleotide_mapping' if metadata.get('status') == 'suppressed'
                      else 'no_coded_by_ipg_or_elink_mapping')
            raise Unresolved(status, reason)
        # Resolve public ELink numeric UIDs to exact nucleotide accessions
        # before selecting an internal or public sequence retrieval method.
        ids = []
        for offset in range(0,len(elink_targets),default_value(__file__,'ncbi_batch_size')):
            batch=elink_targets[offset:offset+default_value(__file__,'ncbi_batch_size')]
            summary_url=source_setting('nr_mapping_audit.py','ESUMMARY')+urllib.parse.urlencode(dict(
                db='nuccore',id=','.join(batch),retmode='json',tool='deepclust_contigs',email=CONTACT_EMAIL))
            payload=client.json(summary_url);summary=payload.get('result',{})
            if not summary.get('uids'):
                raise ValueError('ELink nucleotide identifiers could not be resolved: '+str(payload)[:200])
            for uid in summary['uids']:
                identifier=summary[uid].get('accessionversion','')
                if re.fullmatch(r'[A-Z][A-Z_]*\d+\.\d+',identifier):ids.append(identifier)
        if not ids:raise Unresolved('nucleotide_accession_unavailable',accession+': ELink returned no versioned nucleotide accession')
    results=[]
    for identifier in dict.fromkeys(ids):
        occurrences = [row for row in ipg_rows if row['Nucleotide Accession']==identifier]
        evidence=[]
        if identifier in coded_ids:evidence.append('NCBI_protein_coded_by')
        if occurrences:evidence.append('NCBI_single_accession_IPG_group')
        if elink_url:evidence.append('NCBI_protein_nuccore_ELink')
        result=dict(nucleotide_accession=identifier,protein_record_url=url,coded_by=coded,
                    evidence='+'.join(evidence),ipg_url=ipg_url,ipg_rows=occurrences,
                    public_mapping_complete=not ipg_errors,public_mapping_errors=ipg_errors)
        if elink_url:result.update(elink_url=elink_url,elink_nucleotide_uids=elink_targets)
        results.append(result)
    return results


def resolve_nr(client, protein, expected):
    results=[]
    for mapping in map_nr_public(client,protein,expected):
        result=nucleotide_accession(client,mapping['nucleotide_accession'])
        result.update(mapping);results.append(result)
    return results


def mgnify_pages(client, url):
    seen = set()
    while url:
        if url in seen:
            raise ValueError('MGnify pagination cycle')
        seen.add(url)
        page = client.json(url)
        yield from page.get('data', [])
        url = page.get('links', {}).get('next')


def mgnify_processed_contig(client, analysis, contig, cache_root=None):
    """Retrieve an exact complete contig from the processed assembly, never CDS."""
    url = ('https://www.ebi.ac.uk/metagenomics/api/v1/analyses/'
           + analysis['id'] + '/downloads?format=json')
    for item in mgnify_pages(client, url):
        attrs = item.get('attributes', {})
        fmt = attrs.get('file-format', {})
        if (attrs.get('description', {}).get('label') != 'Processed contigs'
                or fmt.get('name', '').upper() != 'FASTA'):
            continue
        download_url = item['links']['self']
        # Whole assemblies are reusable across searches and cached permanently.
        if cache_root is None:raise ValueError('MGnify assembly cache must be supplied explicitly')
        assembly_client = Client(cache_root)
        try:
            fasta, index = make_catalogue_index(assembly_client, download_url,
                                              compressed=bool(fmt.get('compression')))
            try:header, sequence = catalogue_record(fasta, index, contig)
            finally:index.close()
        finally:assembly_client.session.close()
        return header, sequence, download_url
    raise Unresolved('missing_MGnify_processed_contigs', analysis['id'])


def mgnify_bulk_locations(cache_root, accession):
    """Only publish a protein lookup after the complete metadata scan committed it."""
    path = Path(cache_root) / ('occurrences.'+MGNIFY_RELEASE+'.sqlite')
    if not path.exists():
        return None
    match = re.fullmatch(r'MGYP(\d+)', accession)
    if not match:
        raise ValueError('Invalid MGYP accession: ' + accession)
    protein_id = int(match[1])
    with closing(sqlite3.connect(path.resolve().as_uri() + '?mode=ro', uri=True, timeout=60)) as db:
        # The database may just have been created by a running builder.
        if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='searched'").fetchone():
            return None
        searched = db.execute('SELECT occurrences FROM searched WHERE protein_id=?', (protein_id,)).fetchone()
        if searched is None:
            return None
        locations = []
        for (payload,) in db.execute('SELECT payload FROM occurrences WHERE protein_id=? ORDER BY occurrence_id', (protein_id,)):
            row = json.loads(payload)
            locations.append(dict(study_accession=row['study_accession'], assembly_accession=row['assembly_accession'],
                                  contig_accession='MGYC%012d' % row['contig_id'], contig_name=row['contig_name'],
                                  start=row['start_position'], end=row['end_position'], strand=row['strand'],
                                  contig_length=row['contig_length'], pipeline_version=row['pipeline_version'],
                                  occurrence_id=row['occurrence_id']))
        return locations


def mgnify_location_key(location):
    strand=str(location.get('strand',''))
    strand='1' if strand=='+' else '-1' if strand=='-' else strand
    return (location['assembly_accession'],location['contig_name'],
            int(location['start']),int(location['end']),strand)


class MgnifyResults(list):
    def __init__(self,records,unresolved_occurrences):
        super().__init__(records)
        self.unresolved_occurrences=unresolved_occurrences


def cached_nucleotide_file(client, url, max_bytes=None, cached_only=False):
    from scripts.deepclust.common.fasta_storage import bgzip_file
    raw = client.cache / hashlib.sha256(url.encode()).hexdigest()
    packed = Path(str(raw) + '.bgz')
    with Path(str(raw) + '.index.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not packed.is_file():
            if cached_only and not raw.is_file():
                raise FileNotFoundError(url)
            downloaded = client.download(url, max_bytes=max_bytes)
            bgzip_file(downloaded, packed)
            if downloaded == raw:
                raw.unlink()
    return packed


def nucleotide_text(client, url):
    if urllib.parse.urlparse(url).hostname in ('eutils.ncbi.nlm.nih.gov', 'www.ncbi.nlm.nih.gov'):
        with client.request(url) as response:
            return response.text
    with open_source(cached_nucleotide_file(client, url), 'rt') as handle:
        return handle.read()


def mgnify_ena_contig(client,location,cached_only=False):
    """Only an explicit versioned INSDC accession; never a similarity match."""
    match=re.match(r'^ENA-(?:([A-Z]{4,6}\d+)-)?([A-Z]{4,6}\d+\.\d+)-',location['contig_name'])
    if not match:raise Unresolved('no_MGnify_explicit_ENA_contig_accession',location['contig_name'])
    accession=match[2]
    if match[1] and match[1]!=accession.split('.')[0]:
        raise ValueError('Conflicting ENA accession components in MGnify contig identifier')
    url=source_setting(__file__,'ENA_FASTA').format(accession=accession)
    try:
        packed = cached_nucleotide_file(client, url, default_value(__file__,'mgnify_ena_max_download_bytes'), cached_only)
    except FileNotFoundError as error:
        raise Unresolved('no_cached_exact_ENA_contig',accession) from error
    found=[]
    with open_source(packed, 'rt') as inp:
        for header,sequence in fasta_records(inp):
            if accession in re.split(r'[|\s]+',header):found.append((header,sequence))
    if len(found)!=1:raise Unresolved('MGnify_ENA_contig_missing_or_ambiguous',accession)
    header,sequence=found[0];validate_nucleotide(sequence)
    if len(sequence)!=int(location['contig_length']):
        raise ValueError('ENA original contig length differs from MGnify occurrence')
    if not 1<=min(int(location['start']),int(location['end']))<=max(int(location['start']),int(location['end']))<=len(sequence):
        raise ValueError('ENA original contig coordinates outside sequence')
    return dict(nucleotide_id=location['contig_name'],
                header=location['contig_name']+' original_ENA_header='+header,
                sequence=sequence,source_url=url,ena_accession=accession,ena_original_header=header,
                location=location,analysis_accession=None,sequence_kind='full_assembly_contig',
                metadata_release=MGNIFY_RELEASE,evidence='MGnify_release_exact_versioned_ENA_contig')


def resolve_mgnify(client, protein, expected, cache_root=None):
    accession = protein.removeprefix('Mgnify_')
    if cache_root is None:raise ValueError('MGnify cache must be supplied explicitly')
    url = 'https://www.ebi.ac.uk/metagenomics/proteins/api/v1/protein/' + accession
    locations = mgnify_bulk_locations(cache_root, accession)
    bulk = locations is not None
    if bulk and not locations:
        raise Unresolved('not_found_MGnify_release_metadata', accession)
    if not bulk:
        try:
            metadata = client.json(url)
        except requests.HTTPError as error:
            if error.response.status_code == 404:
                raise Unresolved('needs_MGnify_release_occurrence_mapping', accession)
            raise
        if expected is not None and metadata.get('sequence', '').rstrip('*') != expected.rstrip('*'):
            raise Unresolved('protein_sequence_mismatch', accession)
        locations = metadata.get('study_assembly_contigs', [])
    results, failures, transport_errors,unresolved = [], [], [],[]
    def retryable(error):
        status=getattr(getattr(error,'response',None),'status_code',None)
        return isinstance(error,(requests.Timeout,requests.ConnectionError,
                                 requests.exceptions.ChunkedEncodingError,
                                 requests.exceptions.ContentDecodingError)) or status in default_value(__file__,'http_transient_statuses')
    for location in locations:
        before=len(results);attempt_errors=[];matching_analyses=0
        if bulk:
            fallback=Client(cache_root)
            try:results.append(mgnify_ena_contig(fallback,location,cached_only=True))
            except (ValueError,Unresolved):pass
            finally:fallback.session.close()
            if len(results)>before:continue
        assembly = location['assembly_accession']
        analyses_url = 'https://www.ebi.ac.uk/metagenomics/api/v1/assemblies/' + assembly + '/analyses?format=json'
        try:
            for analysis in mgnify_pages(client, analyses_url):
                version = str(analysis['attributes'].get('pipeline-version'))
                if bulk and abs(float(version) - float(location['pipeline_version'])) > 0.0001:
                    continue
                matching_analyses+=1
                contig_url = 'https://www.ebi.ac.uk/metagenomics/api/v1/analyses/' + analysis['id'] + '/contigs/' + urllib.parse.quote(location['contig_name'], safe='')
                try:
                    if version == '5.0':
                        records = list(fasta_records(io.StringIO(nucleotide_text(client, contig_url))))
                        if len(records) != 1 or records[0][0].split()[0] != location['contig_name']:
                            raise ValueError('Contig response ID mismatch')
                        header, sequence = records[0]
                    else:
                        header, sequence, contig_url = mgnify_processed_contig(
                            client, analysis, location['contig_name'], cache_root)
                    if bulk and len(sequence) != int(location['contig_length']):
                        raise ValueError('Contig length differs from release metadata')
                    if max(int(location['start']), int(location['end'])) > len(sequence):
                        raise ValueError('Protein coordinates exceed contig length')
                    results.append(dict(nucleotide_id=header.split()[0], header=header, sequence=sequence,
                                        source_url=contig_url, protein_metadata_url=url, location=location,
                                        analysis_accession=analysis['id'],
                                        sequence_kind='full_assembly_contig',
                                        metadata_release=MGNIFY_RELEASE if bulk else None,
                                        evidence='MGnify_release_exact_accession_occurrence' if bulk else 'MGnify_exact_protein_and_occurrence'))
                    break
                except (requests.RequestException, ValueError, Unresolved) as error:
                    failures.append(str(error));attempt_errors.append(error)
                    if retryable(error):transport_errors.append(error)
        except (requests.RequestException, ValueError, Unresolved) as error:
            failures.append(str(error));attempt_errors.append(error)
            if retryable(error):transport_errors.append(error)
        # Missing analyses/file relationships can still expose the exact original
        # versioned ENA contig. Exhausted MGnify transfers may use this same
        # authoritative parent; if both routes fail transport errors survive.
        if bulk and len(results)==before:
            try:
                fallback=Client(cache_root)
                try:results.append(mgnify_ena_contig(fallback,location))
                finally:fallback.session.close()
            except (requests.RequestException,ValueError,Unresolved) as error:
                failures.append(str(error));attempt_errors.append(error)
                if retryable(error):transport_errors.append(error)
        if len(results)==before:
            reason=('request_error' if any(retryable(e) for e in attempt_errors) else
                    'no_MGnify_compatible_analysis' if not matching_analyses else
                    'MGnify_contig_validation_failed' if any(isinstance(e,ValueError) for e in attempt_errors) else
                    'needs_MGnify_processed_assembly_download')
            unresolved.append(dict(location=location,reason=reason,errors=[str(e) for e in attempt_errors]))
    if not results:
        if transport_errors:raise transport_errors[-1]
        raise Unresolved(unresolved[0]['reason'] if unresolved else 'needs_MGnify_processed_assembly_download',
                         json.dumps(unresolved) if unresolved else '; '.join(failures) or accession)
    return MgnifyResults(results,unresolved)


def persistent_http_cache(args):
    """Require an explicit shared cache; job output is never a cache fallback."""
    value = getattr(args, 'http_cache', None)
    if value is None:
        raise ValueError('An explicit shared --http-cache is required')
    path = Path(value).resolve()
    output = Path(args.root).resolve()
    if path == output or output in path.parents:
        raise ValueError('Shared --http-cache must be outside the job output directory')
    return path


def parallel_mgnify_results(rows, args, workers):
    """Resolve concurrently; return results to the sole SQLite-writing thread."""
    local = threading.local()
    clients = []
    clients_lock = threading.Lock()
    def resolve(row):
        if not hasattr(local, 'client'):
            local.client = Client(persistent_http_cache(args))
            with clients_lock:
                clients.append(local.client)
        return resolve_mgnify(local.client, row[0], row[1], args.mgnify_cache)
    iterator = iter(rows)
    factor = default_value(__file__, 'mgnify_queue_factor')
    interval = default_value(__file__, 'mgnify_progress_seconds')
    try:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            pending = {}
            def submit():
                row = next(iterator, None)
                if row is None:
                    return False
                pending[pool.submit(resolve, row)] = row[0]
                return True
            for _ in range(workers*factor):
                if not submit():
                    break
            while pending:
                completed, _ = wait(pending, timeout=interval, return_when=FIRST_COMPLETED)
                if not completed:
                    yield None, None
                for future in completed:
                    protein = pending.pop(future)
                    yield protein, future
                    submit()
    finally:
        for client in clients:
            client.session.close()


class Runner:
    def __init__(self, args, source):
        self.args, self.source = args, source
        cache_path = persistent_http_cache(args)
        self.directory = args.root / source
        self.directory.mkdir(parents=True, exist_ok=True)
        self.client = Client(cache_path)
        self.db = sqlite3.connect(self.directory / 'state.sqlite',
                                 timeout=default_value(__file__, 'state_sqlite_timeout_seconds'))
        self.db.execute('CREATE TABLE IF NOT EXISTS tasks(protein TEXT PRIMARY KEY, expected TEXT, priority INTEGER, status TEXT, detail TEXT, records TEXT)')
        self.db.execute('CREATE TABLE IF NOT EXISTS contigs(id TEXT PRIMARY KEY, path TEXT, sha256 TEXT, length INTEGER, metadata TEXT)')
        self.db.commit()
        self.mapping = {}
        if args.mapping:
            with args.mapping.open() as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    self.mapping.setdefault(row['protein_id'], []).append(row)
        self.catalogue = None
        self.img_cache = None

    def load_gff_mapping(self):
        if not self.args.gff:
            return
        if not self.args.fasta:
            raise ValueError('--gff requires --fasta with full nucleotide contigs')
        native = {}
        for (protein,) in self.db.execute('SELECT protein FROM tasks'):
            key = jgi_native(protein) if self.source == 'jgi' else protein
            native[key] = protein
        with self.args.gff.open() as handle:
            for line in handle:
                if line.startswith('#'):
                    continue
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 9 or fields[2] != 'CDS':
                    continue
                attributes = dict(x.split('=', 1) for x in fields[8].split(';') if '=' in x)
                keys = []
                for name in ['ID', 'protein_id', 'locus_tag', 'Name']:
                    keys.extend(urllib.parse.unquote(attributes.get(name, '')).split(','))
                for key in keys:
                    if key in native:
                        self.mapping.setdefault(native[key], []).append(dict(protein_id=native[key], contig_id=fields[0]))

    def seed(self):
        if self.db.execute('SELECT COUNT(*) FROM tasks').fetchone()[0]:
            return
        with (self.directory / 'proteins.tsv').open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                self.db.execute('INSERT INTO tasks VALUES (?,?,?,?,?,?)',
                                (row['protein_id'], None if getattr(self.args,'accessions_only',False) else row['sequence'], int(row['priority']), 'pending', '', '[]'))
        self.db.commit()

    def resolve(self, protein, expected):
        if protein in self.mapping:
            results = []
            for mapping in self.mapping[protein]:
                if mapping.get('nucleotide_url'):
                    records = list(fasta_records(io.StringIO(nucleotide_text(self.client, mapping['nucleotide_url']))))
                    matches = [r for r in records if r[0].split()[0] == mapping['contig_id']]
                    if len(matches) != 1:
                        raise Unresolved('mapped_contig_not_found', mapping['contig_id'])
                    header, sequence = matches[0]
                    results.append(dict(nucleotide_id=mapping['contig_id'], header=header, sequence=sequence,
                                        source_url=mapping['nucleotide_url'], evidence='supplied_verified_mapping', sequence_kind='full_mapped_contig'))
                elif mapping.get('nucleotide_accession'):
                    results.append(nucleotide_accession(self.client, mapping['nucleotide_accession']))
                elif self.args.fasta:
                    if self.catalogue is None:
                        self.catalogue = make_catalogue_index(self.client, self.args.fasta.resolve().as_uri(), self.args.fasta.suffix == '.gz')
                    header, sequence = catalogue_record(*self.catalogue, mapping['contig_id'])
                    results.append(dict(nucleotide_id=mapping['contig_id'], header=header, sequence=sequence,
                                        source_url=str(self.args.fasta), evidence='supplied_verified_mapping', sequence_kind='full_mapped_contig'))
            if not results:
                raise Unresolved('incomplete_mapping', protein)
            return results
        if self.source == 'mgnify':
            return resolve_mgnify(self.client, protein, expected, self.args.mgnify_cache)
        if self.source == 'nr':
            return resolve_nr(self.client, protein, expected)
        if self.source in ['agnostos', 'metaclust']:
            return direct_accessions(self.client, protein, expected)
        if self.source in ['mgv', 'gpd']:
            if self.catalogue is None:
                url = MGV_BASE + 'mgv_contigs.fna' if self.source == 'mgv' else GPD_BASE + 'GPD_sequences.fa.gz'
                print(now(), 'CATALOGUE', url, flush=True)
                self.catalogue = make_catalogue_index(self.client, url, self.source == 'gpd')
            contig = protein.rsplit('_', 1)[0] if self.source == 'mgv' else protein.removeprefix('GPD_proteome_').rsplit('_', 1)[0]
            header, sequence = catalogue_record(*self.catalogue, contig)
            return [dict(nucleotide_id=contig, header=header, sequence=sequence,
                         source_url=MGV_BASE+'mgv_contigs.fna' if self.source == 'mgv' else GPD_BASE+'GPD_sequences.fa.gz',
                         evidence='published_catalogue_protein_genome_identifier', sequence_kind='full_catalogue_nucleotide_record')]
        if self.source in ['src', 'merc']:
            run = re.search(r'[SED]RR\d+', protein)
            raise Unresolved('protein_level_assembly_no_original_nucleotide_contig', run.group() if run else protein)
        if self.source == 'jgi':
            from scripts.deepclust.providers.img.img_project_cache import ProjectCache
            if self.img_cache is None:
                self.img_cache=ProjectCache(self.args.project_cache)
            cache=self.img_cache
            native=jgi_native(protein)
            project=jgi_project(protein)
            records=cache.retrieve_gene(project,native) if project else []
            if records:return records
            raise Unresolved('needs_JGI_gene_scaffold_map_and_fna', native)
        if self.args.fasta and self.source in ['metaeuk', 'topaz']:
            if self.source == 'topaz' and not self.args.fasta.is_file():
                from scripts.deepclust.providers.catalogues.retrieve_topaz_contigs import restore_assembly
                restore_assembly(self.args.fasta, self.client)
            if self.catalogue is None:
                self.catalogue = make_catalogue_index(self.client, self.args.fasta.resolve().as_uri(), self.args.fasta.suffix == '.gz')
            if self.source == 'metaeuk':
                match = re.search(r'_([SED]RR\d+_k\d+_\d+)_', protein)
                if not match:
                    raise Unresolved('contig_id_not_parsed', protein)
                contig = match.group(1)
            else:
                contig = protein.removeprefix('TOPAZ_').rsplit('_gene', 1)[0]
            header, sequence = catalogue_record(*self.catalogue, contig)
            return [dict(nucleotide_id=contig, header=header, sequence=sequence, source_url=str(self.args.fasta),
                         sequence_kind='full_source_contig', evidence='exact_source_header_contig_id')]
        raise Unresolved('needs_source_assembly_contig_mapping', protein)

    def store(self, record):
        sequence = record.pop('sequence').upper()
        validate_nucleotide(sequence)
        key = record['nucleotide_id']
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        old = self.db.execute('SELECT sha256 FROM contigs WHERE id=?', (key,)).fetchone()
        if old and old[0] != digest:
            raise ValueError('Conflicting nucleotide sequences for ' + key)
        folder = self.directory / 'contigs'
        folder.mkdir(exist_ok=True)
        target = folder / (hashlib.sha256(key.encode()).hexdigest()[:24] + '.fna')
        if not target.exists():
            temp = Path(str(target) + '.partial')
            with temp.open('w') as out:
                out.write('>' + record['header'] + '\n')
                for i in range(0, len(sequence), 80):
                    out.write(sequence[i:i+80] + '\n')
            temp.replace(target)
        record.update(length=len(sequence), sha256=digest, path=str(target))
        self.db.execute('INSERT OR IGNORE INTO contigs VALUES (?,?,?,?,?)', (key, str(target), digest, len(sequence), json.dumps(record)))
        return record

    def snapshot(self, running=True):
        counts = dict(self.db.execute('SELECT status, COUNT(*) FROM tasks GROUP BY status').fetchall())
        final_status = 'complete' if set(counts).issubset({'downloaded'}) else 'finished_with_unresolved'
        if counts.get('pending'):
            final_status = 'partial'
        result = dict(source=self.source, updated=now(), status='running' if running else final_status,
                      proteins=sum(counts.values()), counts=counts,
                      contigs=self.db.execute('SELECT COUNT(*) FROM contigs').fetchone()[0])
        write_json(self.directory / 'status.json', result)
        print(now(), json.dumps(result), flush=True)
        return result

    def export(self):
        with (self.directory / 'protein_to_contig.tsv').open('w') as out, (self.directory / 'unresolved.tsv').open('w') as missing:
            writer = csv.writer(out, delimiter='\t', lineterminator='\n')
            writer.writerow(['protein_id', 'nucleotide_id', 'nucleotide_length', 'fasta_path', 'source_url', 'evidence'])
            unresolved = csv.writer(missing, delimiter='\t', lineterminator='\n')
            unresolved.writerow(['protein_id', 'status', 'reason'])
            for protein, status, detail, records in self.db.execute('SELECT protein,status,detail,records FROM tasks ORDER BY priority'):
                # Keep successful links from a partially retrieved protein while
                # reporting its failed links separately in unresolved.tsv.
                for record in json.loads(records):
                    writer.writerow([protein, record['nucleotide_id'], record['length'], record['path'], record['source_url'], record['evidence']])
                if status != 'downloaded':
                    unresolved.writerow([protein, status, detail])
        temp = self.directory / 'full_contigs.fna.partial'
        with temp.open('wb') as out:
            for (path,) in self.db.execute('SELECT path FROM contigs ORDER BY id'):
                with open(path, 'rb') as inp:
                    import shutil
                    shutil.copyfileobj(inp, out, 2**20)
        temp.replace(self.directory / 'full_contigs.fna')

    def run(self):
        self.seed()
        self.load_gff_mapping()
        if self.args.retry_unresolved:
            self.db.execute("UPDATE tasks SET status='pending' WHERE status NOT IN ('downloaded','pending')")
            self.db.commit()
        rows = self.db.execute("SELECT protein,expected FROM tasks WHERE status='pending' ORDER BY priority").fetchall()
        if self.args.limit:
            rows = rows[:self.args.limit]
        self.snapshot()
        last = time.monotonic()
        workers = getattr(self.args, 'mgnify_workers', default_value(__file__, 'mgnify_workers'))
        parallel = self.source=='mgnify' and workers>1 and not self.mapping
        work = parallel_mgnify_results(rows, self.args, workers) if parallel else rows
        for protein, payload in work:
            if protein is None:
                self.snapshot()
                last = time.monotonic()
                continue
            prior=self.db.execute('SELECT records FROM tasks WHERE protein=?',(protein,)).fetchone()
            records=json.loads(prior[0]) if self.source=='mgnify' else []
            try:
                resolved = payload.result() if parallel else self.resolve(protein, payload)
                if not resolved:raise Unresolved('no_nucleotide_records',protein)
                for item in resolved:
                    stored=self.store(dict(item))
                    if self.source=='mgnify':
                        key=mgnify_location_key(stored['location']) if stored.get('location') else (stored['nucleotide_id'],)
                        prior_keys={mgnify_location_key(r['location']) if r.get('location') else (r['nucleotide_id'],):r for r in records}
                        if key in prior_keys:
                            if prior_keys[key]['sha256']!=stored['sha256']:raise ValueError('Conflicting MGnify occurrence sequence')
                            continue
                    records.append(stored)
                if not records:
                    raise Unresolved('no_nucleotide_records', protein)
                missing=getattr(resolved,'unresolved_occurrences',[])
                status, detail = ('partially_downloaded',json.dumps(missing)) if missing else ('downloaded','')
            except Unresolved as error:
                status, detail = error.reason, error.detail
                if self.source=='mgnify' and records:status='partially_downloaded'
                elif self.source!='mgnify':records=[]
            except Exception as error:
                status, detail = 'error', repr(error)
                if self.source=='mgnify' and records:status='partially_downloaded'
                elif self.source!='mgnify':records=[]
            self.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                            (status, detail, json.dumps(records), protein))
            self.db.commit()
            if time.monotonic() - last >= 30:
                self.snapshot()
                last = time.monotonic()
        self.export()
        self.snapshot(running=False)


def main(source):

    parser = ArgumentParser(source_id=__file__, description='Retrieve full nucleotide contigs for ' + source)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--mapping', type=Path, help='TSV: protein_id, contig_id, nucleotide_url or nucleotide_accession')
    parser.add_argument('--fasta', type=Path, help='Local full-contig FASTA paired with --mapping')
    parser.add_argument('--gff', type=Path, help='Source GFF3: map CDS IDs to full contigs in --fasta')
    parser.add_argument('--project-cache',type=Path,required=source == 'jgi',help='Shared persistent IMG project cache')
    parser.add_argument('--mgnify-cache',type=Path,required=source == 'mgnify',
                        help='Persistent MGnify metadata occurrence and assembly cache')
    parser.add_argument('--limit', type=int, default=default_value(__file__, 'limit'), help='0 processes all proteins, in best-hit order')
    parser.add_argument('--retry-unresolved', action='store_true')
    parser.add_argument('--accessions-only', action='store_true',help='Map exact official IDs without a supplied amino-acid sequence; no translation validation')
    parser.add_argument('--http-cache',type=Path,required=True,help='Persistent HTTP/catalogue cache shared across jobs')
    parser.add_argument('--mgnify-workers',type=int,default=default_value(__file__,'mgnify_workers'),
                        help='Concurrent MGnify retrievals; shared host pacing and assembly cache locks remain active')
    args = parser.parse_args()
    if args.mgnify_workers<1:
        parser.error('--mgnify-workers must be positive')
    lock_dir = args.root / source
    lock_dir.mkdir(parents=True, exist_ok=True)
    with (lock_dir / 'worker.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        Runner(args, source).run()
