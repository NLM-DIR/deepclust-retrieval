"""Metadata-only protein-to-parent mapping, with bounded batches and durable results.

No adapter in this module fetches a nucleotide sequence. Complete means that the
adapter's documented metadata lookup finished, not an exhaustive global census.
"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from contextlib import closing, nullcontext
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import time
from types import SimpleNamespace
from urllib.parse import urlencode, urlsplit, parse_qsl, urlunsplit

from scripts.deepclust.common import nucleotide_common as common
from scripts.deepclust.common.script_config import _load

SUPPORTED = {'jgi', 'agnostos', 'nr', 'mgnify', 'metaclust'}
POLICY = 'metadata_only_v1'
FIELDS = ['input_row', 'protein_id', 'provider', 'nucleotide_id', 'nucleotide_length',
          'taxon', 'assembly', 'sequence_kind', 'status', 'reason', 'evidence_json']


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def file_sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def failure(error):
    # Never serialize subprocess argv or authentication response bodies.
    if isinstance(error, sqlite3.OperationalError):
        code = getattr(error, 'sqlite_errorcode', 0) & 255
        if code in (sqlite3.SQLITE_BUSY, sqlite3.SQLITE_LOCKED) or str(error) in ('database is locked', 'database table is locked'):
            return 'sqlite_busy' if code != sqlite3.SQLITE_LOCKED else 'sqlite_locked'
        return 'sqlite_operational_error:' + getattr(error, 'sqlite_errorname', 'unknown')
    if isinstance(error, common.Unresolved):
        return error.reason
    status = getattr(getattr(error, 'response', None), 'status_code', None)
    return type(error).__name__ + (f':HTTP_{status}' if status else '')


def outcome(records=(), reason='', complete=True):
    records = list(records)
    return dict(records=records, reason=reason, complete=bool(complete),
                status=('assembly_only' if all(r.get('sequence_kind')=='assembly_only' for r in records) else
                        'mapped' if all(r.get('nucleotide_length') for r in records) else 'length_unresolved')
                if records else 'unresolved')


def record(identifier, length, kind, evidence, **context):
    if not identifier or any(c.isspace() for c in identifier):
        raise ValueError('Invalid nucleotide identifier')
    if length is not None and (isinstance(length, bool) or not str(length).isdigit() or int(length) <= 0):
        raise ValueError('Invalid full nucleotide length')
    return dict(nucleotide_id=identifier, nucleotide_length=int(length) if length is not None else None,
                sequence_kind=kind, evidence=evidence, **context)


class MetadataClient(common.Client):
    """Use existing retries/pacing, but retain no per-request files or sequences."""
    def __init__(self, root, defaults, sources, email):
        super().__init__(root, runtime=defaults['nucleotide_common.py'], contact_email=email)
        self.email = email
        self.sources = sources

    def download(self, *args, **kwargs):
        raise RuntimeError('File/sequence download prohibited in mapping-only mode')

    def text(self, url):
        parsed = urlsplit(url)
        if parsed.hostname == 'eutils.ncbi.nlm.nih.gov':
            params = dict(parse_qsl(parsed.query))
            # The public protein record may contain AA incidentally, but never fetch DNA.
            if parsed.path.endswith('efetch.fcgi') and params.get('db') != 'protein':
                raise RuntimeError('Nucleotide efetch prohibited in mapping-only mode')
            params['email'] = self.email
            url = urlunsplit(parsed._replace(query=urlencode(params)))
        with self.request(url) as response:
            return response.text


class Store:
    """A single permanent metadata file, independent of job output directories."""
    def __init__(self, path, timeout):
        self.db = sqlite3.connect(path, timeout=timeout)
        self.db.execute('CREATE TABLE IF NOT EXISTS results(scope TEXT,provider TEXT,protein TEXT,'
                        'payload TEXT,checked TEXT,PRIMARY KEY(scope,provider,protein))')
        self.db.commit()

    def get(self, scope, provider, protein):
        row = self.db.execute('SELECT payload FROM results WHERE scope=? AND provider=? AND protein=?',
                              (scope, provider, protein)).fetchone()
        return json.loads(row[0]) if row else None

    def put(self, scope, provider, protein, value, commit=True):
        # Preserve established parents if a later partial attempt fails. Conflicting
        # lengths are explicit errors, never silently replaced.
        old = self.get(scope, provider, protein)
        records = {}
        combined=(old or {}).get('records', []) + value['records']
        if any(r.get('nucleotide_id') for r in combined):
            # Once verified contigs exist, provisional assembly-only rows must
            # not keep their protein marked length-unresolved. The complete
            # historical assembly relationships remain in the assembly index.
            combined=[r for r in combined if r.get('sequence_kind')!='assembly_only']
        for r in combined:
            key = (r['nucleotide_id'], r.get('taxon', ''), r.get('assembly', ''), r['sequence_kind'])
            previous = records.get(key)
            if previous and previous.get('nucleotide_length') and r.get('nucleotide_length'):
                if previous['nucleotide_length'] != r['nucleotide_length']:
                    raise ValueError('Conflicting full lengths for one versioned parent')
            if not previous or r.get('nucleotide_length'):
                records[key] = r
        value = outcome(records.values(), value['reason'], value['complete'])
        with self.db if commit else nullcontext():
            self.db.execute('INSERT OR REPLACE INTO results VALUES (?,?,?,?,?)',
                            (scope, provider, protein, json.dumps(value, sort_keys=True), common.now()))
        return value

    def close(self):
        self.db.close()


def ncbi_summaries(client, ids, sources, email, batch_size):
    result = {}
    ids = list(dict.fromkeys(ids))
    for start in range(0, len(ids), batch_size):
        group = ids[start:start+batch_size]
        url = sources['metadata_mapping.py']['ncbi_summary_url'] + '?' + urlencode(
            dict(db='nuccore', id=','.join(group), retmode='json', email=email, tool='deepclust_metadata'))
        data = client.json(url).get('result', {})
        if 'uids' not in data:
            raise common.Unresolved('ncbi_summary_schema_error')
        for uid in data['uids']:
            item = data[uid]
            identifier = item.get('accessionversion')
            # Do not silently follow an accession/version replacement.
            if identifier in group and item.get('slen') and int(item['slen']) > 0:
                result[identifier] = dict(length=int(item['slen']), metadata=item, source_url=url)
    return result


def agnostos(proteins, settings, client, cfg, sources):
    from scripts.deepclust.providers.agnostos.smags_metadata import native_id, lookup, cached_lengths
    ids, results = {}, {}
    smags = [p for p in proteins if native_id(p)]
    if smags:
        index = settings.get('smags_index')
        if index:
            try:
                mapped = lookup(smags, index)
                lengths = cached_lengths(smags, settings['sequence_cache']) if settings.get('sequence_cache') else {}
                for p in smags:
                    rows = [record(r['contig_id'], lengths.get((p,r['contig_id'],r['assembly'])), 'genomic_scaffold',
                                   dict(method='SMAGs_v1_exact_GFF_mRNA_ID', **r), assembly=r['assembly'])
                            for r in mapped[p]]
                    complete = bool(rows) and all(r['nucleotide_length'] for r in rows)
                    results[p] = outcome(rows, '' if complete else 'full_contig_length_not_in_GFF' if rows else
                                         'exact_gene_id_absent_from_SMAGs_GFF', complete=complete)
            except Exception as error:
                results.update({p: outcome(reason='SMAGs_index:'+failure(error), complete=False) for p in smags})
        else:
            results.update({p: outcome(reason='SMAGs_metadata_index_not_configured', complete=False) for p in smags})
    for protein in proteins:
        if protein in results:
            continue
        match = re.fullmatch(r'AGNOSTOS_(?:RS|GB)_GC[AF]_\d+\.\d+_(.+)_\d+_[+-]_\d+_\d+_orf-.+', protein)
        if match and re.fullmatch(r'[A-Z][A-Z_]{0,10}\d{5,12}\.\d+', match[1]):
            ids[protein] = match[1]
        else:
            results[protein] = outcome(reason='AGNOSTOS_source_metadata_adapter_required', complete=False)
    error = ''
    try:
        summaries = ncbi_summaries(client, ids.values(), sources, cfg['contact_email'], cfg['mapping_only']['batch_size'])
    except Exception as e:
        summaries, error = {}, failure(e)
    for protein, identifier in ids.items():
        item = summaries.get(identifier)
        evidence = dict(method='AGNOSTOS_GTDB_encoded_versioned_contig', summary=item)
        results[protein] = outcome([record(identifier, item['length'] if item else None,
            'genomic_scaffold' if item and item['metadata'].get('biomol') == 'genomic' else 'nucleotide_record', evidence)],
            error or ('' if item else 'exact_nucleotide_version_not_returned'), complete=bool(item))
    return results


def nr(proteins, settings, client, cfg, sources):
    from scripts.deepclust.providers.ncbi.nr_internal_id import internal_links
    mappings, errors, done = {}, {}, {}
    # Complete public IPG phase before any internal query.
    for p in proteins:
        try:
            mappings[p] = common.map_nr_public(client, p, None)
            done[p] = all(r.get('public_mapping_complete', True) for r in mappings[p])
            if not done[p]: errors[p] = 'public_mapping_incomplete'
        except Exception as e:
            mappings[p], errors[p], done[p] = [], failure(e), False
    mode = settings.get('mapping_mode')
    if mode not in ('public_only', 'public_then_internal'):
        raise ValueError('NR mapping_mode must be explicitly configured')
    if mode == 'public_then_internal':
        supported = {p.removeprefix('NR_'): p for p in proteins if re.fullmatch(r'(?:NR_)?[A-Z][A-Z_]*\d+\.\d+', p)}
        if supported:
            values = json.loads(Path(settings['internal_config']).read_text())
            site = json.loads(Path(values['site_config']).read_text())
            for name, section, key in [('server','hosts','id_server'),('database','ncbi','id_database'),('user','ncbi','user')]:
                if not values.get(name): values[name] = site[section][key]
            if not values.get('glink_url'):values['glink_url']=site.get('ncbi',{}).get('glink_url')
            if not values.get('glink_url'):raise ValueError('GLink endpoint is required in NR or site configuration')
            for name in ('connection_script', 'sql_client'):
                values[name] = Path(values[name])
            values['output'] = client.root  # no files created by the internal query
            links, internal_errors, _ = internal_links(SimpleNamespace(**values), list(supported), retain_query_files=False)
            for accession, p in supported.items():
                mappings[p].extend(dict(r, evidence='NCBI_ID_GLink_ID') for r in links[accession])
                if accession in internal_errors:
                    errors[p] = 'internal_ID_mapping_error'; done[p] = False
    identifiers = [r['nucleotide_accession'] for rows in mappings.values() for r in rows if not r.get('nucleotide_length')]
    try:
        summaries = ncbi_summaries(client, identifiers, sources, cfg['contact_email'], cfg['mapping_only']['batch_size'])
        summary_error = ''
    except Exception as e:
        summaries, summary_error = {}, failure(e)
    results = {}
    for p in proteins:
        records = []
        for r in mappings[p]:
            identifier = r['nucleotide_accession']; item = summaries.get(identifier)
            length = r.get('nucleotide_length') or (item['length'] if item else None)
            evidence = dict(mapping=r, summary=item, mapping_policy='public_IPG_then_ID_GLink_ID_union_v2',
                internal_capability='versioned_protein_accessions_via_ID_GLink_ID' if mode == 'public_then_internal' else 'not_configured')
            kind = 'genomic_scaffold' if item and item['metadata'].get('biomol') == 'genomic' else 'nucleotide_record'
            records.append(record(identifier, length, kind, evidence))
        incomplete_length = any(not r['nucleotide_length'] for r in records)
        reason = errors.get(p, '') or ((summary_error or 'exact_nucleotide_version_not_returned') if incomplete_length else '')
        results[p] = outcome(records, reason or ('' if records else 'no_official_parent_returned'), done[p] and not incomplete_length)
    return results


def img_export_sequence_kind(row):
    analysis = (row.get('analysis_type') or '').lower()
    if 'metatranscriptome' in analysis:return 'transcript_contig'
    if 'metagenome' in analysis:return 'genomic_scaffold'
    return 'original_scaffold'


def img(proteins, settings, client, cfg, sources):
    from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
    from scripts.deepclust.providers.img.img_project_cache import ProjectCache
    from scripts.deepclust.providers.img.retrieve_img_batch import resolve_taxa
    from scripts.deepclust.providers.img.img_batch_mapping import ParallelBatchMapper, discover_taxa
    options = json.loads(Path(settings['config']).read_text())
    mapping_cfg = options['mapping']
    controls = json.loads(Path(mapping_cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
    results = {}
    cache = MappingCache(options['mapping_cache'], options['cache_timeout_seconds'])
    projects = ProjectCache(options['project_cache'], readonly=True)
    started = time.monotonic()
    def progress(stage, **counts):
        print(json.dumps(dict(provider='jgi', stage=stage, proteins=len(proteins),
            elapsed_seconds=round(time.monotonic()-started, 3), **counts)), flush=True)
    try:
        resolved = resolve_taxa(proteins, cache, projects, options['catalogue'])
        local = {'matches': {}}
        if options.get('local_metadata_export'):
            from scripts.deepclust.providers.img.img_local_metadata import cache_export_mappings
            needed = [p for p in proteins if not resolved[p]['taxon'] or
                not cache.lookup(resolved[p]['taxon'], resolved[p]['native'])]
            progress('local_export_mapping', pending=len(needed))
            local = cache_export_mappings(needed, resolved, cache, options['local_metadata_export'])
            progress('local_export_mapping_finished', matched=len(local['matches']),
                stored=local['stored'], ambiguous=local['ambiguous'])
            resolved = resolve_taxa(proteins, cache, projects, options['catalogue'])
            for protein in local['stored_proteins']:
                records = [record(r['scaffold_id'], r['scaffold_length'], img_export_sequence_kind(r),
                    dict(method='IMG_local_protein_metadata_export', row=r,
                         source_directory=options['local_metadata_export']['protein_directory'],
                         release=options['local_metadata_export']['release']),
                    taxon=str(r['taxon_id'])) for r in local['matches'][protein]]
                results[protein] = outcome(records)
        unknown = [r for p,r in resolved.items() if p not in results and not r['taxon'] and r['reason'] != 'taxon_ambiguous']
        progress('local_taxa_resolved', unknown_taxa=len(unknown))
        if unknown:
            try:
                discovery_failures = {}
                discovered = discover_taxa(mapping_cfg, controls, unknown, cache, failures=discovery_failures)
                for r in unknown:
                    taxa = discovered[r['protein']]
                    if len(taxa) == 1: r['taxon'] = next(iter(taxa))
                    else: r['reason'] = 'taxon_ambiguous' if taxa else discovery_failures.get(r['protein'], 'protein_not_returned_by_gene_search')
            except Exception as e:
                for r in unknown: r['reason'] = failure(e)
            progress('taxon_discovery_finished')
        pending = []
        for p, row in resolved.items():
            if p in results: continue
            if row['taxon']: pending.append(row)
            else: results[p] = outcome(reason=row['reason'], complete=False)
        mapper = ParallelBatchMapper(mapping_cfg, controls)
        try:
            window = mapping_cfg['mapping_batch_size'] * mapping_cfg['mapping_workers']
            for start in range(0, len(pending), window):
                mapped = mapper.map_rows(pending[start:start+window])
                for value in mapped:
                    row = value['row']
                    project = row.get('project_metadata', {})
                    kind = 'transcript_contig' if 'transcriptome' in project.get('project_type','').lower() else 'genomic_scaffold'
                    records = [record(r['scaffold'], r.get('length'), kind,
                        dict(method='IMG_official_identifier_relationship', source=r['url'], project=project), taxon=row['taxon'])
                        for r in value['links']]
                    results[row['protein']] = outcome(records, value.get('reason', ''), bool(records))
                cached = sum(bool(v.get('mapping_cache_hit')) for v in mapped)
                progress('scaffold_mapping_finished', processed=min(start+window, len(pending)),
                    cached_proteins=cached, live_proteins=len(mapped)-cached,
                    mapping_workers=mapping_cfg['mapping_workers'])
        except Exception as e:
            # BatchMapper persists successful positives before raising; retry reads them.
            for row in pending:
                saved = cache.lookup(row['taxon'], row['native'])
                project = row.get('project_metadata', {})
                kind = 'transcript_contig' if 'transcriptome' in project.get('project_type','').lower() else 'genomic_scaffold'
                records = [record(r['scaffold'], r.get('length'), kind,
                    dict(method='IMG_permanent_mapping_cache', source=saved['source'], project=project), taxon=row['taxon'])
                    for r in saved['links']] if saved else []
                results[row['protein']] = outcome(records, failure(e), False)
        finally:
            mapper.close()
        # Preserve an observed scaffold even if its length is absent and the
        # established remote lookup could not fill it in.
        for protein, rows in local['matches'].items():
            if results.get(protein, {}).get('records'):
                continue
            records = [record(r['scaffold_id'], r['scaffold_length'], img_export_sequence_kind(r),
                dict(method='IMG_local_protein_metadata_export', row=r,
                     source_directory=options['local_metadata_export']['protein_directory'],
                     release=options['local_metadata_export']['release']),
                taxon=str(r['taxon_id'])) for r in rows]
            prior = results.get(protein, {})
            results[protein] = outcome(records, prior.get('reason') or 'full_contig_length_missing', False)
    finally:
        cache.close(); projects.db.close()
    return results


def mgnify_assembly_fallback(results, settings, client):
    """Assembly-only parents must never be reported as recovered contigs."""
    if not settings.get('legacy_assembly_index'):return results
    missing=[p for p,v in results.items() if not v['records']]
    if not missing:return results
    if not hasattr(client,'_mgnify_assemblies'):
        from scripts.deepclust.providers.mgnify.mgnify_assembly_index import AssemblyIndex
        client._mgnify_assemblies=AssemblyIndex(settings['legacy_assembly_index'],settings['sqlite_cache_kib'])
    index=client._mgnify_assemblies;found,stats=index.lookup(missing)
    for p,value in found.items():
        if not value['assembly_accessions']:continue
        evidence=dict(method='MGnify_historical_assembly_table',release=index.receipt['release'],
                      source=index.receipt['source'],missing_assembly_tokens=value['missing_assembly_tokens'])
        results[p]=outcome([dict(nucleotide_id='',nucleotide_length=None,assembly=a,
                                sequence_kind='assembly_only',evidence=evidence) for a in value['assembly_accessions']],
                           'assembly_found_contig_unresolved',complete=False)
    print(json.dumps(dict(stage='legacy_assembly_lookup',**stats)),flush=True)
    return results


def mgnify(proteins, settings, client, cfg, sources):
    release = sources['mgnify_bulk_mapping.py']['RELEASE']
    if settings.get('sqlite_index') or settings.get('scaffold_index') or settings.get('global_index'):
        index_path = settings.get('sqlite_index') or settings.get('scaffold_index') or settings['global_index']
        if not hasattr(client, '_mgnify_index'):
            if settings.get('sqlite_index'):
                from scripts.deepclust.providers.mgnify.mgnify_sqlite_index import SQLiteIndex
                client._mgnify_index = SQLiteIndex(index_path, cache_kib=settings['sqlite_cache_kib'])
            elif settings.get('scaffold_index'):
                from scripts.deepclust.providers.mgnify.mgnify_scaffold_index import ScaffoldIndex
                client._mgnify_index = ScaffoldIndex(index_path)
            else:
                from scripts.deepclust.providers.mgnify.mgnify_global_index import GlobalIndex
                client._mgnify_index = GlobalIndex(index_path, settings['metadata_parquet'])
        identifiers = {}
        for p in proteins:
            match = re.fullmatch(r'(?:Mgnify_)?MGYP(\d+)', p)
            if not match: raise ValueError('Invalid MGYP accession')
            identifiers[p] = int(match[1])
        found, stats = client._mgnify_index.lookup(identifiers.values())
        results = {}
        for p, number in identifiers.items():
            records, errors = [], []
            for location in found[number]:
                try:
                    evidence = dict(method='MGnify_all_protein_metadata_index', release=release,
                        location=location, source=index_path,
                        source_identity=client._mgnify_index.receipt['source'])
                    records.append(record(location['contig_name'], location['contig_length'],
                        'processed_assembly_contig', evidence, assembly=location['assembly_accession']))
                except (KeyError, TypeError, ValueError) as error:
                    errors.append(failure(error))
            missing_length = any(not r['nucleotide_length'] for r in records)
            reason = 'invalid_occurrence_metadata:' + ','.join(sorted(set(errors))) if errors else (
                'full_contig_length_missing' if missing_length else ('' if records else 'not_present_in_pinned_release'))
            results[p] = outcome(records, reason, not errors and not missing_length)
        print(json.dumps(dict(stage='global_index_lookup', **stats)), flush=True)
        return mgnify_assembly_fallback(results,settings,client)
    index = Path(settings['cache']) / ('occurrences.' + release + '.sqlite')
    results = {}
    for p in proteins:
        accession = p.removeprefix('Mgnify_'); match = re.fullmatch(r'MGYP(\d+)', accession)
        if not match: raise ValueError('Invalid MGYP accession')
        locations, indexed = [], False
        if index.exists():
            with closing(sqlite3.connect(index.resolve().as_uri()+'?mode=ro', uri=True)) as db:
                indexed = bool(db.execute('SELECT 1 FROM searched WHERE protein_id=?', (int(match[1]),)).fetchone())
                if indexed:
                    locations = [json.loads(row[0]) for row in db.execute(
                        'SELECT payload FROM occurrences WHERE protein_id=? ORDER BY occurrence_id', (int(match[1]),))]
        url = sources['metadata_mapping.py']['mgnify_protein_url'].format(accession=accession)
        reason = ''
        if not indexed or not locations:
            try:
                data = client.json(url)
                if data.get('mgyp') != accession: raise common.Unresolved('MGnify_returned_different_protein')
                locations = data['study_assembly_contigs']
                indexed = False
            except Exception as e:
                reason = failure(e)
        records = []
        for location in locations:
            identifier = location.get('contig_name')
            evidence = dict(method='MGnify_release_occurrence_metadata' if indexed else 'MGnify_protein_API',
                release=release if indexed else 'live_API', location=location, source=str(index) if indexed else url)
            records.append(record(identifier, location.get('contig_length'), 'processed_assembly_contig',
                                  evidence, assembly=location['assembly_accession']))
        missing = any(not r['nucleotide_length'] for r in records)
        results[p] = outcome(records, reason or ('full_contig_length_not_in_API_metadata' if missing else ''),
                             bool(records) and not missing and indexed)
    return mgnify_assembly_fallback(results,settings,client)


from scripts.deepclust.providers.metaclust.metaclust_img_mapping import map_batch as metaclust_img

ADAPTERS = dict(agnostos=agnostos, nr=nr, jgi=img, mgnify=mgnify, metaclust=metaclust_img)


def scope_for(provider, cfg, sources):
    settings = cfg['providers'].get(provider) or {}
    files = {}
    if provider == 'jgi':
        # Refresh exported metadata after introducing transcript classification;
        # permanent taxon/scaffold relationships remain reusable without HTTP.
        files['mapping_metadata_policy'] = 'GOLD_project_type_v1'
    for key in ('config', 'internal_config', 'img_mapping_config'):
        if settings.get(key):
            try: files[key] = file_sha(settings[key])
            except OSError as error: files[key] = dict(unavailable=type(error).__name__)
    policy = POLICY + '_nr_glink_v2' if provider == 'nr' else POLICY
    return digest(dict(policy=policy, provider=provider, settings=settings, files=files, sources=sources))


def prepare_mgnify(proteins, settings, sources, output):
    """Reuse the existing resumable local metadata scan; never acquire a release."""
    if settings.get('sqlite_index') or settings.get('scaffold_index') or settings.get('global_index') or not settings.get('prepare_metadata') or not settings.get('metadata_parquet'):
        return
    from scripts.deepclust.providers.mgnify.mgnify_bulk_mapping import build_mapping
    root = Path(settings['cache'])
    release = sources['mgnify_bulk_mapping.py']['RELEASE']
    index = root / ('occurrences.'+release+'.sqlite')
    wanted = list(proteins)
    if index.exists():
        with closing(sqlite3.connect(index.resolve().as_uri()+'?mode=ro', uri=True)) as db:
            if db.execute("SELECT 1 FROM sqlite_master WHERE name='searched'").fetchone():
                wanted = [p for p in proteins if not db.execute('SELECT 1 FROM searched WHERE protein_id=?',
                    (int(p.removeprefix('Mgnify_').removeprefix('MGYP')),)).fetchone()]
    if not wanted: return
    parquet = Path(settings['metadata_parquet'])
    if not parquet.is_file(): raise common.Unresolved('configured_metadata_parquet_missing')
    work = output/'work'/'mgnify'; work.mkdir(parents=True, exist_ok=True)
    table = work/'proteins.tsv'
    with table.open('w') as handle:
        handle.write('protein_id\n'+'\n'.join(wanted)+'\n')
    with (root/'bulk.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        build_mapping(root, parquet, table, release=release)


def worker(provider, proteins, cfg, sources, defaults, cache_root, scope, output):
    settings = cfg['providers'].get(provider)
    store = Store(cache_root/'protein_metadata.sqlite', cfg['mapping_only']['cache_timeout_seconds'])
    client = MetadataClient(cache_root, defaults, sources, cfg['contact_email'])
    size = (settings or {}).get('mapping_batch_size', cfg['mapping_only']['batch_size'])
    if not isinstance(size, int) or size < 1:
        raise ValueError('Provider mapping_batch_size must be a positive integer')
    blocked = None
    delays = cfg['mapping_only'].get('batch_retry_delays_seconds', [])
    try:
        if provider == 'jgi' and settings and settings.get('enabled', True):
            img_options = json.loads(Path(settings['config']).read_text())
            mapping = img_options['mapping']
            for key in ('mapping_batch_size', 'mapping_workers'):
                if type(mapping[key]) is not int or mapping[key] < 1:
                    raise ValueError('IMG ' + key + ' must be a positive integer')
            # One provider window must feed all configured HTTP batch workers.
            size = mapping['mapping_batch_size'] * mapping['mapping_workers']
            # One scan across the requested set avoids rereading the 511-GiB
            # export for each HTTP window; the remote mapper still batches.
            if img_options.get('local_metadata_export'):
                size = max(1, len(proteins))
            delays = cfg['mapping_only'].get('batch_retry_delays_seconds',
                mapping.get('retry_delays_seconds', defaults['img_request_retry.py']['retry_delays_seconds']))
        if not isinstance(delays, (list, tuple)) or any(type(v) not in (int,float) or v < 0 for v in delays):
            raise ValueError('Batch retry delays must be configured nonnegative seconds')
        if provider == 'mgnify' and settings and settings.get('enabled', True):
            prepare_mgnify(proteins, settings, sources, output)
        for start in range(0, len(proteins), size):
            group = proteins[start:start+size]
            pending = [p for p in group if not ((v := store.get(scope, provider, p)) and
                       v['complete'] and v['status'] == 'mapped')]
            if not pending: continue
            if settings is None or not settings.get('enabled', True):
                values = {p: outcome(reason='provider_not_configured_or_disabled', complete=False) for p in pending}
            elif provider not in ADAPTERS:
                values = {p: outcome(reason='metadata_only_adapter_unavailable', complete=False) for p in pending}
            elif blocked:
                values = {p: outcome(reason=blocked, complete=False) for p in pending}
            else:
                blocked=retry_adapter_batch(provider,pending,settings,client,cfg,sources,store,scope,delays)
                print(json.dumps(dict(provider=provider, processed=min(start+size,len(proteins)),
                                      total=len(proteins), updated=common.now())), flush=True)
                continue
            # One durable transaction per bounded batch, not a network-filesystem
            # fsync for every individual protein.
            with store.db:
                for p, value in values.items():
                    try: store.put(scope, provider, p, value, commit=False)
                    except ValueError:
                        store.put(scope, provider, p, outcome(reason='conflicting_metadata', complete=False), commit=False)
                    if value['reason'] == 'browser_auth_required': blocked = value['reason']
            print(json.dumps(dict(provider=provider, processed=min(start+size,len(proteins)),
                                  total=len(proteins), updated=common.now())), flush=True)
    finally:
        for name in ('_mgnify_index','_mgnify_assemblies'):
            index=getattr(client,name,None)
            if index is not None:index.close()
        client.session.close(); store.close()


def retry_adapter_batch(provider, pending, settings, client, cfg, sources, store, scope, delays):
    """Checkpoint each attempt; repeat only transient failures, retaining positives."""
    transient={'sqlite_busy','sqlite_locked','network_error','service_unavailable',
               'html_table_unrecognized','html_table_incomplete','batch_mapping_interface_unrecognized',
               'Timeout','ReadTimeout','ConnectTimeout','ConnectionError',
               'HTTPError:HTTP_429','HTTPError:HTTP_500','HTTPError:HTTP_502','HTTPError:HTTP_503','HTTPError:HTTP_504'}
    pending=list(pending)
    for attempt in range(len(delays)+1):
        try:
            values=ADAPTERS[provider](pending,settings,client,cfg,sources)
            if set(values)!=set(pending):raise ValueError('Adapter did not account for every requested protein')
        except Exception as error:
            reason=failure(error)
            print(json.dumps(dict(provider=provider,stage='adapter_error',reason=reason,
                sqlite_errorname=getattr(error,'sqlite_errorname',None),proteins=len(pending))),flush=True)
            values={p:outcome(reason=reason,complete=False) for p in pending}
        # A busy result-store write retries the transaction without repeating HTTP.
        for write_attempt in range(len(delays)+1):
            try:
                with store.db:
                    for protein,value in values.items():
                        try:store.put(scope,provider,protein,value,commit=False)
                        except ValueError:
                            store.put(scope,provider,protein,outcome(reason='conflicting_metadata',complete=False),commit=False)
                break
            except sqlite3.OperationalError as error:
                if failure(error) not in ('sqlite_busy','sqlite_locked') or write_attempt==len(delays):raise
                print(json.dumps(dict(provider=provider,stage='result_store_retry',reason=failure(error),
                    retry=write_attempt+1,delay_seconds=delays[write_attempt])),flush=True)
                time.sleep(delays[write_attempt])
        failed=[p for p,v in values.items() if not v['complete'] and v['reason'] in transient]
        # Authentication is terminal for this provider invocation, never a retry loop.
        if any(v['reason']=='browser_auth_required' for v in values.values()):return 'browser_auth_required'
        if not failed:return
        if attempt==len(delays):
            print(json.dumps(dict(provider=provider,stage='batch_retries_exhausted',proteins=len(failed),
                                  reasons=dict(Counter(values[p]['reason'] for p in failed)))),flush=True)
            return
        print(json.dumps(dict(provider=provider,stage='batch_retry',proteins=len(failed),retry=attempt+1,
            delay_seconds=delays[attempt],reasons=dict(Counter(values[p]['reason'] for p in failed)))),flush=True)
        time.sleep(delays[attempt]);pending=failed


def export(rows, store, scopes, output):
    counts = defaultdict(Counter); unique = set(); mapping_rows = 0
    with (output/'protein_to_nucleotide.tsv.partial').open('w') as all_out, (output/'unresolved.tsv.partial').open('w') as bad_out:
        all_writer = csv.DictWriter(all_out, FIELDS, delimiter='\t', lineterminator='\n')
        bad_writer = csv.DictWriter(bad_out, FIELDS, delimiter='\t', lineterminator='\n')
        all_writer.writeheader(); bad_writer.writeheader()
        for number, (protein, provider) in enumerate(rows, 1):
            value = store.get(scopes[provider], provider, protein) or outcome(reason='not_processed', complete=False)
            if (protein, provider) not in unique:
                unique.add((protein, provider)); counts[provider]['proteins'] += 1
                counts[provider]['mapped_with_length' if value['status']=='mapped' else 'unresolved'] += 1
                if value['status']=='assembly_only':counts[provider]['assembly_only'] += 1
                if not value['complete']: counts[provider]['incomplete_metadata_lookup'] += 1
            for r in value['records'] or [{}]:
                row = dict(input_row=number, protein_id=protein, provider=provider, status=value['status'], reason=value['reason'])
                row.update({k:r.get(k, '') for k in FIELDS if k in r})
                row['evidence_json'] = json.dumps(r.get('evidence', {}), sort_keys=True)
                all_writer.writerow(row)
                if value['status'] != 'mapped' or not value['complete']: bad_writer.writerow(row)
                mapping_rows += bool(r)
    for name in ('protein_to_nucleotide.tsv', 'unresolved.tsv'):
        (output/(name+'.partial')).replace(output/name)
    return dict(input_rows=len(rows), unique_proteins=len(unique), mapping_rows=mapping_rows,
        providers={k:dict(v) for k,v in counts.items()}, nucleotide_sequences_downloaded=0, translation_performed=False,
        output_sha256={name:file_sha(output/name) for name in ('protein_to_nucleotide.tsv', 'unresolved.tsv')},
        occurrence_scope='All returned metadata parents; API, cache and release scopes retained per row; not a global occurrence census')


def run(args, cfg, rows):
    controls = cfg['mapping_only']
    if controls['batch_size'] < 1 or controls['cache_timeout_seconds'] <= 0:
        raise ValueError('Invalid mapping-only batching/cache settings')
    sources = _load('source_releases.json', cfg.get('sources_file'))
    defaults = _load('runtime_defaults.json', cfg.get('defaults_file'))
    # Freeze execution fingerprints before workers start, even if code is edited
    # in this checkout while a long metadata scan is running.
    code_sha256 = file_sha(__file__)
    grouped = defaultdict(list)
    for p, provider in dict.fromkeys(rows): grouped[provider].append(p)
    if args.plan:
        print(json.dumps(dict(mode='mapping_only', input_rows=len(rows),
            providers={p:dict(proteins=len(v), adapter_available=p in SUPPORTED) for p,v in grouped.items()},
            sequence_downloads=False, batch_size=controls['batch_size']), indent=2))
        return 0
    output, cache_root = args.output.resolve(), args.cache.resolve()
    output.mkdir(parents=True, exist_ok=True); cache_root.mkdir(parents=True, exist_ok=True)
    scopes = {p:scope_for(p,cfg,sources) for p in grouped}
    identity = dict(mode=POLICY, input_sha256=file_sha(args.input), configuration=cfg,
                    provider=args.provider, scopes=scopes, runtime_sha256=digest(defaults))
    with (output/'worker.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        receipt = output/'request.json'
        if receipt.exists() and json.loads(receipt.read_text()) != identity:
            raise ValueError('Output belongs to different input/configuration; choose another output directory')
        common.write_json(receipt, identity)
        store = Store(cache_root/'protein_metadata.sqlite', controls['cache_timeout_seconds'])
        try:
            with ThreadPoolExecutor(max_workers=cfg['max_parallel_providers']) as pool:
                pending = {pool.submit(worker,p,v,cfg,sources,defaults,cache_root,scopes[p],output):p for p,v in grouped.items()}
                while pending:
                    finished, _ = wait(pending, timeout=cfg['progress_seconds'], return_when=FIRST_COMPLETED)
                    for future in finished:
                        p = pending.pop(future)
                        try: future.result()
                        except Exception as error:
                            for protein in grouped[p]:
                                old = store.get(scopes[p],p,protein)
                                if not old or not old['complete']:
                                    store.put(scopes[p],p,protein,outcome(reason=failure(error),complete=False))
                    common.write_json(output/'status.json', dict(updated=common.now(), active_providers=list(pending.values()),
                        **export(rows,store,scopes,output)))
            result = export(rows, store, scopes, output)
            result.update(finished=common.now(), input_sha256=identity['input_sha256'], config_sha256=file_sha(args.config),
                          code_sha256=code_sha256, policy=POLICY, cache=str(cache_root/'protein_metadata.sqlite'))
            incomplete = any(v.get('unresolved') or v.get('incomplete_metadata_lookup') for v in result['providers'].values())
            result['status'] = 'finished_with_unresolved' if incomplete else 'complete'
            common.write_json(output/'report.json', result)
            print(json.dumps(result, indent=2))
            return 1 if incomplete else 0
        finally:
            store.close()
