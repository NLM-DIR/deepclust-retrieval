"""Read requested protein-to-scaffold relationships from IMG's expanded table."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import time
import threading
import re
import json
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_EXCEPTION
from pathlib import Path
from urllib.parse import urlencode, urljoin, urlsplit, parse_qs

from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.providers.img.img_request_retry import configure, retry_delays
from scripts.deepclust.providers.img.img_html_table import table_records
from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb, Page, safe_url, check_gene_identity, gene_taxon
from scripts.deepclust.common.nucleotide_common import Unresolved


def discover_taxa(cfg, settings, rows, cache, failures=None):
    """Verify project-catalogue candidates, then search remaining exact gene IDs."""
    candidates=[r for r in rows if r.get('catalogue_candidates')]
    if not candidates:
        return _discover_search_taxa(cfg,settings,rows,cache,failures)
    errors={}
    verified=_discover_catalogue_taxa(cfg,settings,candidates,cache,errors)
    remaining=[r for r in rows if not verified.get(r['protein']) and errors.get(r['protein'])!='browser_auth_required']
    if 'browser_auth_required' in errors.values():
        # An expired session cannot be repaired by changing the lookup route.
        if failures is None:
            raise Unresolved('browser_auth_required','IMG authenticated connection check failed')
        for r in rows:
            if not verified.get(r['protein']):failures[r['protein']]='browser_auth_required'
        return {r['protein']:verified.get(r['protein'],set()) for r in rows}
    search_errors={}
    found=_discover_search_taxa(cfg,settings,remaining,cache,search_errors if failures is not None else None)
    if failures is not None:
        failures.update(search_errors)
        for protein,reason in errors.items():
            if not found.get(protein) and protein not in failures:failures[protein]=reason
    return {r['protein']:verified.get(r['protein'],set()) | found.get(r['protein'],set()) for r in rows}


def _discover_catalogue_taxa(cfg,settings,rows,cache,failures):
    """Bounded HTTP workers; only the coordinator writes permanent SQLite."""
    workers=cfg['mapping_workers']
    size=cfg['mapping_batch_size']
    if type(workers) is not int or workers<1 or type(size) is not int or size<1:
        raise ValueError('Positive configured mapping workers and batch size required')
    blocked=threading.Event()
    def lookup(row):
        if blocked.is_set():return row,[],'browser_auth_required'
        web=configure(ImgWeb(cfg['base_url'],Path(cfg['cookie_file']),tuple(cfg['timeout']),
                            cfg['max_hops'],settings,cfg['request_interval']),cfg)
        observations=[];reason=''
        try:
            body,_=web.request('get',web.base_url)
            if not any(re.search(settings['taxon_discovery']['authenticated_link_pattern'],l['href'],re.I) for l in Page(body).links):
                raise Unresolved('browser_auth_required','IMG authenticated connection check failed')
            for candidate in row['catalogue_candidates']:
                taxon=candidate['taxon']
                if not taxon.isdigit():raise Unresolved('taxon_search_invalid','Nonnumeric catalogue candidate')
                query={k:v.format(gene=row['native'],taxon=taxon) for k,v in settings['metagenome_gene_query'].items()}
                target=web.base_url+'?'+urlencode(query)
                try:
                    body,url=web.request('get',target)
                    page=Page(body);check_gene_identity(page,row['native'])
                    if gene_taxon(page)!=taxon:
                        raise Unresolved('taxon_search_invalid','Gene page disagrees with catalogue candidate')
                    evidence=dict(candidate,method='GOLD_candidate_verified_by_IMG_gene_detail',native=row['native'],gene_url=safe_url(url))
                    observations.append((taxon,url,evidence))
                except Unresolved as error:
                    if error.reason=='browser_auth_required':raise
                    reason=error.reason
            # A failed candidate request leaves ambiguity unresolved: do not
            # promote the one successful candidate while another was unreadable.
            return row,observations if not reason else [],reason
        except Unresolved as error:
            if error.reason=='browser_auth_required':blocked.set()
            return row,[],error.reason
        finally:web.session.close()
    result={r['protein']:set() for r in rows}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for start in range(0,len(rows),workers*size):
            for row,observations,reason in pool.map(lookup,rows[start:start+workers*size]):
                if reason:failures[row['protein']]=reason
                for taxon,url,evidence in observations:
                    cache.store_taxon(row['protein'],row['native'],taxon,url,evidence)
                    result[row['protein']].add(taxon)
                if len(observations)==1:
                    row['project_metadata']={k:observations[0][2][k] for k in ('gold_id','project_name','project_type')}
    return result


def _discover_search_taxa(cfg, settings, rows, cache, failures=None):
    """Discover taxa with per-batch failure isolation for batch entry points.

    Supplying a failure dictionary keeps unsuccessful lookups distinct from
    valid empty results. Without it, diagnostic callers retain strict exceptions.
    """
    if failures is None:
        return _discover_taxa_request(cfg, settings, rows, cache)
    size = cfg['mapping_batch_size']
    if type(size) is not int or size < 1:
        raise ValueError('Taxon discovery requires a positive configured batch size')
    delays = retry_delays(cfg, 'retry_delays_seconds')
    result = {row['protein']: set() for row in rows}
    for start in range(0, len(rows), size):
        group = rows[start:start+size]
        for attempt in range(len(delays)+1):
            try:
                result.update(_discover_taxa_request(cfg, settings, group, cache))
                break
            except Unresolved as error:
                if error.reason in ('html_table_unrecognized', 'html_table_incomplete', 'service_unavailable') and attempt < len(delays):
                    print(json.dumps(dict(provider='jgi', stage='taxon_batch_retry',
                        proteins=len(group), reason=error.reason, retry=attempt+1,
                        delay_seconds=delays[attempt])), flush=True)
                    time.sleep(delays[attempt])
                    continue
                for row in group:
                    failures[row['protein']] = error.reason
                if error.reason == 'browser_auth_required':
                    for row in rows[start+size:]:
                        failures[row['protein']] = error.reason
                    return result
                break
    return result


def _discover_taxa_request(cfg, settings, rows, cache):
    """Resolve missing taxa through IMG Gene ID search, preserving exact evidence.

    The source-controlled query mirrors IMG's search form and geneSearch.js.
    This performs identifier lookup, never a protein-sequence search.
    """
    if not rows:
        return {}
    controls = settings['taxon_discovery']
    size = cfg['mapping_batch_size']
    if size < 1:
        raise ValueError('Taxon discovery requires a positive configured batch size')
    wanted = {}
    for row in rows:
        if not re.fullmatch(r'[A-Za-z0-9_.:-]+', row['native']):
            raise Unresolved('invalid_gene_id', 'Gene ID contains unsupported search delimiters')
        wanted.setdefault(row['native'], []).append(row)
    web = configure(ImgWeb(cfg['base_url'], Path(cfg['cookie_file']), tuple(cfg['timeout']),
                          cfg['max_hops'], settings, cfg['request_interval']), cfg)
    result = {row['protein']: set() for row in rows}
    try:
        # Authentication failures must precede interpretation of search results.
        body, _ = web.request('get', web.base_url)
        if not any(re.search(controls['authenticated_link_pattern'], link['href'], re.I)
                   for link in Page(body).links):
            raise Unresolved('browser_auth_required',
                'IMG authenticated connection check failed; sign in at ' + web.base_url)
        natives = list(wanted)
        for start in range(0, len(natives), size):
            group = natives[start:start+size]
            fields = [(k, v.format(genes=','.join(group))) for k,v in controls['query'].items()]
            body, url = web.request(controls['method'], web.base_url, fields)
            if not re.search(r'new\s+YAHOO\.util\.DataSource\(', body) and re.search(controls['no_results_pattern'], body, re.I):
                records = []
            else:
                records = table_records(web, body, url)
            validated = []
            for record in records:
                identity = str(record.get(controls['identity_column'], '')).split()
                links = Page(str(record.get(controls['identity_display_column'], ''))).links
                if len(links) != 1:
                    raise Unresolved('taxon_search_invalid', 'Expected one official gene detail link')
                target = urljoin(url, links[0]['href']); parts = urlsplit(target); origin = urlsplit(web.base_url)
                query = parse_qs(parts.query)
                if (parts.scheme,parts.netloc) != (origin.scheme,origin.netloc):
                    raise Unresolved('taxon_search_invalid', 'Gene link leaves the IMG origin')
                if len(identity) == 3 and identity[0].isdigit() and identity[1] == 'assembled':
                    taxon,native = identity[0],identity[2]
                    if query.get('taxon_oid') != [taxon] or query.get('data_type') != ['assembled']:
                        raise Unresolved('taxon_search_invalid', 'Gene link disagrees with taxon/assembly identity')
                elif len(identity) == 1 and identity[0].isdigit():
                    native = identity[0]
                    genome_links = Page(str(record.get(controls['genome_display_column'], ''))).links
                    for link in genome_links:
                        genome_url = urlsplit(urljoin(url, link['href']))
                        if (genome_url.scheme,genome_url.netloc) != (origin.scheme,origin.netloc):
                            raise Unresolved('taxon_search_invalid', 'Genome link leaves the IMG origin')
                    taxa = {v for link in genome_links for v in parse_qs(urlsplit(link['href']).query).get('taxon_oid', [])}
                    if len(taxa) != 1 or not next(iter(taxa)).isdigit():
                        raise Unresolved('taxon_search_invalid', 'Numeric gene lacks a unique official genome link')
                    taxon = next(iter(taxa))
                else:
                    raise Unresolved('taxon_search_invalid', 'Unrecognized gene search identity')
                if native not in group or query.get('gene_oid') != [native] or links[0]['text'].strip() != native:
                    raise Unresolved('taxon_search_invalid', 'Search result does not exactly match a requested protein')
                evidence = dict(method='official_IMG_Gene_ID_search',gene_id=record[controls['identity_column']],
                    native=native,taxon=taxon,gene_url=safe_url(target),
                    genome=record.get(controls['genome_column'], ''),
                    product_name=record.get(controls['product_column'], ''))
                validated.append((native,taxon,evidence))
            # Do not publish any observations from a malformed/incomplete table.
            for native,taxon,evidence in validated:
                for row in wanted[native]:
                    cache.store_taxon(row['protein'],native,taxon,url,evidence)
                    result[row['protein']].add(taxon)
                if evidence['product_name']:
                    cache.store_annotation(taxon,native,dict(gene_name=evidence['product_name']),url,evidence)
        return result
    finally:
        web.session.close()


def validated_links(records, requested, controls, base_url, unmapped=None, annotations=None):
    """Validate every returned identity/link; missing inputs retain empty lists."""
    wanted = {(str(r['taxon']), r['native']) for r in requested}
    links = {key: {} for key in wanted}
    fields = controls['columns']
    for record in records:
        key = None
        try:
            identity = str(record[fields['protein']]).split()
            taxon = str(record[fields['taxon']])
            if len(identity) == 3:
                if identity[0] != taxon or identity[1] != 'assembled':
                    raise ValueError('Protein identity disagrees with taxon/assembly type')
                native = identity[2]
            elif len(identity) == 1 and identity[0].isdigit():
                native = identity[0]
            else:
                raise ValueError('Unrecognized composite protein identity')
            key = (taxon, native)
            if key not in wanted or record[fields['assembly_type']] != 'assembled':
                key = None
                raise ValueError('Unexpected protein or assembly type in table')
            if annotations is not None:
                annotation = {}
                for field in ('gene_name', 'gene_name_display'):
                    value = record.get(fields[field]) if fields.get(field) else None
                    if value is not None and not isinstance(value,str):
                        raise Unresolved('batch_mapping_invalid','Protein annotation must be text')
                    if value and value.strip() not in ('','-'):
                        annotation[field] = value.strip()
                if annotation:
                    if key in annotations and annotations[key] != annotation:
                        raise Unresolved('batch_mapping_invalid','Conflicting names for one protein in the same response')
                    annotations[key] = annotation
            if unmapped is not None and key in unmapped:
                continue
            scaffold = str(record[fields['scaffold']])
            if not record[fields['scaffold']] or scaffold == '-' or any(c.isspace() for c in scaffold):
                raise ValueError('Missing/invalid scaffold identifier')
            length_text = str(record[fields['length']]).replace(',', '')
            if not length_text.isdigit() or int(length_text) <= 0:
                raise ValueError('Missing full scaffold length')
            length = int(length_text)
            if scaffold in links[key] and links[key][scaffold]['length'] != length:
                raise ValueError('Conflicting lengths for the same scaffold')
            # Retain the actual displayed scaffold link; never construct a parent ID.
            page = Page(str(record[fields['scaffold_display']]))
            urls = {urljoin(base_url, link['href']) for link in page.links
                    if link['text'].strip() == scaffold}
            if len(urls) != 1:
                raise ValueError('No unique displayed scaffold link')
            link_url = next(iter(urls))
            parsed = urlsplit(link_url)
            base = urlsplit(base_url)
            query = parse_qs(parsed.query)
            if (parsed.scheme, parsed.netloc) != (base.scheme, base.netloc):
                raise ValueError('Scaffold link leaves IMG origin')
            if query.get('scaffold_oid', query.get('scaffold_id')) != [scaffold]:
                raise ValueError('Displayed scaffold link identifies another scaffold')
            if query.get('taxon_oid', [taxon]) != [taxon]:
                raise ValueError('Displayed scaffold link identifies another taxon')
            links[key][scaffold] = dict(scaffold=scaffold, length=length,
                                       url=safe_url(link_url))
        except (KeyError, TypeError, ValueError) as error:
            if unmapped is not None and key in wanted and not isinstance(error, KeyError):
                # This is an identified protein with unusable mapping metadata,
                # not a transport/authentication or unrecognizable-page failure.
                links[key] = {}
                unmapped[key] = dict(reason='mapping_unverified', detail=str(error))
                continue
            raise Unresolved('batch_mapping_invalid', str(error)) from None
    return {key: list(values.values()) for key, values in links.items()}


class BatchMapper:
    def __init__(self, cfg, settings):
        self.cfg = cfg
        self.controls = settings['batch_mapping']
        self.cache = MappingCache(cfg['mapping_cache'], cfg['mapping_cache_timeout_seconds'])
        self.web = configure(ImgWeb(cfg['base_url'], Path(cfg['cookie_file']),
            tuple(cfg['timeout']), cfg['max_hops'], settings, cfg['request_interval']), cfg)

    def map_rows(self, rows):
        started = time.monotonic()
        results, missing = {}, []
        for i, row in enumerate(rows):
            saved = self.cache.lookup(row['taxon'], row['native']) if self.cfg['read_mapping_cache'] else None
            if saved:
                self.cache.remember(row, saved['links'], saved['source'], verified_now=False)
                results[i] = dict(row=row, links=saved['links'], source=saved['source'],
                                  mapping_cache_hit=True)
                if saved.get('annotation'):
                    results[i]['annotation'] = saved['annotation']
            else:
                missing.append((i, row))
        if missing:
            fields = list(self.controls['query'].items())
            identities = set()
            for _, row in missing:
                value = row['native'] if row['native'].isdigit() else row['taxon']+' assembled '+row['native']
                if value not in identities:
                    fields.append((self.controls['protein_parameter'], value))
                    identities.add(value)
            text, url = self.web.request('get', self.web.base_url+'?'+urlencode(fields))
            if not re.search(r'new\s+YAHOO\.util\.DataSource\(', text):
                raise Unresolved('batch_mapping_interface_unrecognized',
                                 'Expected expanded-table data source is absent')
            records = table_records(self.web, text, url)
            failures, annotations = {}, {}
            links = validated_links(records, [r for _, r in missing], self.controls, url, failures, annotations)
            source = safe_url(url)
            for (taxon,native),annotation in annotations.items():
                self.cache.store_annotation(taxon,native,annotation,source,
                    dict(kind='official_expanded_table_response',taxon=taxon,native=native))
            for i, row in missing:
                key = (str(row['taxon']), row['native'])
                found = links[key]
                if not found:
                    failure = failures.get(key, dict(reason='protein_not_returned',
                        detail='Requested protein absent from the complete expanded table'))
                    results[i] = dict(row=row, links=[], source=source, mapping_cache_hit=False,
                                      mapping_method='expanded_table', status='unmapped', **failure)
                    continue
                # A table relationship is authoritative, but do not upgrade it to
                # a complete individual detail-page occurrence enumeration.
                try:
                    self.cache.remember(dict(row, mapping_method='expanded_table'), found,
                                        source, verified_now=False,
                                        evidence_kind='official_expanded_table_response')
                except ValueError as error:
                    results[i] = dict(row=row, links=[], source=source, mapping_cache_hit=False,
                        mapping_method='expanded_table', status='unmapped', reason='mapping_conflict',
                        detail=str(error))
                    continue
                results[i] = dict(row=row, links=found, source=source,
                                  mapping_cache_hit=False, mapping_method='expanded_table')
        for i,row in enumerate(rows):
            annotation = self.cache.annotation(row['taxon'],row['native'])
            if annotation:
                results[i]['annotation'] = annotation
        elapsed = time.monotonic()-started
        return [dict(results[i], seconds=elapsed) for i in range(len(rows))]

    def close(self):
        self.cache.close()
        self.web.session.close()


class ParallelBatchMapper:
    """Each worker owns its HTTP session, table responses and SQLite connection."""
    def __init__(self, cfg, settings):
        self.cfg, self.settings = cfg, settings
        self.pool = ThreadPoolExecutor(max_workers=cfg['mapping_workers'])
        self.local = threading.local()
        self.mappers, self.lock = [], threading.Lock()
        self.stopped = False

    def _batch(self, rows):
        if not hasattr(self.local, 'mapper'):
            self.local.mapper = BatchMapper(self.cfg, self.settings)
            with self.lock:
                self.mappers.append(self.local.mapper)
        return self.local.mapper.map_rows(rows)

    def map_rows(self, rows):
        if self.stopped:
            raise RuntimeError('Batch mapper stopped after an error')
        if not rows:
            return []
        size = self.cfg['mapping_batch_size']
        if len(rows) > size*self.cfg['mapping_workers']:
            raise ValueError('Mapping window exceeds configured parallel batch capacity')
        futures = [self.pool.submit(self._batch, rows[i:i+size])
                   for i in range(0, len(rows), size)]
        done, _ = wait(futures, return_when=FIRST_EXCEPTION)
        failures = [f for f in futures if f in done and f.exception() is not None]
        if failures:
            self.stopped = True
            for f in futures:
                f.cancel()
            # Allow valid in-flight batches to publish to the shared mapping cache.
            wait(futures)
            raise failures[0].exception()
        return [result for f in futures for result in f.result()]

    def close(self):
        self.stopped = True
        self.pool.shutdown(wait=True, cancel_futures=True)
        for mapper in self.mappers:
            mapper.close()
