"""Read requested protein-to-scaffold relationships from IMG's expanded table."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import time
import threading
import re
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_EXCEPTION
from pathlib import Path
from urllib.parse import urlencode, urljoin, urlsplit, parse_qs

from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.providers.img.img_request_retry import configure
from scripts.deepclust.providers.img.img_html_table import table_records
from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb, Page, safe_url
from scripts.deepclust.common.nucleotide_common import Unresolved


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
