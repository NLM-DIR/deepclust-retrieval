"""Bounded read-only IMG mapping with independent HTTP sessions per thread."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_EXCEPTION
from pathlib import Path
import threading
import time
from urllib.parse import urlencode

from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb, Page, check_gene_identity, scaffold_links, safe_url
from scripts.deepclust.providers.img.img_request_retry import configure
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.common.nucleotide_common import Unresolved


class ParallelMapper:
    def __init__(self, cfg, settings, workers):
        if workers < 1:
            raise ValueError('mapping_workers must be positive')
        self.cfg, self.settings, self.workers = cfg, settings, workers
        self.local = threading.local()
        self.pool = ThreadPoolExecutor(max_workers=workers)
        self.stopped = threading.Event()
        self.mapping_caches=[]
        self.cache_lock=threading.Lock()

    def _one(self, row):
        try:
            return self._lookup(row)
        except Unresolved as error:
            if error.reason not in {'gene_identity_unverified', 'mapping_interface_unrecognized',
                    'mapping_taxon_mismatch', 'not_assembled', 'scaffold_length_required',
                    'scaffold_length_mismatch', 'taxon_ambiguous'}:
                raise
            return dict(row=row, links=[], status='unmapped', reason=error.reason,
                        detail=error.detail, source=safe_url(self.cfg['base_url']), mapping_cache_hit=False)
        except ValueError as error:
            return dict(row=row, links=[], status='unmapped', reason='mapping_unverified',
                        detail=str(error), source=safe_url(self.cfg['base_url']), mapping_cache_hit=False)

    def _lookup(self, row):
        if self.stopped.is_set():
            raise RuntimeError('Mapping stopped after another request failed')
        started = time.monotonic()
        mapping=None
        if self.cfg.get('mapping_cache'):
            if not hasattr(self.local,'mapping_cache'):
                self.local.mapping_cache=MappingCache(self.cfg['mapping_cache'],self.cfg['mapping_cache_timeout_seconds'])
                with self.cache_lock:self.mapping_caches.append(self.local.mapping_cache)
            mapping=self.local.mapping_cache
            saved=mapping.lookup(row['taxon'],row['native']) if self.cfg.get('read_mapping_cache',True) else None
            if saved:
                mapping.remember(row,saved['links'],saved['source'],verified_now=False)
                return dict(row=row,links=saved['links'],source=saved['source'],seconds=time.monotonic()-started,mapping_cache_hit=True)
        if not hasattr(self.local, 'web'):
            c = self.cfg
            self.local.web = configure(ImgWeb(c['base_url'], Path(c['cookie_file']), tuple(c['timeout']),
                c['max_hops'], self.settings, c['request_interval']),c)
        web = self.local.web
        template = self.settings['numeric_gene_query'] if row['native'].isdigit() else self.settings['metagenome_gene_query']
        query = {k:str(v).format(taxon=row['taxon'],gene=row['native']) for k,v in template.items()}
        text, url = web.request('get', web.base_url+'?'+urlencode(query))
        page = Page(text); check_gene_identity(page,row['native'])
        links = scaffold_links(page,url,row['taxon'])
        if any(not link['length'] or link['length'] <= 0 for link in links):
            raise ValueError('Official mapping omitted full scaffold length')
        # Persist before returning: a different request failing in this window
        # must not discard this successfully verified relationship.
        if mapping:mapping.remember(row,links,url)
        return dict(row=row, links=links, source=safe_url(url), seconds=time.monotonic()-started,mapping_cache_hit=False)

    def map_rows(self, rows):
        if self.stopped.is_set():
            raise RuntimeError('Mapper is stopped')
        if not rows:
            return []
        if len(rows) > self.workers:
            raise ValueError('Mapping window exceeds configured worker count')
        futures = [self.pool.submit(self._one, row) for row in rows]
        done, _ = wait(futures, return_when=FIRST_EXCEPTION)
        failures = [f for f in futures if f in done and f.exception() is not None]
        if failures:
            self.stopped.set()
            for f in futures: f.cancel()
            # In-flight read-only requests finish; no new requests are submitted.
            wait(futures)
            raise failures[0].exception()
        return [f.result() for f in futures]

    def close(self):
        self.stopped.set()
        self.pool.shutdown(wait=True, cancel_futures=True)
        for mapping in self.mapping_caches:mapping.close()
