"""Bounded read-only IMG mapping with independent HTTP sessions per thread."""
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_EXCEPTION
from pathlib import Path
import threading
import time
from urllib.parse import urlencode

from img_scaffold_web import ImgWeb, Page, check_gene_identity, scaffold_links, safe_url
from img_request_retry import configure


class ParallelMapper:
    def __init__(self, cfg, settings, workers):
        if workers < 1:
            raise ValueError('mapping_workers must be positive')
        self.cfg, self.settings, self.workers = cfg, settings, workers
        self.local = threading.local()
        self.pool = ThreadPoolExecutor(max_workers=workers)
        self.stopped = threading.Event()

    def _one(self, row):
        if self.stopped.is_set():
            raise RuntimeError('Mapping stopped after another request failed')
        if not hasattr(self.local, 'web'):
            c = self.cfg
            self.local.web = configure(ImgWeb(c['base_url'], Path(c['cookie_file']), tuple(c['timeout']),
                c['max_hops'], self.settings, c['request_interval']),c)
        web = self.local.web
        template = self.settings['numeric_gene_query'] if row['native'].isdigit() else self.settings['metagenome_gene_query']
        query = {k:str(v).format(taxon=row['taxon'],gene=row['native']) for k,v in template.items()}
        started = time.monotonic()
        text, url = web.request('get', web.base_url+'?'+urlencode(query))
        page = Page(text); check_gene_identity(page,row['native'])
        links = scaffold_links(page,url,row['taxon'])
        if any(not link['length'] or link['length'] <= 0 for link in links):
            raise ValueError('Official mapping omitted full scaffold length')
        return dict(row=row, links=links, source=safe_url(url), seconds=time.monotonic()-started)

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
