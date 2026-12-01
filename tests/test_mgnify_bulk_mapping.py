"""Small local HTTP/Parquet checks; no production downloads or API calls."""
import csv
import http.server
import json
from pathlib import Path
from contextlib import closing
import sqlite3
import sys
import tempfile
import threading
import time
import unittest

import pyarrow as pa
import pyarrow.parquet as pq

import scripts.deepclust.providers.mgnify.mgnify_bulk_mapping as bulk
import scripts.deepclust.common.nucleotide_common as common
def occurrence(number, protein, contig):
    return dict(occurrence_id=number, protein_id=protein, study_accession='ERPfixture',
                assembly_accession='ERZfixture', contig_id=number, contig_name=contig,
                contig_length=12, start_position=4, end_position=9, strand=1,
                pipeline_version=5.0, gene_caller_id=1)


class BulkMappingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.source = self.root / 'source.parquet'
        pq.write_table(pa.Table.from_pylist([occurrence(1, 7, 'a'), occurrence(2, 17, 'b'),
                                            occurrence(3, 7, 'c'), occurrence(4, 700, 'd')]),
                       self.source, row_group_size=2)

    def tearDown(self):
        self.temp.cleanup()

    def test_connection_count_changes_without_restarting_transfer(self):
        data=self.source.read_bytes()
        cache=self.root/'dynamic';cache.mkdir()
        bulk.write_json(cache/'metadata_transfer_control.json',dict(workers=1))
        counters=dict(active=0,peak=0,requests=0)
        lock=threading.Lock()
        class Handler(http.server.BaseHTTPRequestHandler):
            def log_message(self,*args):pass
            def do_GET(self):
                first,last=map(int,self.headers['Range'].removeprefix('bytes=').split('-'))
                real=last>first
                if real:
                    with lock:
                        counters['active']+=1;counters['requests']+=1
                        counters['peak']=max(counters['peak'],counters['active'])
                        if counters['requests']==1:
                            bulk.write_json(cache/'metadata_transfer_control.json',dict(workers=3))
                        elif counters['requests']==7:
                            bulk.write_json(cache/'metadata_transfer_control.json',dict(workers=1))
                    time.sleep(.04)
                try:
                    self.send_response(206)
                    self.send_header('Content-Range',f'bytes {first}-{last}/{len(data)}')
                    self.send_header('ETag','"fixture-v1"')
                    self.send_header('Content-Length',str(last-first+1));self.end_headers()
                    self.wfile.write(data[first:last+1])
                finally:
                    if real:
                        with lock:counters['active']-=1
        server=http.server.ThreadingHTTPServer(('127.0.0.1',0),Handler)
        thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
        try:
            result=bulk.download(cache,f'http://127.0.0.1:{server.server_port}/source',workers=1,chunk_bytes=512)
            self.assertEqual(result.read_bytes(),data)
            self.assertEqual(counters['peak'],3)
            self.assertEqual(bulk.worker_limit(cache,8),1)
        finally:
            server.shutdown();server.server_close();thread.join()

    def test_ranges_resume_and_source_change(self):
        data = self.source.read_bytes()
        requests = []
        class Handler(http.server.BaseHTTPRequestHandler):
            etag = '"fixture-v1"'
            def log_message(self, *args):
                pass
            def do_GET(self):
                first, last = map(int, self.headers['Range'].removeprefix('bytes=').split('-'))
                requests.append((first, last))
                self.send_response(206)
                self.send_header('Content-Range', 'bytes %d-%d/%d' % (first, last, len(data)))
                self.send_header('ETag', self.etag)
                self.send_header('Content-Length', str(last-first+1))
                self.end_headers()
                self.wfile.write(data[first:last+1])
        server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), Handler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        cache = self.root / 'download'
        cache.mkdir()
        url = 'http://127.0.0.1:%d/source' % server.server_port
        try:
            result = bulk.download(cache, url, workers=2, chunk_bytes=4096)
            self.assertEqual(result.read_bytes(), data)
            # Simulate a crash with the last segment uncommitted and incomplete.
            partial = Path(str(result) + '.partial')
            result.rename(partial)
            with closing(sqlite3.connect(cache / 'metadata_download.sqlite')) as db, db:
                last = db.execute('SELECT MAX(start) FROM chunks').fetchone()[0]
                db.execute('DELETE FROM chunks WHERE start=?', (last,))
            with partial.open('r+b') as handle:
                handle.seek(last)
                handle.write(b'\0' * (len(data)-last))
            requests.clear()
            result = bulk.download(cache, url, workers=2, chunk_bytes=4096)
            self.assertEqual(result.read_bytes(), data)
            self.assertEqual(requests, [(0, 0), (last, len(data)-1)])
            Handler.etag = '"fixture-v2"'
            with self.assertRaisesRegex(ValueError, 'identity'):
                bulk.download(cache, url, workers=2, chunk_bytes=4096)
        finally:
            server.shutdown()
            server.server_close()
            thread.join()


if __name__ == '__main__':
    unittest.main()
