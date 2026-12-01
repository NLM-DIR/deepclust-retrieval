"""Direct exports validate official IDs without loading a cart; requests have deadlines."""
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.img.img_contig_cache import ContigCache
from scripts.deepclust.providers.img.download_img_scaffolds import download,export_existing
from scripts.deepclust.common.nucleotide_common import Unresolved


class QueueTests(unittest.TestCase):
    def test_direct_request_rejects_more_than_ten_before_http(self):
        from unittest.mock import Mock
        controls=dict(max_export_scaffolds=10,full_scaffold_option=['export_type','fna-scaffold'],export_button='_section_ScaffoldCart_exportFasta',selection_field='scaffold_oid')
        fields=[['export_type','fna-scaffold'],['_section_ScaffoldCart_exportFasta','Export Data']]
        entries=[dict(taxon='1',scaffold='S'+str(i),length=4,selection='1 assembled S'+str(i)) for i in range(11)]
        web=Mock()
        with self.assertRaisesRegex(ValueError,'scaffold limit'):export_existing(web,controls,entries,fields)
        web.request.assert_not_called()

    def test_progress_stream_cannot_extend_total_request_deadline(self):
        from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
        import threading, time
        from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb
        from scripts.deepclust.providers.img.img_request_retry import configure
        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *args): pass
            def do_GET(self):
                self.send_response(200); self.end_headers()
                try:
                    for _ in range(50):
                        self.wfile.write(b'.'); self.wfile.flush(); time.sleep(.03)
                except (BrokenPipeError, ConnectionResetError): pass
        server=ThreadingHTTPServer(('127.0.0.1', 0), Handler)
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            web=configure(ImgWeb('http://127.0.0.1:'+str(server.server_port), None, (1, 1), 1, {}, 0),
                          dict(retry_delays_seconds=[], request_deadline_seconds=.15))
            started=time.monotonic()
            with self.assertRaises(Unresolved) as raised: web.request('get', web.base_url)
            self.assertEqual(raised.exception.reason, 'network_error')
            self.assertLess(time.monotonic()-started, 1)
            web.session.close()
        finally: server.shutdown(); server.server_close()


if __name__=='__main__':unittest.main()
