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

    def test_direct_mapped_download_does_not_read_or_mutate_cart(self):
        import hashlib
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            entry=dict(taxon='1',scaffold='S',length=4,selection='1 assembled S',genome_name='')
            manifest=root/'manifest.json';manifest.write_text(json.dumps([entry]))
            snapshot=root/'snapshot.json';snapshot.write_text(json.dumps([entry]))
            controls=dict(query={},selection_column='Select',selection_field='scaffold_oid',export_button='_section_ScaffoldCart_exportFasta',full_scaffold_option=['export_type','fna-scaffold'],max_export_scaffolds=10)
            settings=root/'settings.json';settings.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':controls}}}))
            cfg=dict(output=str(root/'out'),snapshot=str(snapshot),source_settings=str(settings),base_url='https://example.org/main.cgi',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0,retry_delays_seconds=[],download_workers=1,clear_downloaded_entries=False,scaffold_cache_database=str(root/'shared.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1,selection_source='official_mapping',mapping_manifest=dict(path=str(manifest),sha256=hashlib.sha256(manifest.read_bytes()).hexdigest()),export_request_fields=[['section','ScaffoldCart'],['export_type','fna-scaffold'],['_section_ScaffoldCart_exportFasta','Fasta Nucleic Acid File']])
            calls=[]
            class Web:
                def __init__(self,*args):self.base_url=cfg['base_url']
                def request(self,method,url,fields):
                    calls.append(method);self_fields=dict(fields)
                    if method!='post' or self_fields.get('export_type')!='fna-scaffold':raise AssertionError('Unexpected cart read or non-full DNA request')
                    return '>S\nACGT\n',url
            with patch('scripts.deepclust.providers.img.download_img_scaffolds.ImgWeb',Web):
                self.assertEqual(download(cfg)['stage'],'complete')
            self.assertEqual(calls,['post'])
            self.assertFalse((root/'out/cart_cleanup_verified.json').exists())
            cfg['output']=str(root/'bad');cfg['mapping_manifest']['sha256']='invalid'
            with patch('scripts.deepclust.providers.img.download_img_scaffolds.ImgWeb',Web):
                with self.assertRaisesRegex(ValueError,'fingerprint'):download(cfg)
            self.assertEqual(calls,['post'])






if __name__=='__main__':unittest.main()
