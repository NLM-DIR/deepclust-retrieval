"""A stalled export must have a real wall deadline and bounded delayed retries."""
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path
import json,sys,tempfile,threading,time,unittest
from types import SimpleNamespace
from unittest.mock import patch
import subprocess

from scripts.deepclust.providers.img.download_img_scaffolds import fetch_isolated
from scripts.deepclust.common.nucleotide_common import Unresolved


class DeadlineTests(unittest.TestCase):
    def test_timeout_is_retried_and_validated_before_acceptance(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);cfg=dict(output=str(root),export_python=sys.executable,export_timeout_seconds=2,retry_delays_seconds=[30])
            entries=[dict(taxon='1',scaffold='S',length=4)]
            def recovered(argv,**kwargs):
                request=json.loads(Path(argv[-1]).read_text())
                Path(request['export_output']).write_text('>1|S\nACGT\n')
                return SimpleNamespace(returncode=0)
            with patch('scripts.deepclust.providers.img.download_img_scaffolds.subprocess.run',side_effect=[subprocess.TimeoutExpired('export',2),recovered]) as run,patch('scripts.deepclust.providers.img.download_img_scaffolds.time.sleep') as sleep:
                # Mock's callable side effects need explicit dispatch.
                calls=[0]
                def dispatch(argv,**kwargs):
                    calls[0]+=1
                    if calls[0]==1:raise subprocess.TimeoutExpired('export',2)
                    return recovered(argv,**kwargs)
                run.side_effect=dispatch
                self.assertEqual(fetch_isolated(cfg,entries),{('1','S'):'ACGT'})
                self.assertEqual(run.call_count,2);sleep.assert_called_once_with(30)

    def test_actual_stalled_http_process_is_terminated_by_deadline(self):
        reached=threading.Event()
        class Handler(BaseHTTPRequestHandler):
            def log_message(self,*args):pass
            def do_POST(self):
                self.send_response(200);self.end_headers();self.wfile.flush();reached.set();time.sleep(30)
        server=ThreadingHTTPServer(('127.0.0.1',0),Handler)
        thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
        try:
            with tempfile.TemporaryDirectory() as t:
                root=Path(t);cookies=root/'cookies';cookies.write_text('# Netscape HTTP Cookie File\n');cookies.chmod(0o600)
                settings=root/'settings.json';settings.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':{'max_export_scaffolds':10,'full_scaffold_option':['export_type','fna-scaffold'],'export_button':'_section_ScaffoldCart_exportFasta','selection_field':'scaffold_oid'}}}}))
                cfg=dict(output=str(root),export_python=sys.executable,export_timeout_seconds=5,retry_delays_seconds=[],source_settings=str(settings),base_url='http://127.0.0.1:'+str(server.server_port),cookie_file=str(cookies),timeout=[60,60],max_hops=1,request_interval=0,export_request_fields=[['section','ScaffoldCart'],['export_type','fna-scaffold'],['_section_ScaffoldCart_exportFasta','Export Data']])
                started=time.monotonic()
                with self.assertRaises(Unresolved) as error:fetch_isolated(cfg,[dict(taxon='1',scaffold='S',length=4,selection='1 assembled S')])
                self.assertEqual(error.exception.reason,'network_error')
                self.assertTrue(reached.is_set(),'Child did not reach the local stalled HTTP endpoint')
                self.assertLess(time.monotonic()-started,8)
                self.assertFalse(list((root/'http_exports').glob('*.fna')))
        finally:server.shutdown();server.server_close()


if __name__=='__main__':unittest.main()
