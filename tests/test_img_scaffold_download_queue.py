"""Full-cart rotation is checkpointed and cache reuse precedes any upload."""
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from run_img_scaffold_downloads import prepare,run
from img_contig_cache import ContigCache
from download_img_scaffold_cart import download
from img_scaffold_cart import table_records
from nucleotide_common import Unresolved


class QueueTests(unittest.TestCase):
    def test_progress_stream_cannot_extend_total_request_deadline(self):
        from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
        import threading, time
        from img_scaffold_web import ImgWeb
        from img_request_retry import configure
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
            with patch('download_img_scaffold_cart.ImgWeb',Web):
                self.assertEqual(download(cfg)['stage'],'complete')
            self.assertEqual(calls,['post'])
            self.assertFalse((root/'out/cart_cleanup_verified.json').exists())
            cfg['output']=str(root/'bad');cfg['mapping_manifest']['sha256']='invalid'
            with patch('download_img_scaffold_cart.ImgWeb',Web):
                with self.assertRaisesRegex(ValueError,'fingerprint'):download(cfg)
            self.assertEqual(calls,['post'])

    def test_truncated_html_does_not_prove_empty_cart(self):
        self.assertEqual(table_records(None, '0 scaffolds in cart.', ''), [])
        with self.assertRaises(Unresolved) as raised:
            table_records(None, '<div id="loading">Loading...</div><div id="content_other">   ', '')
        self.assertEqual(raised.exception.reason, 'service_unavailable')
        with self.assertRaises(Unresolved):
            table_records(None, '<html>Unknown response</html>', '')

    def test_shared_export_and_source_cache_reuse(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/'project.sqlite').touch()
            dna=dict(scaffold_cache_database=str(root/'shared.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1)
            cfg=dict(download=dna,progress_interval=1,cached_result_fastas=[str(root/'prior.fna')],cached_imgvr_fastas=[],project_cache=str(root/'project.sqlite'),cart_capacity=25000)
            entries=[dict(taxon='1',scaffold='S'+str(i),length=4) for i in range(4)]
            shared=ContigCache(dna['scaffold_cache_database'],dna['scaffold_cache_objects'],1)
            shared.put('1','S0',4,'ACGT','fixture');shared.close()
            (root/'prior.fna').write_text('>1|S1\nACGT\n')
            with patch('run_img_scaffold_downloads.cached_sequence',side_effect=lambda db,v,e:'ACGT' if e['scaffold']=='S2' else None):
                plan,missing=prepare(cfg,entries,root,lambda *a,**k:None)
            self.assertEqual(plan['cached_scaffolds'],3)
            self.assertEqual([e['scaffold'] for e in missing],['S3'])
            shared=ContigCache(dna['scaffold_cache_database'],dna['scaffold_cache_objects'],1)
            for name in ['S0','S1','S2']:self.assertEqual(shared.get('1',name,4),'ACGT')
            shared.close()
            with patch('run_img_scaffold_downloads.ContigCache',side_effect=AssertionError('Unexpected rescan')):
                self.assertEqual(prepare(cfg,entries,root,lambda *a,**k:None)[0],plan)

    def test_25000_capacity_rotation_and_resume(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);source=root/'entries.json'
            entries=[dict(taxon='1',scaffold='S'+str(i),length=4,selection='1 assembled S'+str(i),genome_name='') for i in range(25001)]
            source.write_text(json.dumps(entries))
            settings=root/'source.json';settings.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':{'max_cart_scaffolds':25000}}}}))
            cfg=dict(output=str(root/'job'),entries=str(source),cart_capacity=25000,cart_upload_size=25000,cart_lock=str(root/'cart.lock'),progress_interval=50000,python=sys.executable,cart_retry_delays_seconds=[],download=dict(source_settings=str(settings),base_url='https://example.org/main.cgi',cookie_file=str(root/'cookies'),timeout=[1,1],max_hops=1,request_interval=0,retry_delays_seconds=[],scaffold_cache_database=str(root/'shared.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1))
            plan=dict(cart_batches=2);live=set();events=[];fail_second=[True]
            web=types.SimpleNamespace(session=types.SimpleNamespace(close=lambda:None))
            class FakeCache:
                def __init__(self,*a):pass
                def get(self,*a):return 'ACGT'
                def close(self):pass
            def members(web,selected):
                if not live<=set(selected):raise ValueError('Unknown cart entries')
                return set(live)
            def upload(web,selected,waiting,*a):
                self.assertLessEqual(len(waiting),25000)
                live.update(e['taxon']+'|'+e['scaffold'] for e in waiting)
                events.append(('upload',len(waiting)))
            def child(command,**kwargs):
                job=json.loads(Path(command[-1]).read_text());batch=json.loads(Path(job['snapshot']).read_text())
                if len(batch)==1 and fail_second[0]:raise RuntimeError('fixture interrupted second transfer')
                events.append(('download',len(batch)))
                dest=Path(job['output']);dest.mkdir(parents=True,exist_ok=True);(dest/'done').touch()
                live.clear();events.append(('clean',len(batch)))
                return types.SimpleNamespace(returncode=0)
            with patch('run_img_scaffold_downloads.prepare',return_value=(plan,entries)),patch('run_img_scaffold_downloads.ImgWeb',return_value=web),patch('run_img_scaffold_downloads.cart_members',side_effect=members),patch('run_img_scaffold_downloads.upload_verified',side_effect=upload),patch('run_img_scaffold_downloads.subprocess.run',side_effect=child),patch('run_img_scaffold_downloads.verified_transfer',side_effect=lambda d,e:(d/'done').exists()),patch('run_img_scaffold_downloads.ContigCache',FakeCache):
                with self.assertRaises(RuntimeError):run(cfg)
                fail_second[0]=False;cfg['cart_upload_size']=12500;run(cfg)
            self.assertEqual(events,[('upload',25000),('download',25000),('clean',25000),('upload',1),('download',1),('clean',1)])
            self.assertFalse(live)
            self.assertEqual(json.loads((root/'job/completion.json').read_text())['scaffolds'],25001)

    def test_completed_download_cleanup_resumes_with_empty_cart(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);out=root/'transfer';out.mkdir()
            entry=dict(taxon='1',scaffold='S',length=4,selection='1 assembled S',genome_name='')
            snapshot=root/'snapshot.json';snapshot.write_text(json.dumps([entry]))
            controls=dict(query=dict(section='ScaffoldCart',page='index'),selection_column='Select',selection_field='scaffold_oid',max_export_scaffolds=10)
            settings=root/'source.json';settings.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':controls}}}))
            cfg=dict(output=str(out),snapshot=str(snapshot),source_settings=str(settings),base_url='https://example.org/main.cgi',cookie_file=str(root/'cookies'),timeout=[1,1],max_hops=1,request_interval=0,retry_delays_seconds=[],download_workers=1,clear_downloaded_entries=True,scaffold_cache_database=str(root/'shared.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1)
            shared=ContigCache(cfg['scaffold_cache_database'],cfg['scaffold_cache_objects'],1);shared.put('1','S',4,'ACGT','fixture');shared.close()
            (out/'full_scaffolds.fna').write_text('>1|S\nACGT\n')
            class FakeWeb:
                def __init__(self,*a):self.base_url=cfg['base_url'];self.settings={'scaffold_cart':controls}
                def request(self,method,url,*a):
                    if method!='get':raise AssertionError('Empty cart must not receive a removal POST')
                    return '',url
            with patch('download_img_scaffold_cart.ImgWeb',FakeWeb),patch('download_img_scaffold_cart.table_records',return_value=[]):
                self.assertEqual(download(cfg)['stage'],'complete')
            receipt=json.loads((out/'cart_cleanup_verified.json').read_text())
            self.assertEqual(receipt['removed_this_attempt'],0)
            self.assertEqual(receipt['remaining_entries'],0)


if __name__=='__main__':unittest.main()
