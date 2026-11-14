"""Global full-scaffold objects remain reusable without transfer/batch files."""
from pathlib import Path
import sys,tempfile,unittest
import json,hashlib
import threading
from unittest.mock import patch

from scripts.deepclust.providers.img.img_contig_cache import ContigCache
from scripts.deepclust.providers.img.download_img_scaffolds import download


class ContigTests(unittest.TestCase):
    def test_three_exports_use_independent_sessions_and_limited_run_resumes(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);entries=[dict(taxon='1',scaffold='S'+str(i),length=4,selection='1 assembled S'+str(i),genome_name='') for i in range(4)]
            snapshot=root/'snapshot.json';snapshot.write_text(json.dumps(entries))
            ctl=dict(query={},selection_column='Select',selection_field='scaffold_oid',max_export_scaffolds=1)
            settings=root/'settings.json';settings.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':ctl}}}))
            cfg=dict(snapshot=str(snapshot),output=str(root/'transfer'),source_settings=str(settings),base_url='https://example.org/img',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0,clear_downloaded_entries=False,selection_source='official_mapping',mapping_manifest={'path':str(snapshot),'sha256':hashlib.sha256(snapshot.read_bytes()).hexdigest()},export_request_fields=[['section','ScaffoldCart'],['export_type','fna-scaffold'],['_section_ScaffoldCart_exportFasta','Export Data']],retry_delays_seconds=[],scaffold_cache_database=str(root/'common.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1,download_workers=3,max_batches_this_run=3)
            class Web:
                def __init__(self,*args):self.base_url=args[0]
                def request(self,*args):return '',self.base_url
            rows=[dict(Select='<input type="checkbox" name="scaffold_oid" value="'+e['selection']+'">') for e in entries]
            barrier=threading.Barrier(3);sessions=set()
            def export(web,controls,batch,fields):
                sessions.add(id(web));barrier.wait(timeout=5)
                return {(e['taxon'],e['scaffold']):'ACGT' for e in batch}
            with patch('scripts.deepclust.providers.img.download_img_scaffolds.ImgWeb',Web),patch('scripts.deepclust.providers.img.download_img_scaffolds.export_existing',side_effect=export):
                result=download(cfg)
            self.assertEqual(len(sessions),3);self.assertEqual(result['downloaded_scaffolds'],3)
            self.assertEqual(result['stage'],'paused_after_configured_batch_limit')
            cfg.pop('max_batches_this_run');cfg['download_workers']=1
            with patch('scripts.deepclust.providers.img.download_img_scaffolds.ImgWeb',Web),patch('scripts.deepclust.providers.img.download_img_scaffolds.export_existing',return_value={('1','S3'):'ACGT'}) as exported:
                result=download(cfg)
            self.assertEqual(result['downloaded_scaffolds'],4)
            self.assertEqual(result['reused_transfer_scaffolds'],3)
            self.assertEqual(result['newly_downloaded_scaffolds'],1)
            self.assertEqual(exported.call_count,1)

    def test_download_publishes_shared_objects_before_next_export_and_resumes(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);entries=[dict(taxon='1',scaffold='S1',length=4,selection='1 assembled S1',genome_name=''),dict(taxon='1',scaffold='S2',length=4,selection='1 assembled S2',genome_name='')]
            snapshot=root/'snapshot.json';snapshot.write_text(json.dumps(entries))
            ctl=dict(query={},selection_column='Select',selection_field='scaffold_oid',max_export_scaffolds=1)
            settings=root/'settings.json';settings.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':ctl}}}))
            cfg=dict(snapshot=str(snapshot),output=str(root/'transfer'),source_settings=str(settings),base_url='https://example.org/img',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0,clear_downloaded_entries=False,selection_source='official_mapping',mapping_manifest={'path':str(snapshot),'sha256':hashlib.sha256(snapshot.read_bytes()).hexdigest()},export_request_fields=[['section','ScaffoldCart'],['export_type','fna-scaffold'],['_section_ScaffoldCart_exportFasta','Export Data']],retry_delays_seconds=[],scaffold_cache_database=str(root/'common.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1)
            class Web:
                def __init__(self,*args):self.base_url=args[0]
                def request(self,*args):return '',self.base_url
            rows=[dict(Select='<input type="checkbox" name="scaffold_oid" value="'+e['selection']+'">') for e in entries]
            calls=[]
            def export(web,controls,batch,fields):
                if calls:
                    c=ContigCache(root/'common.sqlite',root/'objects',1)
                    self.assertEqual(c.get('1','S1',4),'ACGT');c.close()
                calls.append(batch)
                return {(e['taxon'],e['scaffold']):'ACGT' for e in batch}
            with patch('scripts.deepclust.providers.img.download_img_scaffolds.ImgWeb',Web),patch('scripts.deepclust.providers.img.download_img_scaffolds.export_existing',side_effect=export):
                result=download(cfg)
                self.assertEqual(result['newly_downloaded_scaffolds'],2)
                result=download(cfg)
                self.assertEqual(result['reused_transfer_scaffolds'],2)
                self.assertEqual(len(calls),2)

    def test_cross_job_reuse_and_idempotent_publication(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);cache=ContigCache(root/'global.sqlite',root/'objects',1)
            first=cache.put('1','S',8,'acgtnnac','https://example.org/IMG')
            self.assertEqual(cache.put('1','S',8,'ACGTNNAC','https://example.org/IMG'),first)
            cache.close();cache=ContigCache(root/'global.sqlite',root/'objects',1)
            self.assertEqual(cache.get('1','S',8),'ACGTNNAC')
            self.assertIsNone(cache.get('2','S',8))
            self.assertIsNone(cache.get('1','S',7));cache.close()

    def test_corruption_length_and_conflicting_versions_are_not_silently_reused(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);cache=ContigCache(root/'global.sqlite',root/'objects',1)
            with self.assertRaises(ValueError):cache.put('1','S',9,'ACGT','source')
            h=cache.put('1','S',4,'ACGT','source')
            (root/'objects'/h).write_text('bad')
            with self.assertRaises(ValueError):cache.get('1','S',4)
            (root/'objects'/h).unlink()
            cache.put('1','S',4,'ACGT','source');cache.put('1','S',4,'AAAA','source')
            with self.assertRaises(ValueError):cache.get('1','S',4)
            cache.close()


if __name__=='__main__':unittest.main()
