"""Bounded HTTP concurrency and lossless resume across a cart upload boundary."""
import csv
import hashlib
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from img_parallel_mapping import ParallelMapper
import prepare_img_scaffold_cart as cart
from nucleotide_common import Unresolved


class ParallelMappingTests(unittest.TestCase):
    def test_error_stops_mapper_without_retry(self):
        calls=[]
        class Web:
            def __init__(self,*args):self.base_url='https://example.org/img'
            def request(self,*args):
                calls.append(1)
                raise Unresolved('network_error', 'Simulated failed request')
        cfg=dict(base_url='https://example.org/img',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0)
        mapper=ParallelMapper(cfg,dict(metagenome_gene_query={}),1)
        try:
            with patch('img_parallel_mapping.ImgWeb',Web):
                with self.assertRaises(Unresolved):mapper.map_rows([dict(native='G',taxon='1')])
                with self.assertRaises(RuntimeError):mapper.map_rows([dict(native='G',taxon='1')])
                self.assertEqual(calls,[1])
        finally:mapper.close()

    def test_mapping_sessions_are_independent_and_concurrency_is_bounded(self):
        barrier=threading.Barrier(3)
        sessions=[]
        class Web:
            def __init__(self,*args):
                self.base_url='https://example.org/img';sessions.append(self)
            def request(self,*args):
                barrier.wait(timeout=5)
                return '',self.base_url
        cfg=dict(base_url='https://example.org/img',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0)
        mapper=ParallelMapper(cfg,dict(metagenome_gene_query={}),3)
        try:
            with patch('img_parallel_mapping.ImgWeb',Web),patch('img_parallel_mapping.Page'),patch('img_parallel_mapping.check_gene_identity'),patch('img_parallel_mapping.scaffold_links',return_value=[dict(scaffold='S',length=10)]):
                result=mapper.map_rows([dict(native='G'+str(i),taxon='1') for i in range(3)])
                self.assertEqual(len(result),3)
                self.assertEqual(len({id(x) for x in sessions}),3)
                with self.assertRaises(ValueError):mapper.map_rows([{}]*4)
        finally:mapper.close()

    def test_resume_preserves_uploaded_and_unuploaded_mappings(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'result';out.mkdir()
            inputs=[dict(protein='P'+str(i),native='G'+str(i),taxon='1') for i in range(1,4)]
            source=root/'proteins.tsv'
            with source.open('w') as f:
                writer=csv.DictWriter(f,fieldnames=list(inputs[0]),delimiter='\t');writer.writeheader();writer.writerows(inputs)
            db=root/'cache.sqlite';sqlite3.connect(db).close()
            controls=dict(query={},selection_column='Select',selection_field='scaffold_oid',length_column='Length')
            settings=root/'settings.json';settings.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':controls}}}))
            checkpoint=root/'checkpoint.json';checkpoint.write_text(json.dumps(dict(started='2026-11-10T00:00:00+00:00',target_scaffolds=3,checked_proteins=1,skipped_cached_scaffolds=0,identified_scaffolds=2,added_scaffolds=1)))
            cfg=dict(input=str(source),output=str(out),source_settings=str(settings),base_url='https://example.org/img',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0,cache_database=str(db),cached_result_fastas=[],target_scaffolds=3,upload_batch_size=2,mapping_workers=2,resume_checkpoint=str(checkpoint),mapping_cache=str(root/'permanent.sqlite'),mapping_cache_timeout_seconds=1)
            cfg.update(scaffold_cache_database=str(root/'sequences.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1)
            (out/'request.json').write_text(json.dumps(dict(config=cfg,input_sha256=hashlib.sha256(source.read_bytes()).hexdigest())))
            with (out/'protein_to_scaffold.jsonl').open('w') as f:
                for i in (1,2):f.write(json.dumps(dict(**inputs[i-1],scaffold='S'+str(i),length=10,scaffold_source='https://example.org/S'+str(i)))+'\n')
            live={'S1'};uploads=[];looked_up=[]
            class Web:
                def __init__(self,*args):
                    self.base_url='https://example.org/img';self.settings=args[4]
                def request(self,*args):return '',self.base_url
            class Mapper:
                def __init__(self,*args):pass
                def map_rows(self,rows):
                    looked_up.extend(r['protein'] for r in rows)
                    return [dict(row=r,links=[dict(scaffold='S'+r['protein'][1:],length=10,url='https://example.org/source')],source='https://example.org/map') for r in rows]
                def close(self):pass
            def records(*args):
                return [dict(Select='<input type="checkbox" name="scaffold_oid" value="1 assembled '+s+'">',Length='10') for s in live]
            def prepare(web,taxon,entries,upload=True):
                ids={e['scaffold'] for e in entries}
                if upload:uploads.append(ids);live.update(ids)
                else:self.assertTrue(ids<=live)
            with patch.object(cart,'ImgWeb',Web),patch.object(cart,'ParallelMapper',Mapper),patch.object(cart,'table_records',records),patch.object(cart,'prepare_cart',prepare),patch.object(cart,'cached_sequence',return_value=None):
                cart.run(cfg)
            self.assertEqual(uploads,[{'S2'},{'S3'}])
            self.assertEqual(looked_up,['P2','P3'])
            self.assertEqual(live,{'S1','S2','S3'})
            status=json.loads((out/'status.json').read_text())
            self.assertEqual(status['stage'],'complete')
            self.assertEqual(status['checked_proteins'],3)
            self.assertEqual(status['added_scaffolds'],3)
            self.assertEqual(len((out/'protein_to_scaffold.jsonl').read_text().splitlines()),3)


if __name__=='__main__':unittest.main()
