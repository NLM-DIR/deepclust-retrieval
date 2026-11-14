"""Permanent relationships retain aliases, multi-contig links and partial-window successes."""
import csv
from pathlib import Path
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch
from urllib.parse import parse_qs,urlsplit

from scripts.deepclust.providers.img.img_mapping_cache import MappingCache,import_file
from scripts.deepclust.providers.img.img_parallel_mapping import ParallelMapper
from scripts.deepclust.common.nucleotide_common import Unresolved


class MappingTests(unittest.TestCase):
    def test_names_persist_with_history_without_changing_parent_mapping(self):
        with tempfile.TemporaryDirectory() as t:
            path=Path(t)/'cache.sqlite';c=MappingCache(path,1)
            row=dict(protein='P1',native='G1',taxon='1')
            c.remember(row,[dict(scaffold='S1',length=100,url='https://example.org/scaffold')],'https://example.org/detail')
            before=c.db.execute('SELECT digest FROM complete_lookups').fetchone()[0]
            old=dict(gene_name='hypothetical protein',gene_name_display='hypothetical protein')
            new=dict(gene_name='Terminase-like family',gene_name_display='Terminase-like family')
            c.store_annotation('1','G1',new,'https://example.org/detail?session=SECRET',{},'2026-11-13T12:00:00+00:00')
            c.store_annotation('1','G1',old,'https://example.org/detail',{},'2026-11-10T12:00:00+00:00')
            self.assertFalse(c.store_annotation('1','G1',dict(gene_name='-'),'https://example.org/detail',{}))
            c.close();c=MappingCache(path,1)
            self.assertEqual(c.lookup('1','G1')['annotation']['gene_name'],'Terminase-like family')
            self.assertNotIn('SECRET',c.annotation('1','G1')['source'])
            self.assertEqual(c.db.execute('SELECT count(*) FROM protein_annotations').fetchone()[0],2)
            self.assertEqual(c.db.execute('SELECT digest FROM complete_lookups').fetchone()[0],before)
            c.store_annotation('2','G1',old,'https://example.org/detail',{},'2026-11-14T12:00:00+00:00')
            self.assertEqual(c.annotation('1','G1')['gene_name'],'Terminase-like family')
            self.assertEqual(c.annotation('2','G1')['gene_name'],'hypothetical protein')
            c.close()

    def test_persists_aliases_and_one_to_many_without_an_http_request(self):
        with tempfile.TemporaryDirectory() as t:
            path=Path(t)/'permanent.sqlite';c=MappingCache(path,1)
            row=dict(protein='P1',native='G1',taxon='1')
            links=[dict(scaffold='S1',length=10,url='https://example.org/source'),dict(scaffold='S2',length=20,url='https://example.org/source')]
            c.remember(row,links,'https://example.org/detail?gene_oid=G1&session=SECRET');c.close()
            cfg=dict(mapping_cache=str(path),mapping_cache_timeout_seconds=1)
            mapper=ParallelMapper(cfg,{},1)
            try:
                with patch('scripts.deepclust.providers.img.img_parallel_mapping.ImgWeb',side_effect=AssertionError('Unexpected HTTP lookup')):
                    result=mapper.map_rows([dict(protein='SECOND_ALIAS',native='G1',taxon='1')])[0]
            finally:mapper.close()
            self.assertTrue(result['mapping_cache_hit']);self.assertEqual(len(result['links']),2)
            c=MappingCache(path,1)
            self.assertEqual(c.stats()['distinct_proteins'],2)
            self.assertNotIn('SECRET',c.lookup('1','G1')['source'])
            with self.assertRaises(ValueError):c.remember(row,[dict(scaffold='OTHER',length=7,url='https://example.org/source')],'https://example.org/detail')
            self.assertEqual(c.stats()['distinct_proteins'],2);c.close()

    def test_success_is_durable_when_another_request_in_window_fails(self):
        with tempfile.TemporaryDirectory() as t:
            path=Path(t)/'permanent.sqlite';MappingCache(path,2).close();barrier=threading.Barrier(2)
            class Web:
                def __init__(self,*args):self.base_url='https://example.org/img'
                def request(self,method,url):
                    barrier.wait(timeout=5)
                    if parse_qs(urlsplit(url).query)['gene_oid']==['BAD']:
                        raise Unresolved('browser_auth_required')
                    return '',url
            cfg=dict(mapping_cache=str(path),mapping_cache_timeout_seconds=2,base_url='https://example.org/img',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0,retry_delays_seconds=[])
            mapper=ParallelMapper(cfg,dict(metagenome_gene_query=dict(gene_oid='{gene}')),2)
            try:
                with patch('scripts.deepclust.providers.img.img_parallel_mapping.ImgWeb',Web),patch('scripts.deepclust.providers.img.img_parallel_mapping.Page'),patch('scripts.deepclust.providers.img.img_parallel_mapping.check_gene_identity'),patch('scripts.deepclust.providers.img.img_parallel_mapping.scaffold_links',return_value=[dict(scaffold='S1',length=10,url='https://example.org/source')]):
                    with self.assertRaises(Unresolved):mapper.map_rows([dict(protein='P1',native='GOOD',taxon='1'),dict(protein='P2',native='BAD',taxon='1')])
            finally:mapper.close()
            c=MappingCache(path,2);self.assertIsNotNone(c.lookup('1','GOOD'));self.assertIsNone(c.lookup('1','BAD'));c.close()

    def test_import_retains_versioned_rows_without_asserting_complete_response(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);source=root/'old.tsv';row=dict(member_id='P1',img_status='found',img_project='IMG_1',img_native_gene='G1',img_contig_id='S1',img_contig_length='10',img_nucleotide_version='V1',member_sequence='AAAA')
            with source.open('w') as f:
                w=csv.DictWriter(f,fieldnames=list(row),delimiter='\t');w.writeheader();w.writerow(row);w.writerow(row)
            c=MappingCache(root/'shared.sqlite',1);spec=dict(path=str(source),format='tsv',provider='IMG')
            r=import_file(c,spec);self.assertEqual(r['resolved_rows'],2)
            self.assertFalse(c.lookup('1','G1')['complete'])
            self.assertEqual(c.stats()['observations'],1)
            self.assertTrue(import_file(c,spec)['already_imported'])
            self.assertIn('AAAA',c.db.execute('SELECT evidence_json FROM relationships').fetchone()[0]);c.close()
            source.unlink()
            c=MappingCache(root/'shared.sqlite',1)
            self.assertEqual(c.lookup('1','G1')['links'][0]['scaffold'],'S1');c.close()


if __name__=='__main__':unittest.main()
