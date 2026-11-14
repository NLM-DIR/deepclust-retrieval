"""Batch identities, pagination, cache reuse and partial results must be durable."""
import json
from pathlib import Path
import sys
import tempfile
import types
import threading
import unittest
from unittest.mock import patch
from urllib.parse import urlsplit, parse_qs

from scripts.deepclust.providers.img.img_batch_mapping import BatchMapper, ParallelBatchMapper, validated_links
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.common.nucleotide_common import Unresolved

BASE = 'https://example.org/cgi-bin/mer/main.cgi'
CONTROLS = dict(query=dict(section='MetaGeneTable', page='showExpandGeneTable',
                          expand_gene_table='inc_gene_scaf'), protein_parameter='gene_oid',
                columns=dict(protein='GeneID', taxon='TaxonID', assembly_type='Assembled',
                             scaffold='Scaffold', length='ScaffoldLength', scaffold_display='ScaffoldDisp',
                             gene_name='GeneName',gene_name_display='GeneNameDisp'))


def record(native, scaffold):
    return dict(GeneID='1 assembled '+native, TaxonID='1', Assembled='assembled',
                Scaffold=scaffold, ScaffoldLength='100',
                ScaffoldDisp='<a href="?section=MetaScaffoldDetail&taxon_oid=1&scaffold_oid='+scaffold+'">'+scaffold+'</a>')


class BatchMappingTests(unittest.TestCase):
    def test_three_concurrent_batches_retain_successes_when_another_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            cfg=dict(mapping_workers=3, mapping_batch_size=50,
                     mapping_cache=str(Path(directory)/'common.sqlite'))
            barrier=threading.Barrier(3)
            instances=[]; sizes=[]
            class FakeBatch:
                def __init__(self, config, settings):
                    self.owner=threading.get_ident()
                    self.cache=MappingCache(config['mapping_cache'], 10)
                    instances.append(self)
                def map_rows(self, rows):
                    if self.owner != threading.get_ident(): raise AssertionError('Shared worker state')
                    sizes.append(len(rows));barrier.wait(timeout=10)
                    if rows[0]['protein']=='P50': raise Unresolved('network_error', 'fixture')
                    for row in rows:
                        self.cache.remember(row, [dict(scaffold='S'+row['native'], length=100, url=BASE)], BASE, verified_now=False)
                    return [dict(row=row, links=[]) for row in rows]
                def close(self): self.cache.close()
            rows=[dict(protein='P'+str(i), native='G'+str(i), taxon='1') for i in range(150)]
            with patch('scripts.deepclust.providers.img.img_batch_mapping.BatchMapper', FakeBatch):
                mapper=ParallelBatchMapper(cfg, {})
                try:
                    with self.assertRaises(Unresolved): mapper.map_rows(rows)
                    self.assertEqual(sorted(sizes), [50, 50, 50])
                    self.assertEqual(len({m.owner for m in instances}), 3)
                    with self.assertRaises(RuntimeError): mapper.map_rows(rows)
                finally: mapper.close()
            cache=MappingCache(cfg['mapping_cache'], 10)
            self.assertEqual(cache.stats()['verified_proteins'], 100)
            self.assertIsNotNone(cache.lookup('1', 'G0'))
            self.assertIsNone(cache.lookup('1', 'G50'))
            self.assertIsNotNone(cache.lookup('1', 'G149'))
            cache.close()

    def test_rejects_wrong_identity_length_and_link(self):
        requested=[dict(protein='P1', native='G1', taxon='1')]
        for key, value in [('GeneID', '1 assembled OTHER'), ('TaxonID', '2'),
                           ('ScaffoldLength', '0'), ('Assembled', 'unassembled'),
                           ('ScaffoldDisp', '<a href="https://elsewhere.org/?scaffold_oid=S1">S1</a>')]:
            r=record('G1', 'S1');r[key]=value
            with self.subTest(key=key), self.assertRaises(Unresolved):
                validated_links([r], requested, CONTROLS, BASE)
        r=record('G1', 'S1');other=dict(r, ScaffoldLength='101')
        with self.assertRaises(Unresolved): validated_links([r, other], requested, CONTROLS, BASE)
        links=validated_links([r, record('G1', 'S2')], requested, CONTROLS, BASE)
        self.assertEqual(len(links[('1', 'G1')]), 2)

    def test_paginated_batch_then_reuse_without_http(self):
        with tempfile.TemporaryDirectory() as directory:
            cfg=dict(mapping_cache=str(Path(directory)/'common.sqlite'), mapping_cache_timeout_seconds=1,
                     base_url=BASE, cookie_file=str(Path(directory)/'private.cookies'), timeout=[1, 1],
                     max_hops=1, request_interval=0, retry_delays_seconds=[], read_mapping_cache=True)
            calls=[]; records=[dict(record('G1', 'S1'),GeneName='Terminase-like family',GeneNameDisp='Terminase-like family'), record('G2', 'S2')]
            class FakeWeb:
                def __init__(self, *args):
                    self.base_url=BASE
                    self.session=types.SimpleNamespace(close=lambda: None)
                def request(self, method, url):
                    calls.append(url)
                    self.assert_read_only(method)
                    if 'json_proxy.cgi' not in url:
                        return ('new YAHOO.util.DataSource("json_proxy.cgi?table=fixture&"); '
                                'initialRequest: "startIndex=0&results=1"', url)
                    start=int(parse_qs(urlsplit(url).query)['startIndex'][0])
                    return json.dumps(dict(records=records[start:start+1], totalRecords=len(records))), url
                def assert_read_only(self, method):
                    if method != 'get': raise AssertionError('Unexpected mutation')
            rows=[dict(protein='P1', native='G1', taxon='1'), dict(protein='P2', native='G2', taxon='1')]
            with patch('scripts.deepclust.providers.img.img_batch_mapping.ImgWeb', FakeWeb):
                mapper=BatchMapper(cfg, dict(batch_mapping=CONTROLS))
                result=mapper.map_rows(rows)
                self.assertEqual(len(calls), 3)
                self.assertTrue(all(not r['mapping_cache_hit'] for r in result))
                self.assertEqual(result[0]['annotation']['gene_name'],'Terminase-like family')
                self.assertNotIn('annotation',result[1])
                self.assertTrue(all(r['mapping_cache_hit'] for r in mapper.map_rows(rows)))
                self.assertEqual(len(calls), 3)
                mapper.close()
            cache=MappingCache(cfg['mapping_cache'], 1)
            self.assertEqual(cache.stats()['verified_proteins'], 2)
            self.assertEqual(cache.stats()['complete_native_lookups'], 0)
            self.assertEqual(cache.lookup('1','G1')['annotation']['gene_name'],'Terminase-like family')
            self.assertIsNone(cache.annotation('2','G1'))
            cache.close()

    def test_missing_inputs_skipped_and_valid_returned_mapping_retained(self):
        with tempfile.TemporaryDirectory() as directory:
            cfg=dict(mapping_cache=str(Path(directory)/'common.sqlite'), mapping_cache_timeout_seconds=1,
                     base_url=BASE, cookie_file=str(Path(directory)/'private.cookies'), timeout=[1, 1],
                     max_hops=1, request_interval=0, retry_delays_seconds=[], read_mapping_cache=True)
            web=types.SimpleNamespace(base_url=BASE, request=lambda *a: ('new YAHOO.util.DataSource("json_proxy.cgi");', BASE), session=types.SimpleNamespace(close=lambda: None))
            rows=[dict(protein='P1', native='G1', taxon='1'), dict(protein='P2', native='G2', taxon='1'), dict(protein='P3', native='G3', taxon='1')]
            missing=record('G2', '-');missing.update(ScaffoldLength='-', ScaffoldDisp='-',GeneName='hypothetical protein')
            with patch('scripts.deepclust.providers.img.img_batch_mapping.ImgWeb', return_value=web), patch('scripts.deepclust.providers.img.img_batch_mapping.table_records', return_value=[record('G1', 'S1'), missing]):
                mapper=BatchMapper(cfg, dict(batch_mapping=CONTROLS))
                results=mapper.map_rows(rows)
                self.assertEqual(results[1]['reason'], 'mapping_unverified')
                self.assertEqual(results[2]['reason'], 'protein_not_returned')
                self.assertEqual(results[1]['status'], 'unmapped')
                self.assertIsNotNone(mapper.cache.lookup('1', 'G1'))
                self.assertIsNone(mapper.cache.lookup('1', 'G2'))
                self.assertEqual(results[1]['annotation']['gene_name'],'hypothetical protein')
                self.assertEqual(mapper.cache.annotation('1','G2')['gene_name'],'hypothetical protein')
                with patch.object(web, 'request', return_value=('unrecognized page', BASE)):
                    with self.assertRaises(Unresolved) as error: mapper.map_rows(rows)
                    self.assertEqual(error.exception.reason, 'batch_mapping_interface_unrecognized')
                mapper.close()


if __name__ == '__main__': unittest.main()
