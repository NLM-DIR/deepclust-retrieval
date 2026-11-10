"""Batch identities, pagination, cache reuse and partial results must be durable."""
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch
from urllib.parse import urlsplit, parse_qs

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from img_batch_mapping import BatchMapper, validated_links
from img_mapping_cache import MappingCache
from nucleotide_common import Unresolved

BASE = 'https://example.org/cgi-bin/mer/main.cgi'
CONTROLS = dict(query=dict(section='MetaGeneTable', page='showExpandGeneTable',
                          expand_gene_table='inc_gene_scaf'), protein_parameter='gene_oid',
                columns=dict(protein='GeneID', taxon='TaxonID', assembly_type='Assembled',
                             scaffold='Scaffold', length='ScaffoldLength', scaffold_display='ScaffoldDisp'))


def record(native, scaffold):
    return dict(GeneID='1 assembled '+native, TaxonID='1', Assembled='assembled',
                Scaffold=scaffold, ScaffoldLength='100',
                ScaffoldDisp='<a href="?section=MetaScaffoldDetail&taxon_oid=1&scaffold_oid='+scaffold+'">'+scaffold+'</a>')


class BatchMappingTests(unittest.TestCase):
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
            calls=[]; records=[record('G1', 'S1'), record('G2', 'S2')]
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
            with patch('img_batch_mapping.ImgWeb', FakeWeb):
                mapper=BatchMapper(cfg, dict(batch_mapping=CONTROLS))
                result=mapper.map_rows(rows)
                self.assertEqual(len(calls), 3)
                self.assertTrue(all(not r['mapping_cache_hit'] for r in result))
                self.assertTrue(all(r['mapping_cache_hit'] for r in mapper.map_rows(rows)))
                self.assertEqual(len(calls), 3)
                mapper.close()
            cache=MappingCache(cfg['mapping_cache'], 1)
            self.assertEqual(cache.stats()['verified_proteins'], 2)
            self.assertEqual(cache.stats()['complete_native_lookups'], 0)
            cache.close()

    def test_missing_input_stops_but_retains_verified_returned_mapping(self):
        with tempfile.TemporaryDirectory() as directory:
            cfg=dict(mapping_cache=str(Path(directory)/'common.sqlite'), mapping_cache_timeout_seconds=1,
                     base_url=BASE, cookie_file=str(Path(directory)/'private.cookies'), timeout=[1, 1],
                     max_hops=1, request_interval=0, retry_delays_seconds=[], read_mapping_cache=True)
            web=types.SimpleNamespace(base_url=BASE, request=lambda *a: ('html', BASE), session=types.SimpleNamespace(close=lambda: None))
            rows=[dict(protein='P1', native='G1', taxon='1'), dict(protein='P2', native='G2', taxon='1')]
            with patch('img_batch_mapping.ImgWeb', return_value=web), patch('img_batch_mapping.table_records', return_value=[record('G1', 'S1')]):
                mapper=BatchMapper(cfg, dict(batch_mapping=CONTROLS))
                with self.assertRaises(Unresolved) as error: mapper.map_rows(rows)
                self.assertEqual(error.exception.reason, 'batch_mapping_incomplete')
                self.assertIsNotNone(mapper.cache.lookup('1', 'G1'))
                self.assertIsNone(mapper.cache.lookup('1', 'G2'))
                mapper.close()


if __name__ == '__main__': unittest.main()
