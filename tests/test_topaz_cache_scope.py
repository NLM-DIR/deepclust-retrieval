from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import tempfile
import threading
import unittest
from unittest.mock import MagicMock, patch

from scripts.deepclust.providers.catalogues.topaz_osf_resolve import get, merge_mappings, validate_cache_scope
from scripts.deepclust.providers.catalogues.topaz_osf_inventory import merge_inventory


class TopazCacheScopeTests(unittest.TestCase):
    def test_concurrent_inventory_updates_preserve_both_mags(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'shared/inventory.json'
            with ThreadPoolExecutor(max_workers=2) as pool:
                list(pool.map(lambda name:merge_inventory(path,name,dict(files=[])),['MAG1','MAG2']))
            self.assertEqual(set(merge_inventory(path)),{'MAG1','MAG2'})

    def test_concurrent_jobs_download_one_annotation(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg=dict(annotations_cache=tmp,timeout=[1,1],retry_delays_seconds=[])
            entry=dict(id='file',attributes=dict(name='source.gff.gz',size=4,extra=dict(hashes={})),links=dict(download='https://example.invalid'))
            response=MagicMock(status_code=200,content=b'data')
            response.__enter__.return_value=response
            with patch('scripts.deepclust.providers.catalogues.topaz_osf_resolve.requests.get',return_value=response) as fetch:
                with ThreadPoolExecutor(max_workers=2) as pool:
                    results=list(pool.map(lambda _:get(entry,cfg,threading.Event()),range(2)))
            self.assertEqual(fetch.call_count,1)
            self.assertEqual([item[0] for item in results],[b'data',b'data'])
            self.assertEqual(sum(item[1] for item in results),1)

    def test_concurrent_jobs_preserve_each_others_mappings(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'shared/mappings.json'
            rows=[dict(protein_id='p'+str(i),mag='mag',annotation_file_id=str(i)) for i in range(2)]
            with ThreadPoolExecutor(max_workers=2) as pool:
                list(pool.map(lambda row:merge_mappings(path,[row]),rows))
            self.assertEqual(set(merge_mappings(path,[])),{'p0','p1'})

    def test_receipt_must_be_outside_shared_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); cache=root/'cache'
            validate_cache_scope(dict(cache_root=str(cache),scan_receipt=str(root/'job/scan.json')))
            with self.assertRaisesRegex(ValueError,'outside the shared cache'):
                validate_cache_scope(dict(cache_root=str(cache),scan_receipt=str(cache/'catalogue/scan.json')))
            self.assertFalse(cache.exists())
