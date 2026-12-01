import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from concurrent.futures import ThreadPoolExecutor

from scripts.deepclust.providers.img.backfill_img_protein_names import run, fetch_names
from scripts.deepclust.providers.img.cache_img_protein_names import import_names
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache

REPO=Path(__file__).resolve().parents[1]


class ProteinNamesTests(unittest.TestCase):
    def setUp(self):
        self.pool=patch("scripts.deepclust.providers.img.backfill_img_protein_names.ProcessPoolExecutor",side_effect=lambda max_workers,mp_context:ThreadPoolExecutor(max_workers=max_workers))
        self.pool.start();self.addCleanup(self.pool.stop)

    def test_offline_import_fingerprint_and_idempotence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);file=root/'rows.json';file.write_text(json.dumps([dict(GeneID='1 assembled G1',TaxonID='1',GeneName='terminase')]))
            cfg=dict(path=str(file),sha256=hashlib.sha256(file.read_bytes()).hexdigest(),records_key=None,
                     source='https://example.org/table',observed_at='2026-11-13T00:00:00+00:00',observation_time_basis='fixture')
            columns=dict(protein='GeneID',taxon='TaxonID',gene_name='GeneName',gene_name_display='GeneNameDisp')
            cache=MappingCache(root/'cache.sqlite',1)
            self.assertEqual(import_names(cache,cfg,columns)['rows_with_names'],1)
            import_names(cache,cfg,columns)
            self.assertEqual(cache.db.execute('SELECT count(*) FROM protein_annotations').fetchone()[0],1)
            file.write_text('[]')
            with self.assertRaises(ValueError):import_names(cache,cfg,columns)
            cache.close()


if __name__=='__main__':unittest.main()
