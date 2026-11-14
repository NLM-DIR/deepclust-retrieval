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

    def test_backfill_reuses_names_preserves_parents_and_resumes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=MappingCache(root/'common.sqlite',1)
            for gene in ['G1','G2','G3']:
                cache.remember(dict(protein='P'+gene,native=gene,taxon='1'),
                    [dict(scaffold='S'+gene,length=100,url='https://example.org/scaffold')],'https://example.org/detail')
            cache.store_annotation('1','G1',dict(gene_name='known'),'https://example.org/table',{})
            before=cache.db.execute('SELECT count(*) FROM relationships').fetchone()[0];cache.close()
            cfg=json.loads((REPO/'config/img-protein-name-backfill.example.json').read_text())
            cfg.update(mapping_cache=str(root/'common.sqlite'),output=str(root/'out'),source_settings=str(REPO/'scripts/deepclust/source_releases.json'),
                       cookie_file=None,request_log=str(root/'requests.jsonl'),batch_pause_seconds=.001)
            class Web:
                session=type('Session',(),{'close':lambda self:None})()
            calls=[]
            def fetch(web,controls,rows):
                calls.append([r['native'] for r in rows])
                return {('1','G2'):dict(gene_name='new')},'https://example.org/table',{}
            cfg['cookie_file']=str(root/'unused.cookies')
            with patch('scripts.deepclust.providers.img.backfill_img_protein_names.ImgWeb',return_value=Web()),patch('scripts.deepclust.providers.img.backfill_img_protein_names.fetch_names',side_effect=fetch),patch('scripts.deepclust.providers.img.backfill_img_protein_names.time.sleep'):
                run(cfg);run(cfg)
            self.assertEqual(calls,[['G2','G3']])
            status=json.loads((root/'out/status.json').read_text())
            self.assertEqual(status['outcomes'],dict(cached=1,found=1,missing=1))
            cache=MappingCache(root/'common.sqlite',1)
            self.assertEqual(cache.annotation('1','G2')['gene_name'],'new')
            self.assertEqual(cache.db.execute('SELECT count(*) FROM relationships').fetchone()[0],before)
            cache.close()

    def test_numeric_gene_missing_taxon_is_reported_without_guessing(self):
        controls=json.loads((REPO/'scripts/deepclust/source_releases.json').read_text())['img_scaffold_retrieval.py']['queries']['batch_mapping']
        web=type('Web',(),{'base_url':'https://example.org/main.cgi','request':lambda *a: ('page','https://example.org/main.cgi')})()
        records=[dict(GeneID='123',TaxonID='<a href="main.cgi?taxon_oid="></a>',Assembled='assembled',GeneName='hypothetical protein')]
        with patch('scripts.deepclust.providers.img.backfill_img_protein_names.table_records',return_value=records):
            names,source,rejected=fetch_names(web,controls,[dict(taxon='1',native='123')])
        self.assertEqual(names,{})
        self.assertEqual(rejected,{('1','123'):'taxon_not_returned'})
        records[0]['GeneID']='999'
        from scripts.deepclust.common.nucleotide_common import Unresolved
        with patch('scripts.deepclust.providers.img.backfill_img_protein_names.table_records',return_value=records),self.assertRaises(Unresolved):
            fetch_names(web,controls,[dict(taxon='1',native='123')])

    def test_parallel_batches_checkpoint_success_even_when_peer_fails(self):
        import threading
        from scripts.deepclust.common.nucleotide_common import Unresolved
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=MappingCache(root/'common.sqlite',1)
            for gene in ['G1','G2']:
                cache.remember(dict(protein=gene,native=gene,taxon='1'),[dict(scaffold='S'+gene,length=100,url='https://example.org/scaffold')],'https://example.org/detail')
            cache.close()
            cfg=json.loads((REPO/'config/img-protein-name-backfill.example.json').read_text())
            cfg.update(mapping_cache=str(root/'common.sqlite'),output=str(root/'out'),source_settings=str(REPO/'scripts/deepclust/source_releases.json'),cookie_file=str(root/'unused'),request_log=str(root/'requests.jsonl'),workers=2,batch_size=1)
            barrier=threading.Barrier(2)
            class Web:
                session=type('Session',(),{'close':lambda self:None})()
            def fetch(web,controls,rows):
                barrier.wait(timeout=5)
                if rows[0]['native']=='G2':raise Unresolved('browser_auth_required','fixture')
                return {('1','G1'):dict(gene_name='found')},'https://example.org/table',{}
            with patch('scripts.deepclust.providers.img.backfill_img_protein_names.ImgWeb',side_effect=lambda *a:Web()),patch('scripts.deepclust.providers.img.backfill_img_protein_names.fetch_names',side_effect=fetch),self.assertRaises(Unresolved):run(cfg)
            status=json.loads((root/'out/status.json').read_text())
            self.assertEqual(status['outcomes'],dict(found=1,pending=1))
            cfg['workers']=1
            with patch('scripts.deepclust.providers.img.backfill_img_protein_names.ImgWeb',side_effect=lambda *a:Web()),patch('scripts.deepclust.providers.img.backfill_img_protein_names.fetch_names',return_value=({},'https://example.org/table',{})),patch('scripts.deepclust.providers.img.backfill_img_protein_names.time.sleep'):run(cfg)
            self.assertEqual(json.loads((root/'out/status.json').read_text())['outcomes'],dict(found=1,missing=1))


if __name__=='__main__':unittest.main()
