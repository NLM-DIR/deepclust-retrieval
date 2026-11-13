import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from backfill_img_protein_names import run
from cache_img_protein_names import import_names
from img_mapping_cache import MappingCache

REPO=Path(__file__).resolve().parents[1]


class ProteinNamesTests(unittest.TestCase):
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
                return {('1','G2'):dict(gene_name='new')},'https://example.org/table'
            cfg['cookie_file']=str(root/'unused.cookies')
            with patch('backfill_img_protein_names.ImgWeb',return_value=Web()),patch('backfill_img_protein_names.fetch_names',side_effect=fetch),patch('backfill_img_protein_names.time.sleep'):
                run(cfg);run(cfg)
            self.assertEqual(calls,[['G2','G3']])
            status=json.loads((root/'out/status.json').read_text())
            self.assertEqual(status['outcomes'],dict(cached=1,found=1,missing=1))
            cache=MappingCache(root/'common.sqlite',1)
            self.assertEqual(cache.annotation('1','G2')['gene_name'],'new')
            self.assertEqual(cache.db.execute('SELECT count(*) FROM relationships').fetchone()[0],before)
            cache.close()


if __name__=='__main__':unittest.main()
