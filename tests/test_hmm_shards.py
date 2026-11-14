import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from search_hmm_shards import (merge, sha, normalize_scan, rows, model_records,
                               validate_config, model_location, estimated_file_count,
                               require_file_count_approval)


class HmmMergeTests(unittest.TestCase):
    def test_serial_configuration_requires_producer_filter_and_search_slots(self):
        with tempfile.TemporaryDirectory() as tmp:
            model=Path(tmp)/'model.hmm';model.write_text('HMMER3/f\nNAME a\nLENG 10\nGA 20 20;\n//')
            cfg=dict(model=str(model),engine='hmmscan',hmm_threads=0,scheduler=dict(slots=3),
                     sequence_filter='exclude_length_gt',length_limit=100000,
                     model_storage=dict(mode='node_local',scratch_env='TMPDIR'))
            validate_config(cfg)
            cfg['scheduler']['slots']=2
            with self.assertRaisesRegex(ValueError,'Allocate'):validate_config(cfg)

    def test_staging_verifies_every_model_file_and_cleans_up_on_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);run=root/'run';run.mkdir();scratch=root/'scratch';scratch.mkdir()
            names=['model.hmm'+suffix for suffix in ['', '.h3m','.h3i','.h3f','.h3p']]
            for name in names:(run/name).write_text(name)
            m=dict(config=dict(engine='hmmscan',model_storage=dict(mode='node_local',scratch_env='HMM_TEST_SCRATCH')),
                   frozen_files={name:sha(run/name) for name in names})
            with patch.dict('os.environ',{'HMM_TEST_SCRATCH':str(scratch)}):
                with model_location(run,m) as (model,receipt):
                    self.assertEqual(model.read_bytes(),(run/'model.hmm').read_bytes())
                    self.assertEqual(receipt['verified_sha256'],m['frozen_files'])
                    staged=model.parent
                self.assertFalse(staged.exists())
                with self.assertRaisesRegex(RuntimeError,'worker failure'):
                    with model_location(run,m) as (model,_):
                        staged=model.parent
                        raise RuntimeError('worker failure')
                self.assertFalse(staged.exists())
                (run/'model.hmm.h3f').write_text('corrupted')
                with self.assertRaisesRegex(ValueError,'Frozen model changed'):
                    with model_location(run,m):pass
                self.assertEqual(list(scratch.iterdir()),[])

    def test_file_count_includes_temporary_model_copies(self):
        cfg=dict(engine='hmmscan',model_storage=dict(mode='node_local'))
        self.assertEqual(estimated_file_count(cfg,53),1148)
        with self.assertRaisesRegex(ValueError,'explicit user permission'):require_file_count_approval(cfg,53)
        cfg['file_count_explicitly_approved']=True
        require_file_count_approval(cfg,53)

    def test_validates_receipts_and_labels_local_domain_statistics(self):
        with tempfile.TemporaryDirectory() as tmp:
            run=Path(tmp)
            (run/'manifest.json').write_text(json.dumps(dict(created='2026-11-13T00:00:00+00:00',model={'ACC':'fixture'},volumes=[{'prefix':'test'}])))
            hits=run/'shard_001.hits.tbl';domains=run/'shard_001.domains.tbl'
            hits.write_text('protein - model PFfixture 1e-9 45 0 2e-9 44 0 1 1 0 0 1 1 1 1 example protein\n')
            domains.write_text('protein - 500 model PFfixture 100 1e-9 45 0 1 1 2e-12 2e-9 44 0 11 90 101 180 100 181 0.99 example protein\n')
            receipt=dict(status='complete',task=1,volume='test',manifest_sha256=sha(run/'manifest.json'),target_sequences=10,elapsed_seconds=1,outputs={key:dict(path=p.name,sha256=sha(p),rows=1) for key,p in [('hits',hits),('domains',domains)]})
            (run/'shard_001.complete.json').write_text(json.dumps(receipt))
            merge(run)
            lines=(run/'domains.tsv').read_text().splitlines();values=dict(zip(lines[0].split('\t'),lines[1].split('\t')))
            self.assertEqual(values['model_coverage_percent'],'80.000000')
            self.assertEqual(values['target_alignment_coverage_percent'],'16.000000')
            self.assertEqual(values['shard_conditional_evalue'],'2e-12')
            self.assertEqual(values['description'],'example protein')
            with hits.open('a') as handle:handle.write('# corruption\n')
            with self.assertRaisesRegex(ValueError,'checksum'):merge(run)

    def test_missing_receipt_cannot_publish_complete_result(self):
        with tempfile.TemporaryDirectory() as tmp:
            run=Path(tmp);(run/'manifest.json').write_text(json.dumps(dict(volumes=[dict(prefix='missing')])) )
            with self.assertRaises(FileNotFoundError):merge(run)
            self.assertFalse((run/'summary.json').exists())

    def test_scan_orientation_preserves_model_and_protein_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);raw=root/'raw';out=root/'normalized'
            raw.write_text('model PFtest 178 protein - 500 1e-9 45 0 1 1 2e-12 2e-9 44 0 1 178 300 477 299 478 0.99 model description\n')
            normalize_scan(raw,out,22);r=list(rows(out,22))[0]
            self.assertEqual(r[:6],['protein','-','500','model','PFtest','178'])
            self.assertEqual(r[15:19],['1','178','300','477'])
            self.assertEqual(r[-1],'model description')
            raw.write_text('model PFtest protein - 1e-9 45 0 2e-9 44 0 1 1 0 0 1 1 1 1 model description\n')
            normalize_scan(raw,out,18);self.assertEqual(list(rows(out,18))[0][:4],['protein','-','model','PFtest'])

    def test_library_models_need_unique_names_but_accessions_are_optional(self):
        text='HMMER3/f\nNAME a\nLENG 10\nGA 20 20;\n//\nHMMER3/f\nNAME b\nLENG 20\nGA 30 30;\n//'
        self.assertEqual(len(model_records(text)),2)
        self.assertEqual(model_records(text)[0]['ACC'],'')
        with self.assertRaisesRegex(ValueError,'Duplicate'):model_records(text.replace('NAME b','NAME a'))


if __name__=='__main__':unittest.main()
