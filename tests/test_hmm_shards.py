import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from search_hmm_shards import merge, sha


class HmmMergeTests(unittest.TestCase):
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


if __name__=='__main__':unittest.main()
