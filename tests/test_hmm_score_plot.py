import json
from pathlib import Path
import tempfile
import unittest
import numpy as np

from scripts.deepclust.plots.plot_hmm_model_scores import collect, sha


def hit(protein, score):
    return f'Model - {protein} - 1e-8 {score} 0 1e-8 20 0 1 1 1 0 1 1 1 1 description\n'


class CheckpointPlotTests(unittest.TestCase):
    def test_merged_weighted_scores_match_expanded_histogram_and_median(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            model = root/'model.hmm'
            model.write_text('NAME Model\nGA 10 10;\n//\nNAME Empty\nGA 10 10;\n//\n')
            values = [10., 10., 10., 20., 30., 100.]
            path = root/'hits.tsv'
            path.write_text('shard\ttarget\ttarget_accession\tmodel\tmodel_accession\tsequence_evalue\tsequence_score\tsequence_bias\n' +
                            ''.join(f'1\tNR_{i//2}\t-\tModel\t-\t1e-8\t{score}\t0\n'
                                    for i, score in enumerate(values)))
            receipt = root/'summary.json'
            receipt.write_text(json.dumps(dict(status='complete', outputs=dict(hits=dict(
                sha256=sha(path), rows=len(values))))))
            cfg = dict(input_format='merged', input=str(path), completion_receipt=str(receipt),
                       model_library=str(model), bins=4)
            result = collect(cfg)
            panel = next(p for p in result['panels'] if p['model']=='Model')
            counts, edges = np.histogram(values, bins=4)
            self.assertEqual(panel['counts'], counts.tolist())
            self.assertEqual(panel['edges'], edges.tolist())
            self.assertEqual(panel['median'], float(np.median(values)))
            self.assertEqual(panel['database_counts']['NR'], counts.tolist())
            self.assertEqual(result['unique_protein_ids'], 3)
            self.assertEqual(result['total_rows'], 6)
            empty = next(p for p in result['panels'] if p['model']=='Empty')
            self.assertIsNone(empty['median'])
            receipt.write_text(json.dumps(dict(status='complete', outputs=dict(hits=dict(
                sha256='incorrect', rows=len(values))))))
            with self.assertRaisesRegex(ValueError, 'not validated'):
                collect(cfg)

    def setup_run(self, root):
        run=root/'run';run.mkdir()
        cp=root/'checkpoint'/'shard_001';cp.mkdir(parents=True)
        (run/'model.hmm').write_text('NAME Model\nGA 10 10;\n//\n')
        (run/'manifest.json').write_text(json.dumps({'volumes':[{},{}]}))
        (run/'shard_001.hits.partial').write_text(hit('NR_before',20)+hit('NR_boundary',21))
        (cp/'prefix.hits.tbl').write_text(hit('NR_before',20))
        (cp/'suffix.hits.partial').write_text(hit('NR_boundary',21)+hit('NR_new',22)+'torn')
        (cp/'checkpoint.json').write_text(json.dumps(dict(task=1,
            manifest_sha256=sha(run/'manifest.json'),tables=dict(hits=dict(
                repaired_prefix_sha256=sha(cp/'prefix.hits.tbl'))))))
        (run/'shard_002.hits.hmmscan.tbl').write_text(hit('Mgnify_test',30))
        (run/'shard_002.complete.json').write_text('{}')
        return dict(input_format='hmmscan_run',run=str(run),checkpoint_root=str(cp.parent),
                    model_library=str(run/'model.hmm'),expected_shards=2,bins=4),cp,run

    def test_continuation_replaces_original_and_drops_torn_line(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg,cp,run=self.setup_run(Path(tmp));result=collect(cfg)
            self.assertEqual(result['total_rows'],4)
            self.assertEqual(result['unique_protein_ids'],4)
            self.assertEqual(len(result['sources']),3)
            self.assertNotIn(str(run/'shard_001.hits.partial'),[s['path'] for s in result['sources']])

    def test_completed_result_replaces_both_continuation_parts(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg,cp,run=self.setup_run(Path(tmp))
            (run/'shard_001.complete.json').write_text('{}')
            (run/'shard_001.hits.hmmscan.tbl').write_text(hit('NR_final',40))
            result=collect(cfg)
            self.assertEqual(result['total_rows'],2)
            self.assertEqual(len(result['sources']),2)

    def test_database_stacks_use_shared_edges_and_conserve_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg,_,_=self.setup_run(Path(tmp))
            with Path(cfg['model_library']).open('a') as handle:
                handle.write('NAME Empty\nGA 10 10;\n//\n')
            result=collect(cfg)
            panel=next(p for p in result['panels'] if p['model']=='Model')
            self.assertEqual(panel['counts'],[3,0,0,1])
            self.assertEqual(panel['database_counts'],{'Mgnify':[0,0,0,1],'NR':[3,0,0,0]})
            empty=next(p for p in result['panels'] if p['model']=='Empty')
            self.assertEqual(empty['count'],0)
            self.assertEqual(empty['database_counts'],{})

    def test_overlap_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg,cp,_=self.setup_run(Path(tmp))
            (cp/'suffix.hits.partial').write_text(hit('NR_before',20))
            with self.assertRaisesRegex(ValueError,'both checkpoint'):
                collect(cfg)

    def test_wrong_prefix_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg,cp,_=self.setup_run(Path(tmp))
            (cp/'prefix.hits.tbl').write_text(hit('NR_corrupt',20))
            with self.assertRaisesRegex(ValueError,'checksum'):
                collect(cfg)


if __name__ == '__main__':
    unittest.main()
