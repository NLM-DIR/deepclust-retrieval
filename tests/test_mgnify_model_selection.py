import gzip
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
import sqlite3

from scripts.deepclust.plots.prepare_model_mgnify_requests import prepare
from scripts.deepclust.plots.plot_phage_integrase_scaffold_lengths import lookup_lengths_two_stage


class ModelSelectionTests(unittest.TestCase):
    def test_two_stage_preserves_link_weights_and_invalid_mapping_reasons(self):
        con = sqlite3.connect(':memory:')
        con.execute('PRAGMA temp_store=MEMORY')
        con.executescript('CREATE TABLE links(protein_id INTEGER,contig_id INTEGER,PRIMARY KEY(protein_id,contig_id)) WITHOUT ROWID;'
                          'CREATE TABLE scaffolds(contig_id INTEGER PRIMARY KEY,contig_length INTEGER);'
                          'CREATE TEMP TABLE requested(protein_id INTEGER PRIMARY KEY);')
        con.executemany('INSERT INTO requested VALUES(?)', [(i,) for i in range(1, 6)])
        con.executemany('INSERT INTO links VALUES(?,?)', [(1,10),(1,11),(2,10),(3,12),(4,13)])
        con.executemany('INSERT INTO scaffolds VALUES(?,?)', [(10,100),(11,0),(12,300)])
        state = {}
        result = lookup_lengths_two_stage(con, {'progress_seconds': 1000},
                                          lambda stage, **kw: state.update(stage=stage, **kw), state)
        lengths, found, valid, invalid, links, _ = result
        self.assertEqual(dict(lengths), {100:2, 300:1})
        self.assertEqual(found, {1,2,3,4})
        self.assertEqual(valid, {1,2,3})
        self.assertEqual((invalid, links), (2,5))
        self.assertEqual(state['contigs_read'], 4)
        self.assertEqual(state['weighted_links_read'], 5)
        con.close()

    def fixture(self, root):
        hits = root/'hits.tsv'
        hits.write_text('shard\ttarget\ttarget_accession\tmodel\tmodel_accession\tscore\n'
                        '1\tMgnify_MGYP000000000002\t-\tA\tPF1\t20\n'
                        '1\tMgnify_MGYP000000000001\t-\tA\tPF1\t30\n'
                        '1\tMgnify_MGYP000000000002\t-\tA\tPF1\t20\n'
                        '1\tMgnify_MGYP000000000002\t-\tB\tPF2\t40\n'
                        '1\tNR_abc\t-\tA\tPF1\t20\n')
        receipt = root/'summary.json'
        receipt.write_text(json.dumps({'status': 'complete', 'outputs': {'hits': {
            'rows': 5, 'sha256': hashlib.sha256(hits.read_bytes()).hexdigest()}}}))
        configs = []
        for model in ['A', 'B']:
            path = root/(model+'.json')
            path.write_text(json.dumps(dict(model=model, hits=str(hits), hits_summary=str(receipt),
                protein_pattern=r'Mgnify_MGYP(\d+)', selected_proteins=str(root/(model+'.tsv.gz')),
                selection_receipt=str(root/(model+'.selection.json')))))
            configs.append(str(path))
        return {'analyses': configs, 'progress_every_rows': 100, 'gzip_compresslevel': 1}, receipt

    def test_shared_input_exact_model_sets_and_sorted_numeric_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg, _ = self.fixture(root)
            rows = prepare(cfg)
            self.assertEqual([(r['selected_hit_rows'], r['selected_proteins']) for r in rows], [(3, 2), (1, 1)])
            with gzip.open(root/'A.tsv.gz', 'rt') as f:
                self.assertEqual([line.rstrip().split('\t')[-1] for line in f][1:], ['1', '2'])
            with self.assertRaises(AssertionError):
                prepare(cfg)

    def test_changed_source_is_rejected_before_request_files_written(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg, receipt = self.fixture(root)
            data = json.loads(receipt.read_text())
            data['outputs']['hits']['sha256'] = 'incorrect'
            receipt.write_text(json.dumps(data))
            with self.assertRaises(AssertionError):
                prepare(cfg)
            self.assertFalse((root/'A.tsv.gz').exists())


if __name__ == '__main__':
    unittest.main()
