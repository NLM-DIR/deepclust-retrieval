"""Interrupted windows must be replayed, and changed inputs must not resume."""
import json
import csv
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.img.map_img_requested_proteins import run


class RequestedMappingTests(unittest.TestCase):
    def test_unmapped_report_survives_replay_without_duplicate_rows(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            source=root/'input.tsv';source.write_text('protein\tnative\ttaxon\nP1\tG1\t1\nP2\tG2\t1\nP3\tG3\t1\n')
            settings=root/'settings.json';settings.write_text(json.dumps({'img_scaffold_retrieval.py': {'queries': {}}}))
            cfg=dict(input=str(source), output=str(root/'out'), source_settings=str(settings),
                     mapping_cache=str(root/'cache.sqlite'), mapping_workers=2, unmapped_output=str(root/'unmapped.tsv'))
            class FakeMapper:
                fail=True
                def __init__(self, *args): pass
                def close(self): pass
                def map_rows(self, rows):
                    if rows[0]['protein']=='P3' and self.fail: raise RuntimeError('network fixture')
                    return [dict(row=r, links=[], status='unmapped', reason='mapping_unverified', detail='Missing scaffold identifier')
                            if r['protein']=='P2' else dict(row=r, links=[dict(scaffold='S', length=10)]) for r in rows]
            with patch('scripts.deepclust.providers.img.map_img_requested_proteins.ParallelMapper', FakeMapper):
                with self.assertRaises(RuntimeError): run(cfg)
                status=root/'out/status.json';state=json.loads(status.read_text())
                self.assertEqual((state['mapped_proteins'],state['unmapped_proteins']), (1,1))
                # Model a crash after report publication but before checkpoint advancement.
                state.update(processed_proteins=0,mapped_proteins=0,unmapped_proteins=0,mapped_relationships=0)
                status.write_text(json.dumps(state));FakeMapper.fail=False
                run(cfg, resume=True)
            result=json.loads((root/'out/completion.json').read_text())
            self.assertEqual((result['processed_proteins'],result['mapped_proteins'],result['unmapped_proteins']), (3,2,1))
            with (root/'unmapped.tsv').open() as f: rows=list(csv.DictReader(f, delimiter='\t'))
            self.assertEqual(len(rows),1)
            self.assertEqual((rows[0]['protein'],rows[0]['native'],rows[0]['taxon']), ('P2','G2','1'))

    def test_interrupted_window_replayed_and_input_changes_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root/'input.tsv'
            source.write_text('protein\tnative\ttaxon\nP1\tG1\t1\nP2\tG2\t1\nP3\tG3\t1\n')
            settings = root/'source.json'
            settings.write_text(json.dumps({'img_scaffold_retrieval.py': {'queries': {}}}))
            cfg = dict(input=str(source), output=str(root/'out'), source_settings=str(settings),
                       mapping_cache=str(root/'shared.sqlite'), mapping_workers=2,
                       unmapped_output=str(root/'unmapped.tsv'))
            calls = []
            class FakeMapper:
                fail = True
                def __init__(self, *args): pass
                def close(self): pass
                def map_rows(self, rows):
                    calls.append([r['protein'] for r in rows])
                    if rows[0]['protein'] == 'P3' and self.fail:
                        raise RuntimeError('interrupted')
                    return [dict(row=r, links=[dict(scaffold='S', length=10)]) for r in rows]
            with patch('scripts.deepclust.providers.img.map_img_requested_proteins.ParallelMapper', FakeMapper), patch('scripts.deepclust.providers.img.map_img_requested_proteins.BatchMapper', FakeMapper):
                with self.assertRaises(RuntimeError): run(cfg)
                self.assertEqual(json.loads((root/'out/status.json').read_text())['processed_proteins'], 2)
                FakeMapper.fail = False
                upgraded=dict(cfg, mapping_method='expanded_table', mapping_batch_size=50, mapping_workers=1)
                run(upgraded, resume=True)
                self.assertEqual(calls, [['P1', 'P2'], ['P3'], ['P3']])
                self.assertEqual(json.loads((root/'out/completion.json').read_text())['processed_proteins'], 3)
                source.write_text(source.read_text().replace('G3', 'G4'))
                with self.assertRaises(ValueError): run(cfg, resume=True)


if __name__ == '__main__': unittest.main()
