"""Interrupted windows must be replayed, and changed inputs must not resume."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from map_img_requested_proteins import run


class RequestedMappingTests(unittest.TestCase):
    def test_interrupted_window_replayed_and_input_changes_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root/'input.tsv'
            source.write_text('protein\tnative\ttaxon\nP1\tG1\t1\nP2\tG2\t1\nP3\tG3\t1\n')
            settings = root/'source.json'
            settings.write_text(json.dumps({'img_scaffold_retrieval.py': {'queries': {}}}))
            cfg = dict(input=str(source), output=str(root/'out'), source_settings=str(settings),
                       mapping_cache=str(root/'shared.sqlite'), mapping_workers=2)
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
            with patch('map_img_requested_proteins.ParallelMapper', FakeMapper), patch('map_img_requested_proteins.BatchMapper', FakeMapper):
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
