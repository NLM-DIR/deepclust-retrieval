"""A shard hold is insufficient: validate receipts and bytes before publication."""
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('shards', Path(__file__).parents[1] / 'search_diamond_shards.py')
shards = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shards)


class ShardMergeTests(unittest.TestCase):
    def fixture(self, root):
        volumes = [{'prefix': 'volume0'}, {'prefix': 'volume1'}]
        (root / 'manifest.json').write_text(json.dumps({'volumes': volumes, 'created': '2026-01-01T00:00:00+00:00'}))
        for n, volume in enumerate(volumes):
            d = root / ('shard_%02d' % n)
            d.mkdir()
            data = ('q\ts%d\t99\t10\t0\t0\t1\t10\t1\t10\t1e-10\t50\n' % n).encode()
            (d / 'hits.tsv').write_bytes(data)
            (d / 'complete.json').write_text(json.dumps(dict(status='complete', volume=volume,
                alignment_rows=1, sha256=hashlib.sha256(data).hexdigest(), task=n+1,
                hostname='fixture', elapsed_seconds=2.0, started='2026-01-01T00:00:01+00:00',
                finished='2026-01-01T00:00:03+00:00')))

    def test_merge_retains_both_shards_and_checks_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fixture(root)
            shards.merge(root)
            self.assertEqual(len((root / 'diamond.tsv').read_text().splitlines()), 2)
            summary = json.loads((root / 'summary.json').read_text())
            self.assertEqual(summary['alignment_rows'], 2)
            self.assertEqual(summary['distinct_subjects'], 2)

    def test_modified_output_is_not_published(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fixture(root)
            p = root / 'shard_01/hits.tsv'
            p.write_bytes(p.read_bytes().replace(b'99', b'98'))
            with self.assertRaisesRegex(RuntimeError, 'checksum/count'):
                shards.merge(root)
            self.assertFalse((root / 'diamond.tsv').exists())

    def test_failed_task_receipt_is_not_accepted(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fixture(root)
            p = root / 'shard_00/complete.json'
            receipt = json.loads(p.read_text())
            receipt['status'] = 'failed'
            p.write_text(json.dumps(receipt))
            with self.assertRaisesRegex(RuntimeError, 'Incomplete'):
                shards.merge(root)
            self.assertFalse((root / 'diamond.tsv').exists())
