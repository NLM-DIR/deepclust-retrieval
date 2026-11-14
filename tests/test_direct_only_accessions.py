import importlib.util
from pathlib import Path
import tempfile
import unittest

import pyarrow as pa
import pyarrow.parquet as pq


class LookupTest(unittest.TestCase):
    def test_exact_lookup_reads_all_duplicate_boundary_groups(self):
        path = Path(__file__).resolve().parents[1] / 'scripts/deepclust/search/compare_direct_only_accessions.py'
        spec = importlib.util.spec_from_file_location('compare', path)
        m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td); (root / 'buckets').mkdir(); p = root / 'buckets/90.parquet'
            pq.write_table(pa.table({'accession': ['ABC', 'abc', 'abc', 'zzz'],
                                     'cluster': ['upper', 'one', 'two', 'last'],
                                     'source_row_group': [0, 1, 2, 3]}), p, row_group_size=2)
            s = p.stat(); receipt = dict(bytes=s.st_size, mtime_ns=s.st_mtime_ns)
            rows, groups = m.lookup_bucket(root, '90', ['abc', 'missing'], receipt)
            self.assertEqual(groups, 2)
            self.assertEqual([x['cluster'] for x in rows], ['one', 'two'])
            p.touch()
            with self.assertRaises(RuntimeError):
                m.lookup_bucket(root, '90', ['abc'], receipt)


if __name__ == '__main__':
    unittest.main()
