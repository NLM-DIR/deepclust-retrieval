import importlib.util
import json
from pathlib import Path
import tempfile
import sys
import unittest
from unittest.mock import patch

import pyarrow as pa
import pyarrow.parquet as pq

SCRIPT = Path(__file__).resolve().parents[1] / 'scripts/deepclust/indexing/build_accession_index.py'


def module(path):
    spec = importlib.util.spec_from_file_location('accession_index', path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


class AccessionIndexTest(unittest.TestCase):

    def test_memory_headroom_and_cgroup_ancestors(self):
        m = module(SCRIPT)
        c = dict(memory_limit='6GB', max_memory_fraction=0.6)
        with self.assertRaisesRegex(RuntimeError, 'Insufficient process memory headroom'):
            m.memory_preflight(c, {'job': 6 * 1024**3})
        self.assertEqual(m.memory_preflight(c, {'job': 12 * 1024**3})['duckdb_memory_bytes'], 6000000000)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            membership = root / 'membership'
            membership.write_text('0::/job/master\n')
            mount = root / 'cg'; (mount / 'job/master').mkdir(parents=True)
            (mount / 'memory.max').write_text('max')
            (mount / 'job/memory.max').write_text(str(6 * 1024**3))
            (mount / 'job/master/memory.max').write_text(str(12 * 1024**3))
            with self.assertRaises(RuntimeError):
                m.memory_preflight(c, m.cgroup_memory_limits(membership, mount))
            membership.write_text('5:memory:/job/master\n')
            (mount / 'memory/job/master').mkdir(parents=True)
            (mount / 'memory/job/master/memory.limit_in_bytes').write_text(str(12 * 1024**3))
            self.assertEqual(min(m.cgroup_memory_limits(membership, mount).values()), 12 * 1024**3)

    def test_complete_exact_many_to_many_and_negative(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            src = base / 'source.parquet'
            # Repeated accession spans multiple source row groups and tasks.
            pq.write_table(pa.table({'f0': ['abc', 'xyz', 'abc', 'ABC', 'abc'],
                                     'f1': ['AA'] * 5,
                                     'f2': ['c1', 'c2', 'c3', 'c4', 'c1']}), src, row_group_size=2)
            c = dict(source=str(src), output=str(base / 'index'), partition_tasks=2,
                     threads=1, memory_limit='256MB', max_memory_fraction=0.6, max_temp_directory_size='1GB',
                     max_open_files=1024, partition_flush_rows=65536, batch_rows=2,
                     row_group_rows=2048, minimum_free_bytes=0)
            config = base / 'config.json'
            config.write_text(json.dumps(c))
            module(SCRIPT).prepare(c, config)
            m = module(base / 'index/worker.py')
            m.partition(c, 1)
            with self.assertRaises(FileNotFoundError):
                m.sort_bucket(c, 1)
            m.partition(c, 2)
            for task in range(1, 257):
                m.sort_bucket(c, task)
            m.finalize(c)
            out = base / 'hits.tsv'
            m.lookup(c, ['abc', 'ABC', 'missing'], out)
            lines = out.read_text().splitlines()
            self.assertEqual(sum(x.startswith('abc\t') for x in lines), 3)
            self.assertIn('ABC\tc4\t1\tfound', lines)
            self.assertIn('missing\t\t\tabsent_from_complete_index', lines)
            receipt = json.loads((base / 'index/complete.json').read_text())
            self.assertEqual(receipt['rows'], 5)
            with self.assertRaises(FileExistsError):
                m.partition(c, 1)
            c['source'] = str(src)
            src.touch()
            with self.assertRaises(RuntimeError):
                m.checked(c)


if __name__ == '__main__':
    unittest.main()
