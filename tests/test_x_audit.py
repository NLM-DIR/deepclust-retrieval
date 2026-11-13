import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from count_parquet_x import count_batch, count_long, prepare, worker, merge


class ParquetXTests(unittest.TestCase):
    def test_any_x_including_ends_and_lowercase_counts_once(self):
        self.assertEqual(count_batch(pa.array(['ACD','XAA','AAX','AXA','AxA','XXX','A*B'])),5)
        with self.assertRaisesRegex(ValueError,'Null'):count_batch(pa.array(['AAA',None]))

    def test_length_threshold_is_strict_and_counts_stored_sequence(self):
        self.assertEqual(count_long(pa.array(['AAA','AAAA','XAAAA','AAA*']),3),3)

    def test_partitioned_scan_and_resume_reconcile_all_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.parquet'
            pq.write_table(pa.table({'sequence':['AAA','XXA','AAA','AXA','AAX']}),source,row_group_size=2)
            config=root/'config.json';config.write_text(json.dumps(dict(parquet=str(source),sequence_column='sequence',output=str(root/'run'),tasks=2,python=sys.executable,batch_size=2,progress_seconds=60)))
            prepare(config);worker(root/'run',1)
            with self.assertRaises(FileNotFoundError):merge(root/'run')
            worker(root/'run',2);worker(root/'run',1);merge(root/'run')
            result=json.loads((root/'run/summary.json').read_text())
            self.assertEqual((result['rows'],result['rows_with_x'],result['rows_without_x']),(5,3,2))


@unittest.skipUnless(os.environ.get('DEEPCLUST_X_FILTER'),'Set DEEPCLUST_X_FILTER to the compiled native filter')
class FastaXTests(unittest.TestCase):
    def test_filter_and_audit_agree_and_preserve_retained_symbols(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);text='>kept\nACd*EF\n>head\nXAAA\n>tail\nAAAX\n>internal\nAXAA\n>lower\nAAxA\n'
            command=[os.environ['DEEPCLUST_X_FILTER'],'filter',str(root/'filter.json'),str(root/'excluded.gz')]
            result=subprocess.run(command,input=text,text=True,capture_output=True,check=True)
            self.assertEqual(result.stdout,'>kept\nACd*EF\n')
            stats=json.loads((root/'filter.json').read_text());self.assertEqual(stats['records_with_x'],4)
            self.assertEqual(len(gzip.open(root/'excluded.gz','rt').readlines()),5)
            result=subprocess.run([command[0],'audit',str(root/'audit.json'),'-'],input=text,text=True,capture_output=True,check=True)
            self.assertEqual(result.stdout,'');self.assertEqual(json.loads((root/'audit.json').read_text()),stats)


if __name__=='__main__':unittest.main()
