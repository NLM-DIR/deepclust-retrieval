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
from scripts.deepclust.audit.count_parquet_lengths import count_long, prepare, worker, merge


class ParquetLengthTests(unittest.TestCase):
    def test_length_threshold_is_strict_and_counts_stored_sequence(self):
        self.assertEqual(count_long(pa.array(['AAA','AAAA','XAAAA','AAA*']),3),3)

    def test_partitioned_scan_and_resume_reconcile_all_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.parquet'
            pq.write_table(pa.table({'sequence':['AAA','XXA','AAA','AXA','AAX']}),source,row_group_size=2)
            config=root/'config.json';config.write_text(json.dumps(dict(parquet=str(source),sequence_column='sequence',output=str(root/'run'),tasks=2,python=sys.executable,batch_size=2,progress_seconds=60,length_threshold=2)))
            prepare(config);worker(root/'run',1)
            with self.assertRaises(FileNotFoundError):merge(root/'run')
            worker(root/'run',2);worker(root/'run',1);merge(root/'run')
            result=json.loads((root/'run/summary.json').read_text())
            self.assertEqual((result['rows'],result['rows_over_length']),(5,5))

    def test_imports_only_validated_length_checkpoints(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.parquet'
            pq.write_table(pa.table({'sequence':['AA','XXX','AAAA','X']}),source,row_group_size=1)
            cfg=dict(parquet=str(source),sequence_column='sequence',output=str(root/'old'),tasks=2,
                python=sys.executable,batch_size=2,progress_seconds=60,length_threshold=2)
            config=root/'config.json';config.write_text(json.dumps(cfg));prepare(config);worker(root/'old',1)
            old_state=root/'old/task_001.json';state=json.loads(old_state.read_text());state['rows_with_x']=1;old_state.write_text(json.dumps(state))
            cfg.update(output=str(root/'new'),resume_from_run=str(root/'old'));config.write_text(json.dumps(cfg));prepare(config)
            imported=json.loads((root/'new/task_001.json').read_text());self.assertNotIn('rows_with_x',imported)
            worker(root/'new',1);worker(root/'new',2);merge(root/'new')
            result=json.loads((root/'new/summary.json').read_text());self.assertEqual((result['rows'],result['rows_over_length']),(4,2))
            state['rows']=1;old_state.write_text(json.dumps(state));cfg['output']=str(root/'bad');config.write_text(json.dumps(cfg))
            with self.assertRaisesRegex(ValueError,'checkpoint row counts'):prepare(config)


@unittest.skipUnless(os.environ.get('DEEPCLUST_LENGTH_FILTER'),'Set DEEPCLUST_LENGTH_FILTER to the compiled native filter')
class FastaLengthTests(unittest.TestCase):
    def test_length_policy_retains_x_and_keeps_exact_boundary(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);text='>x_allowed\nAxX*\n>boundary\n'+('X'*100000)+'\n>too_long\n'+('A'*100001)+'\n'
            command=[os.environ['DEEPCLUST_LENGTH_FILTER'],'100000',str(p/'qc.json'),str(p/'excluded.gz')]
            result=subprocess.run(command,input=text,text=True,capture_output=True,check=True)
            self.assertEqual(result.stdout,'>x_allowed\nAxX*\n>boundary\n'+('X'*100000)+'\n')
            qc=json.loads((p/'qc.json').read_text());self.assertEqual((qc['input_records'],qc['excluded_records']),(3,1))
            self.assertNotIn('records_with_x',qc)
            self.assertEqual(gzip.open(p/'excluded.gz','rt').read().splitlines(),[
                'oid\taccession\toriginal_length\treason','2\ttoo_long\t100001\tlength_exceeds_limit'])

if __name__=='__main__':unittest.main()
