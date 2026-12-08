import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from scripts.deepclust.hmm.resume_hmmscan import table_snapshot, ensure_stopped, parse_accounting, timeout_record, recover_timeouts, resume


class CheckpointTests(unittest.TestCase):
    def test_worker_refuses_excluded_task_before_reading_or_writing_files(self):
        with self.assertRaisesRegex(ValueError,'explicitly excluded'):
            resume({'excluded_tasks':[12]},12)

    def test_partial_line_is_not_a_checkpoint_and_group_start_is_retained(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'hits'
            line=lambda q: ('m - '+q+' - '+'1 '*14+'description\n').encode()
            data=b'# header\n'+line('first')+line('second')+line('second')+line('third')[:20]
            p.write_bytes(data);r=table_snapshot(p,18,2)
            self.assertEqual(r['order'],['first','second'])
            self.assertEqual(r['starts']['second'],len(b'# header\n'+line('first')))
            self.assertEqual(p.read_bytes(),data)

    def test_noncontiguous_queries_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'hits';p.write_text('m - a - '+'1 '*14+'\n'+'m - b - '+'1 '*14+'\n'+'m - a - '+'1 '*14+'\n')
            with self.assertRaisesRegex(ValueError,'Noncontiguous'):table_snapshot(p,18,2)


    def test_only_wallclock_limit_exits_qualify(self):
        record=parse_accounting('======\njobnumber 123\ntaskid 7\npe_taskid NONE\n'
                                'deleted_by NONE\nexit_status 137\nru_wallclock 86401.5\n')[7]
        cfg=dict(source_job_id='123',timeout_exit_statuses=[137,143],source_runtime_seconds=86400,
                 timeout_tolerance_seconds=120)
        self.assertTrue(timeout_record(record,cfg))
        for change in [dict(deleted_by='user'),dict(exit_status='0'),dict(ru_wallclock='120'),dict(jobnumber='456')]:
            self.assertFalse(timeout_record(record|change,cfg))


if __name__=='__main__':unittest.main()
