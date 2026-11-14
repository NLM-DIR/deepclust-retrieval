import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from resume_hmmscan import table_snapshot, ensure_stopped, parse_accounting, timeout_record, recover_timeouts, resume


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

    def test_live_task_cannot_be_restarted(self):
        with patch('resume_hmmscan.subprocess.check_output',return_value='123 0 scan user r 11/14/2026 10:00:00 queue 8 7\n'):
            with self.assertRaisesRegex(RuntimeError,'still exists'):ensure_stopped('qstat',['123'],7)
            ensure_stopped('qstat',['123'],8)
            with self.assertRaisesRegex(RuntimeError,'still exists'):ensure_stopped('qstat',['123'],None)
        with patch('resume_hmmscan.subprocess.check_output',side_effect=RuntimeError('scheduler down')):
            with self.assertRaisesRegex(RuntimeError,'scheduler down'):ensure_stopped('qstat',['123'],7)

    def test_only_wallclock_limit_exits_qualify(self):
        record=parse_accounting('======\njobnumber 123\ntaskid 7\npe_taskid NONE\n'
                                'deleted_by NONE\nexit_status 137\nru_wallclock 86401.5\n')[7]
        cfg=dict(source_job_id='123',timeout_exit_statuses=[137,143],source_runtime_seconds=86400,
                 timeout_tolerance_seconds=120)
        self.assertTrue(timeout_record(record,cfg))
        for change in [dict(deleted_by='user'),dict(exit_status='0'),dict(ru_wallclock='120'),dict(jobnumber='456')]:
            self.assertFalse(timeout_record(record|change,cfg))

    def test_controller_skips_complete_and_non_timeout_tasks_and_holds_before_release(self):
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);run=root/'run';run.mkdir()
            (run/'manifest.json').write_text(json.dumps(dict(volumes=[{}, {}, {}])))
            (run/'shard_001.complete.json').write_text('{}')
            accounting='======\njobnumber 123\ntaskid 2\npe_taskid NONE\ndeleted_by NONE\nexit_status 137\nru_wallclock 86401\n'
            accounting+='======\njobnumber 123\ntaskid 3\npe_taskid NONE\ndeleted_by NONE\nexit_status 1\nru_wallclock 20\n'
            cfg=dict(run=str(run),checkpoint_root=str(root/'checkpoints'),qstat='qstat',source_job_id='123',
                     qacct='qacct',qsub='qsub',qhold='qhold',qalter='qalter',qrls='qrls',merge_job_id='124',
                     accounting_attempts=1,accounting_timeout_seconds=60,accounting_retry_seconds=1,
                     source_runtime_seconds=86400,timeout_tolerance_seconds=120,timeout_exit_statuses=[137,143],
                     python='python',scheduler=dict(project='p',queue='q',job_name='retry',parallel_environment='pe',
                                                    slots=8,worker_resources='h_rt=168:00:00'))
            calls=[]
            def execute(command,**kwargs):
                calls.append(command)
                return subprocess.CompletedProcess(command,0,accounting if command[0]=='qacct' else '', '')
            def submit(command,**kwargs):
                calls.append(command);self.assertIn('-h',command);return '789\n'
            with patch('resume_hmmscan.ensure_stopped'),patch('resume_hmmscan.checkpoint'), \
                 patch('resume_hmmscan.subprocess.run',side_effect=execute), \
                 patch('resume_hmmscan.subprocess.check_output',side_effect=submit),patch.dict('os.environ',{'JOB_ID':'456'}):
                result=recover_timeouts(cfg,root/'config.json')
            self.assertEqual(result['selected_tasks'],[2])
            self.assertEqual([x['task'] for x in result['unresolved']],[3])
            names=[c[0] for c in calls]
            self.assertNotIn('qdel',names)
            self.assertNotIn('qalter',names)
            self.assertLess(names.index('qhold'),names.index('qrls'))
            self.assertIn(['qhold','124'],calls)
            # With no ambiguous failures a new merger is submitted held, with
            # dependencies fixed at creation rather than forbidden qalter.
            (run/'shard_003.complete.json').write_text('{}')
            cfg['checkpoint_root']=str(root/'second_attempt')
            cfg['scheduler'].update(merge_job_name='merge',merge_resources='h_rt=00:30:00')
            calls.clear()
            def submit_success(command,**kwargs):
                calls.append(command);self.assertIn('-h',command)
                return str(788+sum(c[0]=='qsub' for c in calls))+'\n'
            with patch('resume_hmmscan.ensure_stopped'),patch('resume_hmmscan.checkpoint'), \
                 patch('resume_hmmscan.subprocess.run',side_effect=execute), \
                 patch('resume_hmmscan.subprocess.check_output',side_effect=submit_success),patch.dict('os.environ',{'JOB_ID':'456'}):
                result=recover_timeouts(cfg,root/'config.json')
            self.assertEqual(result['continuation_merge_job']['job_id'],'790')
            self.assertIn('456,789',result['continuation_merge_job']['command'])
            self.assertEqual([c for c in calls if c[0]=='qrls'],[['qrls','789'],['qrls','790']])
            # An explicitly excluded timeout must never be checkpointed or submitted.
            cfg['excluded_tasks']=[2]
            cfg['checkpoint_root']=str(root/'excluded_attempt')
            calls.clear()
            with patch('resume_hmmscan.ensure_stopped'),patch('resume_hmmscan.checkpoint',side_effect=AssertionError('Excluded task checkpointed')), \
                 patch('resume_hmmscan.subprocess.run',side_effect=execute), \
                 patch('resume_hmmscan.subprocess.check_output',side_effect=AssertionError('Excluded task or incomplete merge submitted')):
                result=recover_timeouts(cfg,root/'config.json')
            self.assertEqual(result['selected_tasks'],[])
            self.assertEqual(result['excluded_tasks'],[2])
            self.assertEqual([row['task'] for row in result['unresolved']],[2])
            self.assertNotIn('qacct',[c[0] for c in calls])
            self.assertNotIn('qrls',[c[0] for c in calls])
            self.assertIn(['qhold','124'],calls)


if __name__=='__main__':unittest.main()
