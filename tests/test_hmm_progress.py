from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'/'deepclust'))
from report_hmm_progress import comparison, hit_snapshot, choose_tables, task_matches


class ProgressTests(unittest.TestCase):
    def test_delta_completion_and_checkpoint_rewind_are_explicit(self):
        old=dict(captured='2026-01-01T00:00:00+00:00',records_passed_lower_bound=130,
                 percent_lower_bound=65,hit_rows=10,unique_proteins=8,completed_shards=0,running_shards=2,
                 shards=[dict(shard=1,complete=False,last_hit='a',records_passed_lower_bound=90,percent_lower_bound=90),
                         dict(shard=2,complete=False,last_hit='b',records_passed_lower_bound=40,percent_lower_bound=40)])
        new=dict(captured='2026-01-01T00:01:00+00:00',records_passed_lower_bound=135,
                 percent_lower_bound=67.5,hit_rows=11,unique_proteins=9,completed_shards=1,running_shards=1,
                 shards=[dict(shard=1,complete=True,last_hit='a',records_passed_lower_bound=100,percent_lower_bound=100),
                         dict(shard=2,complete=False,last_hit='earlier',records_passed_lower_bound=35,percent_lower_bound=35)])
        result=comparison(old,new)
        self.assertEqual(result['deltas']['records_passed_lower_bound'],5)
        self.assertEqual(result['newly_completed'],[1]);self.assertEqual(result['rewound_shards'],[2])
        self.assertEqual(result['elapsed_seconds'],60)
        self.assertAlmostEqual(result['last_hit_position_rate_per_second'],5/60)

    def test_resume_counts_repaired_prefix_and_suffix_not_original(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);run=root/'run';run.mkdir();cp=root/'cp';attempt=cp/'shard_001';attempt.mkdir(parents=True)
            line=lambda accession:f'm - {accession} - '+'1 '*14+'description\n'
            (run/'shard_001.hits.partial').write_text(line('old')+line('boundary')+'broken')
            (attempt/'checkpoint.json').write_text('{}')
            (attempt/'prefix.hits.tbl').write_text(line('old'))
            (attempt/'suffix.hits.partial').write_text(line('boundary')+line('new')+line('new')+'torn')
            paths,kind=choose_tables(run,'shard_001',cp);count,ids,last,_=hit_snapshot(paths)
            self.assertEqual(kind,'continuation');self.assertEqual(count,4)
            self.assertEqual(ids,{'old','boundary','new'});self.assertEqual(last,['new','boundary','old'])
            (run/'shard_001.complete.json').write_text('{}')
            paths,kind=choose_tables(run,'shard_001',cp)
            self.assertEqual(kind,'complete');self.assertEqual(len(paths),1)

    def test_array_task_ranges(self):
        self.assertTrue(task_matches('1-9:2,12',7));self.assertFalse(task_matches('1-9:2,12',8))
        self.assertTrue(task_matches(None,8))


if __name__=='__main__':unittest.main()
