import importlib.util
from pathlib import Path
import sys
import unittest

root=Path(__file__).resolve().parents[1]/'scripts/deepclust'
sys.path.insert(0,str(root))
import scripts.deepclust.search.evaluate_representative_search as m
class EvaluationTest(unittest.TestCase):
    def test_threshold_failure_is_separate_from_seed_miss(self):
        self.assertEqual(m.diagnosis(None,{'evalue':'0.1'},0.01),'exhaustive_representative_fails_original_cutoff')
        self.assertEqual(m.diagnosis(None,{'evalue':'1e-8'},0.01),'exhaustive_passes_but_seeded_replay_misses')
        self.assertEqual(m.diagnosis({'evalue':'0.001'},{'evalue':'1e-8'},0.01),'subset_seeded_replay_passes_original_cutoff')
        self.assertEqual(m.diagnosis(None,None,0.01),'no_exhaustive_alignment_reported')

    def test_confidence_curve_keeps_expansion_fixed_and_counts_subjects(self):
        hits=[{'sseqid':'a','evalue':'1e-30'},{'sseqid':'b','evalue':'1e-8'}, {'sseqid':'c','evalue':'0.001'}]
        curve=m.coverage_curve(hits,{'a','c'},[1e-40,1e-20,1e-5,0.01])
        self.assertIsNone(curve[0]['coverage_percent'])
        self.assertEqual([x['direct_hits'] for x in curve],[0,1,2,3])
        self.assertEqual([x['missed'] for x in curve],[0,0,1,1])

    def test_relaxation_does_not_invent_seeded_recovery(self):
        rows=[dict(exhaustive_representative_space_evalue='2',seeded_permissive_evalue='',missed_direct_members=5),
              dict(exhaustive_representative_space_evalue='10',seeded_permissive_evalue='20',missed_direct_members=3)]
        result=m.relaxation_projection(rows,0.01)
        self.assertEqual(result['required_maximum_reported_exhaustive_evalue'],10)
        self.assertEqual(result['representatives_without_permissive_seeded_hit'],1)
        self.assertEqual(result['missing_members_without_permissive_seeded_representative'],5)
        self.assertEqual(result['curve'][-1]['seeded_missing_members_covered'],3)


if __name__=='__main__':unittest.main()
