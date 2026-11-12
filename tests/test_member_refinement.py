from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
import refine_expanded_hits as m


class RefinementTest(unittest.TestCase):
    def test_both_directions_and_candidate_vs_search_loss(self):
        full={'AAA','BBB','CCC'};candidates={'AAA','BBB','DDD'};filtered={'AAA','DDD'}
        r=m.compare_sequences(full,filtered,candidates)
        self.assertEqual(r['common_sequences'],1)
        self.assertEqual(r['full_only_sequences'],2)
        self.assertEqual(r['filtered_only_sequences'],1)
        self.assertEqual(r['full_only_outside_expanded_candidates'],1)
        self.assertEqual(r['full_only_inside_expanded_candidates'],1)
        self.assertFalse(r['identical_sequence_sets'])

    def test_literal_sequence_equality_preserves_stops(self):
        r=m.compare_sequences({'MAAA','MAAA*'},{'MAAA'},{'MAAA'})
        self.assertEqual(r['full_unique_sequences'],2)
        self.assertEqual(r['full_only_sequences'],1)
        self.assertTrue(m.compare_sequences({'MAAA'},{'MAAA'},{'MAAA'})['identical_sequence_sets'])


if __name__=='__main__':unittest.main()
