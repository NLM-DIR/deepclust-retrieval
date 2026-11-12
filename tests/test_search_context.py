from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'deepclust'))
from summarize_search_context import compare_rows, verify_command


class ContextComparisonTest(unittest.TestCase):
    def test_unintended_parameter_change_is_rejected(self):
        original = ['diamond', '--out', 'old', '--tmpdir', 'oldtmp', '--evalue', '0.01']
        replay = ['diamond', '--out', 'new', '--tmpdir', 'newtmp', '--evalue', '0.01', '--no-ranking']
        verify_command(original, replay, ['--no-ranking'])
        replay[6] = '0.1'
        with self.assertRaises(ValueError):
            verify_command(original, replay, ['--no-ranking'])

    def test_recovery_requires_exact_fields_not_accession_alone(self):
        columns = ['sseqid', 'evalue', 'bitscore']
        original = [dict(sseqid='known', evalue='0.001', bitscore='60')]
        expected = {'missed': dict(sseqid='missed', evalue='2e-18', bitscore='105')}
        replay = original + [dict(sseqid='missed', evalue='0.009', bitscore='52')]
        result = compare_rows(original, replay, expected, columns)
        self.assertEqual(result['original_rows_not_preserved'], 0)
        self.assertTrue(result['proteins'][0]['recovered'])
        self.assertFalse(result['proteins'][0]['identical_all_original_fields'])
        replay.append(expected['missed'])
        result = compare_rows(original, replay, expected, columns)
        self.assertTrue(result['proteins'][0]['identical_all_original_fields'])

    def test_lost_original_alignment_is_reported(self):
        columns = ['sseqid', 'evalue', 'bitscore']
        original = [dict(sseqid='known', evalue='0.001', bitscore='60')]
        result = compare_rows(original, [], {}, columns)
        self.assertEqual(result['original_rows_not_preserved'], 1)


if __name__ == '__main__':
    unittest.main()
