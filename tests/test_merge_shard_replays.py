from collections import Counter
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'deepclust'))
from merge_shard_replays import require_preserved


class PreserveRowsTest(unittest.TestCase):
    def test_additions_preserve_original_multiplicity(self):
        old = Counter([b'original\n', b'original\n'])
        require_preserved(old, Counter([b'original\n', b'original\n', b'new\n']))
        with self.assertRaises(ValueError):
            require_preserved(old, Counter([b'original\n', b'new\n']))

    def test_changed_score_is_not_preservation(self):
        with self.assertRaises(ValueError):
            require_preserved(Counter([b'id\t105\n']), Counter([b'id\t104\n']))


if __name__ == '__main__':
    unittest.main()
