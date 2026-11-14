"""Check split-stream handling and compatibility with existing reference encodings."""
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'scripts/deepclust/hashing/LOGAN.hash_centroids.py'


class CentroidHashesTest(unittest.TestCase):
    def test_compressed_sort_spill(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = b''.join(f'>p{i}\nACDEFG{i:08x}\n'.encode() for i in range(40000))
            source = root / 'input.zst'
            source.write_bytes(subprocess.run(['zstd', '-q', '-c'], input=fasta, capture_output=True, check=True).stdout)
            subprocess.run([sys.executable, str(SCRIPT), '--input', str(source), '--output-dir', str(root / 'out'),
                            '--scratch-dir', str(root / 'scratch'), '--alphabet', '20', '--threads', '2',
                            '--sort-memory', '1M', '--compress-sort-temp'], check=True, capture_output=True)
            with gzip.open(root / 'out/centroids.A20.sha256.sorted.gz', 'rt') as handle:
                hashes = handle.read().splitlines()
            expected = sorted(hashlib.sha256(f'ACDEFG{i:08X}'.encode()).hexdigest() for i in range(40000))
            self.assertEqual(hashes, expected)
            self.assertEqual(list((root / 'scratch').iterdir()), [])

    def test_split_zstd_and_all_alphabets(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = b'>one\r\nacdi\r\nkv*\r\n>duplicate\nACDIKV\n>unknowns\nbzjoux**\n>collision\nACEIKV\n'
            compressed = subprocess.run(['zstd', '-q', '-c'], input=fasta, capture_output=True, check=True).stdout
            parts = [root / f'input.zst.{n:02}' for n in range(2)]
            cut = len(compressed) // 2
            parts[0].write_bytes(compressed[:cut]); parts[1].write_bytes(compressed[cut:])
            command = [sys.executable, str(SCRIPT), '--input', *map(str, parts), '--output-dir', str(root / 'out'),
                       '--scratch-dir', str(root / 'scratch'), '--threads', '2', '--sort-memory', '1M']
            subprocess.run(command, check=True, capture_output=True)
            # Independent expected encodings include lowercase, multiline, one terminal
            # stop only, ambiguous residues, and reduction-induced duplicates.
            encoded = {
                20: ['ACDIKV', 'ACDIKV', 'BZJOUX*', 'ACEIKV'],
                15: ['ACBIKI', 'ACBIKI', 'BEIXXXX', 'ACEIKI'],
                10: ['ACBIKI', 'ACBIKI', 'BBIXXXX', 'ACBIKI'],
            }
            for alphabet, sequences in encoded.items():
                output = root / 'out' / f'centroids.A{alphabet}.sha256.sorted.gz'
                expected = sorted({hashlib.sha256(s.encode()).hexdigest() for s in sequences})
                with gzip.open(output, 'rt') as handle:
                    self.assertEqual(handle.read().splitlines(), expected)
                receipt = json.loads(output.with_suffix('.json').read_text())
                self.assertEqual(receipt['sequences'], 4)
                self.assertEqual(receipt['unique_hashes'], len(expected))
                self.assertEqual(receipt['status'], 'complete')
            before = (root / 'out/centroids.A10.sha256.sorted.gz').read_bytes()
            self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)
            self.assertEqual((root / 'out/centroids.A10.sha256.sorted.gz').read_bytes(), before)
            self.assertEqual(list((root / 'scratch').iterdir()), [])

    def test_truncated_stream_does_not_publish(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            compressed = subprocess.run(['zstd', '-q', '-c'], input=b'>one\nACDEFGH\n', capture_output=True, check=True).stdout
            source = root / 'input.zst'; source.write_bytes(compressed[:-3])
            result = subprocess.run([sys.executable, str(SCRIPT), '--input', str(source), '--output-dir', str(root / 'out'),
                                     '--scratch-dir', str(root / 'scratch'), '--alphabet', '20', '--sort-memory', '1M'], capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse((root / 'out/centroids.A20.sha256.sorted.gz').exists())
            self.assertEqual(list((root / 'scratch').iterdir()), [])


if __name__ == '__main__':
    unittest.main()
