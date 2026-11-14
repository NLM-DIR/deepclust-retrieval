import importlib.util
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


spec = importlib.util.spec_from_file_location('duplicates', Path(__file__).resolve().parents[1] / 'scripts/deepclust/search/compare_hit_sequence_duplicates.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)


class DuplicateTest(unittest.TestCase):
    def test_statistics_are_not_proof_and_unrepresented_groups_stay_unrepresented(self):
        hits = [dict(qseqid='q', sseqid=a, bitscore='10', slen='4') for a in ('a','b','c','d','e','f')]
        hits.append(dict(qseqid='q', sseqid='g', bitscore='11', slen='4'))
        seqs = dict(a='MAAA', b='MAAA', c='MCCC', d='MDDD', e='MDDD', g='MAAA')
        groups, pairs, removed, explained, different = m.classify(hits, {'b'}, seqs)
        self.assertEqual(explained, {'a'})
        self.assertEqual(removed, {'a','e'})
        self.assertEqual(different, 1)
        self.assertEqual(pairs['a'][0], 'b')
        self.assertNotIn('f', pairs)  # Unretrieved sequence cannot be excluded.
        self.assertNotIn('g', pairs)  # Different-statistic pairs are outside this test.

    @unittest.skipUnless(shutil.which('makeblastdb'), 'BLAST tools unavailable')
    def test_decoder_matches_original_fasta_and_official_reader(self):
        sequences = {'a':'MABCDEFGHIKLMNPQRSTVWXYZU*OJ', 'b':'MABC*DEF*', 'c':'MAAA'}
        with tempfile.TemporaryDirectory() as td:
            root = Path(td); fasta = root/'input.faa'
            fasta.write_text(''.join('>'+a+'\n'+s+'\n' for a,s in sequences.items()))
            for version in (4,5):
                prefix = root/('db'+str(version))
                subprocess.run(['makeblastdb','-in',str(fasta),'-dbtype','prot','-blastdb_version',str(version),'-out',str(prefix)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
                v = m.Volume(prefix)
                try:
                    self.assertEqual({v.title(i):v.sequence(i) for i in range(v.count)}, sequences)
                    self.assertIsNone(v.find('absent'))
                    for a in sequences:
                        self.assertEqual(v.sequence(v.find(a)), sequences[a])
                finally:
                    v.close()
                official = subprocess.check_output(['blastdbcmd','-db',str(prefix),'-dbtype','prot','-entry','all','-outfmt','%t\t%s'])
                # This installed blastdbcmd emits encoded stops as byte 255.
                official = official.replace(b'\xff',b'*').decode('ascii')
                self.assertEqual(dict(line.split('\t') for line in official.splitlines()), sequences)


if __name__ == '__main__':
    unittest.main()
