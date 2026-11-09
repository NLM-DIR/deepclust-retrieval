import bz2
import contextlib
import hashlib
import io
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts/deepclust'))
from assembly_tblastn import run
from blast_fixture import install_taxonomy_fixture


@unittest.skipUnless(all(shutil.which(x) for x in ['bzip2', 'makeblastdb', 'blastdbcheck', 'blastdbcmd', 'tblastn']),
                     'BLAST fixture executables unavailable')
class AssemblySearchTests(unittest.TestCase):
    def setUp(self):
        install_taxonomy_fixture(self)

    def test_full_record_extraction_cleanup_and_database_reuse(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            protein = 'MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFPQGHLQKLVGVP'
            codons = dict(zip('ACDEFGHIKLMNPQRSTVWY',
                             'GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT'.split()))
            dna = 'GCT' * 30 + ''.join(codons[aa] for aa in protein) + 'TAA' + 'GCT' * 30
            source = root / 'assembly.bz2'; source.write_bytes(bz2.compress(f'>scaffold\n{dna}\n'.encode()))
            proteins = root / 'proteins.tsv'; proteins.write_text('protein_id\tsequence\noriginal|id\t' + protein + '*\n')
            config = dict(database_cache=str(root / 'cache'), output=str(root / 'out'), source_bzip2=str(source),
                          source_url='https://fixture/assembly', source_bytes=source.stat().st_size,
                          source_md5=hashlib.md5(source.read_bytes()).hexdigest(), assembly_label='fixture',
                          remove_source_after_validation=True, proteins_tsv=str(proteins), protein_ids=['original|id'],
                          remove_one_terminal_stop=True,
                          executables={x: shutil.which(x) for x in ['bzip2', 'makeblastdb', 'blastdbcheck', 'blastdbcmd', 'tblastn']},
                          tblastn_parameters=dict(evalue='1e-5', seg='no', db_gencode=1, num_threads=1, max_target_seqs=10))
            with contextlib.redirect_stdout(io.StringIO()): run(config)
            self.assertFalse(source.exists())
            saved = root / 'out/full_matching_contigs.fna'
            self.assertEqual(''.join(saved.read_text().splitlines()[1:]), dna)
            self.assertEqual(json.loads((root / 'out/complete.json').read_text())['proteins_with_candidates'], 1)
            self.assertIn('original|id', (root / 'out/alignments.tsv').read_text())
            config['output'] = str(root / 'reuse')
            with contextlib.redirect_stdout(io.StringIO()): run(config)
            self.assertEqual((root / 'reuse/full_matching_contigs.fna').read_text(), saved.read_text())
            self.assertFalse(list((root / 'cache').rglob('*.fna')))


if __name__ == '__main__':
    unittest.main()
