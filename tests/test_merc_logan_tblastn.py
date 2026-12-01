"""One-protein LOGAN matching and reuse of BLAST DB without assembly files."""
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch, MagicMock

import scripts.deepclust.providers.logan.merc_logan_tblastn as prototype
from blast_fixture import install_taxonomy_fixture


@unittest.skipUnless(all(shutil.which(x) for x in ['zstd','makeblastdb','blastdbcmd','blastdbcheck','tblastn']), 'BLAST and zstd required')
class MercLoganTest(unittest.TestCase):
    def setUp(self):
        # blastdbcheck's MetaData test always queries human taxon 9606,
        # even without -must_have_taxids. Keep this fixture self-contained.
        # Format: NCBI seqdbtax.cpp, CTaxDBFileInfo / CSeqDBTaxInfo.
        install_taxonomy_fixture(self)


    def test_explicit_run_for_original_protein_identifier(self):
        with tempfile.TemporaryDirectory() as temp:
            table=Path(temp)/'proteins.tsv'
            protein='AGNOSTOS_HMP_SRS1-7_+_1_9_orf-1|-'
            table.write_text('protein_id\tsequence\n'+protein+'\tMKK\nMERC_ERR00001_1\tMKK\n')
            row,run,sequence=prototype.select_protein(table,protein,'SRR123')
            self.assertEqual((row['protein_id'],run,sequence),(protein,'SRR123','MKK'))
            with self.assertRaisesRegex(ValueError,'Supply --sra-accession'):prototype.select_protein(table,protein)
            with self.assertRaisesRegex(ValueError,'must be an SRR'):prototype.select_protein(table,protein,'SRS1')
            with self.assertRaisesRegex(ValueError,'conflicts'):prototype.select_protein(table,'MERC_ERR00001_1','SRR123')


    def test_full_contig_then_database_only_reuse_without_network(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);rng=random.Random(19)
            codons=dict(zip('ACDEFGHIKLMNPQRSTVWY',['GCT','TGT','GAT','GAA','TTT','GGT','CAT','ATT','AAA','CTG','ATG','AAT','CCT','CAA','CGT','TCT','ACT','GTT','TGG','TAT']))
            sequence='M'+''.join(rng.choice(list(codons)) for _ in range(89))
            dna='ATGCTAGCTAGCTAGCTAGCTAGCTAGCTA'+''.join(codons[a] for a in sequence)+'TAACCGGTTACCGGTT'
            original=root/'original.fa';original.write_text('>ERR00001_7\n'+dna+'\n')
            compressed=root/'original.fa.zst'
            subprocess.run(['zstd','-q',str(original),'-o',str(compressed)],check=True)
            proteins=root/'proteins.tsv';proteins.write_text('protein_id\tsequence\nMERC_ERR00001_11\t'+sequence+'\n')
            args=SimpleNamespace(proteins_tsv=proteins,protein_id='MERC_ERR00001_11',cache=root/'cache',
                existing_contigs=compressed,output=root/'first',resume=False,verify_cache=True,evalue=1e-5,seg='yes',threads=1,max_target_seqs=10000)
            with patch('requests.head',side_effect=AssertionError('Unnecessary network request')):
                first=prototype.search(args)
            self.assertTrue(first['full_length_exact_protein_match'])
            self.assertEqual(first['matching_contigs'],1)
            self.assertEqual(next(prototype.fasta_records(args.output/'best_contig.fna'))[1],dna)
            self.assertFalse(first['database_reused'])
            self.assertTrue(compressed.exists(),'Never delete externally supplied data')
            self.assertFalse(list(args.cache.rglob('*.zst')))
            self.assertFalse(list(args.cache.rglob('*.fa')))
            args.existing_contigs=None;args.output=root/'second'
            with patch('requests.head',side_effect=AssertionError('Cached run must not redownload')):
                second=prototype.search(args)
            self.assertTrue(second['database_reused'])
            self.assertEqual(second['best_hit']['sseqid'],'ERR00001_7')
            proteins.write_text('protein_id\tsequence\nSRC_ERR00001_22\t'+sequence+'\n')
            args.protein_id='SRC_ERR00001_22';args.output=root/'src'
            with patch('requests.head',side_effect=AssertionError('Same-run SRC search must reuse the database')):
                third=prototype.search(args)
            self.assertTrue(third['database_reused'])
            self.assertEqual(third['protein_catalogue'],'SRC')
            self.assertTrue(third['full_length_exact_protein_match'])


if __name__=='__main__':unittest.main()
