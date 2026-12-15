"""Stream a run, retrieve complete hits and require a fresh source for each search."""
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import scripts.deepclust.providers.logan.merc_logan_tblastn as prototype
import json


@unittest.skipUnless(all(shutil.which(x) for x in ['curl','zstd','tblastn']), 'BLAST and zstd required')
class MercLoganTest(unittest.TestCase):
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


    def test_full_contig_then_source_required_for_a_new_search(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);rng=random.Random(19)
            codons=dict(zip('ACDEFGHIKLMNPQRSTVWY',['GCT','TGT','GAT','GAA','TTT','GGT','CAT','ATT','AAA','CTG','ATG','AAT','CCT','CAA','CGT','TCT','ACT','GTT','TGG','TAT']))
            sequence='M'+''.join(rng.choice(list(codons)) for _ in range(89))
            dna='ATGCTAGCTAGCTAGCTAGCTAGCTAGCTA'+''.join(codons[a] for a in sequence)+'TAACCGGTTACCGGTT'
            original=root/'original.fa';original.write_text('>ERR00001_7\n'+dna+'\n')
            run_dir=root/'ERR00001';run_dir.mkdir()
            compressed=run_dir/'ERR00001.contigs.fa.zst'
            subprocess.run(['zstd','-q',str(original),'-o',str(compressed)],check=True)
            proteins=root/'proteins.tsv';proteins.write_text('protein_id\tsequence\nMERC_ERR00001_11\t'+sequence+'\n')
            sources=root/'sources.json'
            sources.write_text(json.dumps({'merc_logan_tblastn.py':{'LOGAN_CONTIGS_BASE':root.as_uri()}}))
            args=SimpleNamespace(proteins_tsv=proteins,protein_id='MERC_ERR00001_11',
                curl=shutil.which('curl'),zstd=shutil.which('zstd'),tblastn=shutil.which('tblastn'),
                retries=0,download_timeout=10,output=root/'first',resume=False,evalue=1e-5,seg='yes',threads=1,max_target_seqs=10000)
            with patch.object(sys, 'argv', [__file__, '--sources-file', str(sources)]):
                first=prototype.search(args)
                self.assertTrue(first['full_length_exact_protein_match'])
                self.assertEqual(first['pipeline_exit_codes'], {'curl':0,'zstd':0,'tblastn':0})
                self.assertEqual(next(prototype.fasta_records(args.output/'best_contig.fna'))[1],dna)
                self.assertIsNone(first['database'])
                self.assertTrue(compressed.exists())
                compressed.unlink()
                args.output=root/'second'
                with self.assertRaisesRegex(RuntimeError, 'streaming pipeline failed'):
                    prototype.search(args)
                self.assertFalse((args.output/'summary.json').exists())


if __name__=='__main__':unittest.main()
