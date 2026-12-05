"""Internal NR retrieval must preserve historical links and exact full records."""
from pathlib import Path
import gc
import sys,tempfile,unittest,json
from types import SimpleNamespace
from unittest.mock import patch
from scripts.deepclust.providers.ncbi.nr_internal_id import parse_full_record,cached_record

class InternalIDTests(unittest.TestCase):
    def test_full_record_must_match_accession_version_and_length(self):
        self.assertEqual(parse_full_record('>NZ_AB123456.1 original full contig\nACGTACGTACGT\n','NZ_AB123456.1',12)[1],'ACGTACGTACGT')
        for accession,length in [('NZ_AB123456.2',12),('NZ_AB123456.1',8)]:
            with self.assertRaises(ValueError):parse_full_record('>NZ_AB123456.1\nACGTACGTACGT\n',accession,length)
        with self.assertRaises(ValueError):parse_full_record('>NZ_AB123456.1\nACGT\n>other\nACGT\n','NZ_AB123456.1',4)


class InternalPublicFallbackTests(unittest.TestCase):
    def args(self,root):
        return SimpleNamespace(cache=root,public_cache=root/'public',fetcher=Path('/fixture/fetcher'),
            fetcher_config=Path('/fixture/config'),server='fixture',fetch_timeout=10, glink_url='https://example.test/api/links')

    def row(self,accession='NZ_AB123456.1'):
        return dict(nucleotide_accession=accession,nucleotide_length=12,protein_gi='100',nucleotide_gi='200')

    def public_mapping(self):
        return dict(nucleotide_accession='NZ_AB123456.1',evidence='NCBI_single_accession_IPG_group',ipg_url='https://example.test/ipg')


    def test_existing_run_record_is_adopted_without_any_network_fetch(self):
        import hashlib
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);args=self.args(root/'cache');original=root/'previous.fna'
            original.write_text('>NZ_AB123456.1 original full contig\nACGTACGTACGT\n')
            args.existing_records={'NZ_AB123456.1':dict(path=str(original),sha256=hashlib.sha256(b'ACGTACGTACGT').hexdigest(),metadata={'source_url':'https://example.test/original','evidence':'official'})}
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',side_effect=AssertionError('Unnecessary internal fetch')),patch('scripts.deepclust.providers.ncbi.nr_internal_id.nucleotide_accession',side_effect=AssertionError('Unnecessary public fetch')):
                record=cached_record(args,self.row())
            self.assertEqual(record['retrieval_method'],'existing_verified_run_record')
            self.assertTrue(record['retrieval_from_cache'])
            self.assertEqual(record['sequence'],'ACGTACGTACGT')


if __name__=='__main__':unittest.main()
