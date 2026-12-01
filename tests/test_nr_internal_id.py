"""Internal NR retrieval must preserve historical links and exact full records."""
from pathlib import Path
import gc
import sys,tempfile,unittest,json
from types import SimpleNamespace
from unittest.mock import patch
from scripts.deepclust.providers.ncbi.nr_internal_id import make_query,parse_rows,parse_full_record,cached_record

class InternalIDTests(unittest.TestCase):
    def test_query_pins_version_and_preserves_all_relationship_states(self):
        sql=make_query(['WP_123456.2'])
        self.assertIn("p.OSLT='WP_123456' and pg.sequence_version=2",sql)
        self.assertNotIn('n.state=',sql)
        with self.assertRaises(ValueError):make_query(["WP_123456.1'; drop table X"])
        rows=parse_rows('WP_123456|2|100|200|NZ_AB123456|1|12|0|Nov 1 2026|SAMN1|\nWP_123456|2|100|201|NZ_AB123457|1|18|2|Nov 2 2026|SAMN1|\n')
        self.assertEqual([r['link_state'] for r in rows],[0,2])
        self.assertEqual(rows[0]['protein_accession'],'WP_123456.2')
        with self.assertRaises(ValueError):parse_rows('Msg 200, query failed')

    def test_full_record_must_match_accession_version_and_length(self):
        self.assertEqual(parse_full_record('>NZ_AB123456.1 original full contig\nACGTACGTACGT\n','NZ_AB123456.1',12)[1],'ACGTACGTACGT')
        for accession,length in [('NZ_AB123456.2',12),('NZ_AB123456.1',8)]:
            with self.assertRaises(ValueError):parse_full_record('>NZ_AB123456.1\nACGTACGTACGT\n',accession,length)
        with self.assertRaises(ValueError):parse_full_record('>NZ_AB123456.1\nACGT\n>other\nACGT\n','NZ_AB123456.1',4)


class InternalPublicFallbackTests(unittest.TestCase):
    def args(self,root):
        return SimpleNamespace(cache=root,public_cache=root/'public',fetcher=Path('/fixture/fetcher'),
            fetcher_config=Path('/fixture/config'),server='fixture',fetch_timeout=10)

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
