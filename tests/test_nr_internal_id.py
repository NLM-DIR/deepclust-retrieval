"""Internal NR retrieval must preserve historical links and exact full records."""
from pathlib import Path
import gc
import sys,tempfile,unittest,json,sqlite3
from types import SimpleNamespace
from unittest.mock import patch
from scripts.deepclust.providers.ncbi.nr_internal_id import parse_full_record,fetch_record,run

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


    def test_existing_record_is_ignored_and_sequence_fetched_directly(self):
        import hashlib
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);args=self.args(root/'cache');original=root/'previous.fna'
            original.write_text('>NZ_AB123456.1 original full contig\nACGTACGTACGT\n')
            args.existing_records={'NZ_AB123456.1':dict(path=str(original),sha256=hashlib.sha256(b'ACGTACGTACGT').hexdigest(),metadata={'source_url':'https://example.test/original','evidence':'official'})}
            response=SimpleNamespace(returncode=0,stdout='>NZ_AB123456.1 original full contig\nACGTACGTACGT\n')
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',return_value=response) as fetch,patch('scripts.deepclust.providers.ncbi.nr_internal_id.nucleotide_accession',side_effect=AssertionError('Unnecessary public fetch')):
                record=fetch_record(args,self.row())
            self.assertEqual(fetch.call_count,1)
            self.assertEqual(record['retrieval_method'],'internal_idfetch')
            self.assertFalse(record['retrieval_from_cache'])
            self.assertEqual(record['sequence'],'ACGTACGTACGT')
            self.assertFalse((root/'cache'/'nucleotides').exists())

    def test_batch_export_writes_shared_contig_once_without_sequence_cache(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);accessions=root/'ids.txt'
            accessions.write_text('WP_000000001.1\nWP_000000002.1\n')
            db=sqlite3.connect(':memory:')
            db.execute('create table tasks(protein text, expected text)')
            db.executemany('insert into tasks values (?,?)', [('WP_000000001.1','AAA'),('WP_000000002.1','AAA')])
            runner=SimpleNamespace(db=db,seed=lambda:None)
            args=SimpleNamespace(output=root/'output',root=root/'run',accessions=accessions,
                public_cache=root/'public',workers=2,update_run=False,accessions_only=True)
            public=dict(status='found',rows=[],reason='',errors=[],complete=True)
            record=dict(nucleotide_id='NC_123456.1',header='NC_123456.1 full',sequence='ACGT',retrieval_method='internal_idfetch')
            def resolved(args,accession,*unused):
                return dict(protein_accession=accession,status='downloaded',reason='',records=[dict(record)],
                    mapping_method='ID_GLink_ID',mapping_attempts=[],mapping_complete=True,mapping_order=[])
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.Runner',return_value=runner), \
                 patch('scripts.deepclust.providers.ncbi.nr_internal_id.public_mapping_result',return_value=public), \
                 patch('scripts.deepclust.providers.ncbi.nr_internal_id.internal_links',return_value=({'WP_000000001.1':[],'WP_000000002.1':[]},{},[])), \
                 patch('scripts.deepclust.providers.ncbi.nr_internal_id.resolve_protein',side_effect=resolved):
                run(args)
            text=(args.output/'recovered_full_contigs.fna').read_text()
            self.assertEqual(text,'>NC_123456.1 full\nACGT\n')
            self.assertFalse((root/'nucleotides').exists())
            db.close()


if __name__=='__main__':unittest.main()
