"""Metaclust identifier mapping must retain exact source and complete contigs."""
import csv
import hashlib
import gzip
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.metaclust.metaclust_genbank import parse_ipg, parse_protein_links, verify_patric_scaffold, ncbi_protein_references, resolve
from scripts.deepclust.providers.metaclust.metaclust_jgi import audit, parse_id, extract_file
from scripts.deepclust.providers.metaclust.metaclust_omrgc_contigs import parse_gene, run as run_omrgc
from scripts.deepclust.providers.metaclust.metaclust_omrgc_metadata import MD5 as OMRGC_MD5
from scripts.deepclust.common.nucleotide_common import direct_accessions, Unresolved, Runner


class MetaclustRetrievalTests(unittest.TestCase):
    def test_jgi_request_queue_and_status_are_job_local(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);job=root/'job';source=job/'metaclust';source.mkdir(parents=True)
            (source/'proteins.tsv').write_text('protein_id\tsequence\tpriority\n')
            cache=root/'cache';cache.mkdir()
            audit(SimpleNamespace(root=job,cache=cache,project_cache=root/'projects'))
            self.assertTrue((source/'jgi_queue/download_plan.json').is_file())
            self.assertTrue((source/'jgi_audit.complete.json').is_file())
            self.assertTrue((source/'jgi_status.json').is_file())
            self.assertFalse((cache/'jgi_queue').exists())
            self.assertFalse((cache/'jgi_status.json').exists())

    def test_patent_ipg_placeholders_and_additional_protein_sources(self):
        text='Protein\tNucleotide Accession\nPAT1\tN/A\nPAT2\tna\nPAT3\t-\nABC12345.1\tAB123456.1\n'
        self.assertEqual(set(parse_ipg(text)),{'ABC12345.1'})
        refs=[dict(database='USPTO',id='AAE43545',version=1),
              dict(database='PRF',id='1907330A'),
              dict(database='WBParaSite',id='old_gene',active=False)]
        self.assertEqual(set(ncbi_protein_references(refs)),{'AAE43545.1','1907330A'})
        self.assertEqual(len(refs),3)

    def test_complete_source_inventory_survives_missing_automatic_link(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);folder=root/'run/metaclust';folder.mkdir(parents=True)
            p='metaclust_all_UPI0000000001'
            (folder/'proteins.tsv').write_text('protein_id\tsequence\tpriority\n'+p+'\tMK\t1\n')
            refs=[dict(database='WBParaSite',id='old_gene',active=False),dict(database='EPO',id='AX123456')]
            class FakeClient:
                def __init__(self,*args):self.session=SimpleNamespace(close=lambda:None)
                def json(self,url):
                    return dict(results=refs) if '/databases/stream' in url else dict(uniParcId='UPI0000000001',sequence=dict(value='MK'))
                def text(self,url):raise AssertionError('Non-NCBI reference submitted to NCBI')
            with patch('scripts.deepclust.providers.metaclust.metaclust_genbank.Client',FakeClient):
                resolve(SimpleNamespace(root=root/'run',cache=root/'cache'))
            db=sqlite3.connect(folder/'state.sqlite');status,detail=db.execute('SELECT status,detail FROM tasks').fetchone();db.close()
            self.assertEqual(status,'needs_verified_source_mapping')
            self.assertEqual(json.loads(detail)['source_references'],refs)
            receipt=json.loads((root/'run/metaclust/uniparc_genbank_mapping.json').read_text())
            self.assertEqual(receipt['evidence'][p]['source_references'],refs)

    def test_omrgc_original_contig_and_full_table_checksum(self):
        for bad_checksum in [False,True]:
            with self.subTest(bad_checksum=bad_checksum),tempfile.TemporaryDirectory() as directory:
                root=Path(directory);cache=root/'cache';cache.mkdir();run=root/'run';out=run/'metaclust';out.mkdir(parents=True)
                protein='metaclust_all_OM-RGC.v1.000000001';gene='TARA_037_MES_0.1-0.22_scaffold11745_1_gene12232'
                parsed=parse_gene(gene);self.assertEqual(parsed['sample_id'],'TARA_037_MES_0.1-0.22')
                (out/'proteins.tsv').write_text('protein_id\tsequence\tpriority\n'+protein+'\tAA\t1\n')
                runner=Runner(SimpleNamespace(root=run,mapping=None,http_cache=cache),'metaclust');runner.seed();runner.db.close()
                db=sqlite3.connect(cache/'omrgc_v1.sqlite');db.execute('CREATE TABLE genes(catalogue_id TEXT,source_gene_id TEXT)');db.execute('INSERT INTO genes VALUES (?,?)',('OM-RGC.v1.000000001',gene));db.execute('CREATE TABLE receipt(payload TEXT)');db.execute('INSERT INTO receipt VALUES (?)',(json.dumps(dict(md5=OMRGC_MD5)),));db.commit();db.close()
                data=('ContigID\tSequence\n'+parsed['contig_id']+'\tACGTACGTACGT\n').encode();source=root/'source.tsv.gz';source.write_bytes(gzip.compress(data))
                checksum='0'*32 if bad_checksum else hashlib.md5(data).hexdigest()
                checks=checksum+'  '+parsed['sample_id']+'.assembly.tsv\n'
                args=SimpleNamespace(root=run,cache=cache,tara_cache=root/'unused',max_wait_hours=1)
                with patch('scripts.deepclust.providers.metaclust.metaclust_omrgc_contigs.Client.text',return_value=checks),patch('scripts.deepclust.providers.metaclust.metaclust_omrgc_contigs.fetch',return_value=source):
                    run_omrgc(args)
                db=sqlite3.connect(out/'state.sqlite');status=db.execute('SELECT status FROM tasks').fetchone()[0];db.close()
                if bad_checksum:self.assertNotEqual(status,'downloaded')
                else:
                    self.assertEqual(status,'downloaded');self.assertIn('ACGTACGTACGT',(out/'full_contigs.fna').read_text())

    def test_original_patric_gene_checksum_on_both_strands(self):
        feature=dict(aa_sequence_md5=hashlib.md5(b'MK').hexdigest(),start=4,end=12,
                     na_sequence_md5=hashlib.md5(b'ATGAAATAA').hexdigest(),strand='+')
        verify_patric_scaffold(feature,'GGGATGAAATAACCC','MK')
        feature['na_sequence_md5']=hashlib.md5(b'atgaaataa').hexdigest()
        verify_patric_scaffold(feature,'GGGATGAAATAACCC','MK')
        feature['strand']='-'
        verify_patric_scaffold(feature,'GGGTTATTTCATCCC','MK')
        with self.assertRaises(ValueError):verify_patric_scaffold(feature,'GGGTTATTTCTTCCC','MK')
        with self.assertRaises(ValueError):verify_patric_scaffold(feature,'GGGTTATTTCATCCC','MA')

    def test_accession_parser_never_sends_uniparc_or_project_id_to_nuccore(self):
        for identifier in ['metaclust_all_UPI0006994416',
                           'metaclust_all_APDOM4702015159_1054818.scaffolds.fasta_scaffold26121_1']:
            with patch('scripts.deepclust.common.nucleotide_common.nucleotide_accession',side_effect=AssertionError('Bad nuccore request')):
                with self.assertRaises(Unresolved):
                    direct_accessions(None,identifier,'AA')
        with patch('scripts.deepclust.common.nucleotide_common.nucleotide_accession',return_value={'ok':True}) as fetch:
            self.assertEqual(direct_accessions(None,'metaclust_all_ABMH01.1.fsa_nt_gi|175097477|gb|ABMH01190511.1|_1','AA'),[{'ok':True}])
            fetch.assert_called_once_with(None,'ABMH01190511.1')

    def test_genbank_protein_version_and_all_coded_by_records(self):
        text='''<GBSet><GBSeq><GBSeq_accession-version>ABC12345.2</GBSeq_accession-version><GBSeq_sequence>makk</GBSeq_sequence><GBSeq_feature-table><GBFeature><GBFeature_quals><GBQualifier><GBQualifier_name>coded_by</GBQualifier_name><GBQualifier_value>join(AB123456.1:1..30,AB123457.2:5..20)</GBQualifier_value></GBQualifier></GBFeature_quals></GBFeature></GBSeq_feature-table></GBSeq></GBSet>'''
        row=parse_protein_links(text)['ABC12345.2']
        self.assertEqual(row['sequence'],'MAKK')
        self.assertEqual(row['nucleotide_ids'],['AB123456.1','AB123457.2'])
        result=parse_ipg('Id\tProtein\tNucleotide Accession\tStart\tStop\n1\tWP_123456.1\tAB123456.1\t10\t20\n1\tWP_123456.1\tAB123457.2\t30\t40\n')
        self.assertEqual(set(result['WP_123456.1']),{'AB123456.1','AB123457.2'})
        with self.assertRaises(ValueError):parse_ipg('<html>not a table</html>')

    def test_legacy_jgi_portal_preserves_suffix_and_contig(self):
        row=parse_id('metaclust_all_L1105metagenome_2_1110790.scaffolds.fasta_scaffold00793_15')
        self.assertEqual(row,dict(portal='L1105metagenome_2',assembly_number='1110790',contig_id='scaffold00793',gene_number='15'))
        self.assertIsNone(parse_id('metaclust_all_UPI000704A325'))
        self.assertIsNone(parse_id('metaclust_all_../../bad_1.scaffolds.fasta_scaffold1_1'))

    def test_full_original_scaffold_and_blast_columns_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);out=root/'run/metaclust';out.mkdir(parents=True);cache=root/'cache';cache.mkdir()
            protein='metaclust_all_Portal_12.scaffolds.fasta_scaffold1_2'
            (out/'proteins.tsv').write_text('protein_id\tsequence\tpriority\n'+protein+'\tAA\t1\n')
            (out/'hits.tsv').write_text('qseqid\tmember_id\tmember_sequence\tbitscore\nq1\t'+protein+'\tAA\t55\n')
            fasta=root/'source.fna';fasta.write_text('>scaffold1 original full record\nACGTACGTACGTACGT\n')
            args=SimpleNamespace(root=root/'run',cache=cache)
            file=dict(project_key='Metaclust_JGI_Portal',file_id='fixture',md5=hashlib.md5(fasta.read_bytes()).hexdigest(),
                      proteins=[dict(protein_id=protein,contig_id='scaffold1')])
            with patch('requests.get',side_effect=AssertionError('Unexpected network request')):
                extract_file(args,file,fasta,'source-version')
            db=sqlite3.connect(out/'state.sqlite');status,records=db.execute('SELECT status,records FROM tasks').fetchone();db.close()
            self.assertEqual(status,'downloaded');self.assertEqual(json.loads(records)[0]['length'],16)
            self.assertIn('ACGTACGTACGTACGT',(out/'full_contigs.fna').read_text())
            with (out/'hits_with_nucleotides.tsv').open() as handle:row=next(csv.DictReader(handle,delimiter='\t'))
            self.assertEqual(row['member_sequence'],'AA');self.assertEqual(row['bitscore'],'55')
            self.assertEqual(row['metaclust_sequence_kind'],'full_original_source_scaffold')


if __name__=='__main__':unittest.main()
