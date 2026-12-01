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
