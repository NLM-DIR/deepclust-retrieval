"""NR WP mappings must retain official group links without guessing sequences."""
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
from scripts.deepclust.providers.ncbi.ncbi_protein_links import single_ipg_links, validate_protein
from scripts.deepclust.providers.ncbi.nr_mapping_audit import verify_summaries
from scripts.deepclust.common.nucleotide_common import resolve_nr, map_nr_public, Unresolved

HEADER='Id\tSource\tNucleotide Accession\tStart\tStop\tStrand\tProtein\tAssembly\n'
XML='<GBSet><GBSeq><GBSeq_accession-version>WP_123456.1</GBSeq_accession-version><GBSeq_sequence>makk</GBSeq_sequence></GBSeq></GBSet>'

class NRMappingTests(unittest.TestCase):
    def test_coded_by_success_still_queries_ipg_and_retains_union(self):
        xml=XML.replace('</GBSeq>','<GBQualifier><GBQualifier_name>coded_by</GBQualifier_name><GBQualifier_value>AB123456.1:1..12</GBQualifier_value></GBQualifier></GBSeq>')
        calls=[]
        class Client:
            def text(self,url):
                calls.append(url)
                if 'rettype=ipg' in url:
                    return HEADER+'91\tINSDC\tAB123457.1\t7\t18\t-\tABC12346.1\tGCA_2.1\n'
                return xml
        rows=map_nr_public(Client(),'NR_WP_123456.1','MAKK')
        self.assertEqual({r['nucleotide_accession'] for r in rows},{'AB123456.1','AB123457.1'})
        self.assertIn('rettype=ipg',calls[0])

    def test_missing_wp_row_keeps_all_official_identical_group_occurrences(self):
        report=HEADER+'91\tINSDC\tAB123456.1\t1\t12\t+\tABC12345.1\tGCA_1.1\n'+'91\tINSDC\tAB123457.1\t7\t18\t-\tABC12346.1\tGCA_2.1\n'
        self.assertEqual(len(single_ipg_links(report)),2)
        class Client:
            def text(self,url):return report if 'rettype=ipg' in url else XML
        def fetch(client,accession):
            return dict(nucleotide_id=accession,sequence='GGGATGGCTAAAAAATAACCC',header=accession)
        with patch('scripts.deepclust.common.nucleotide_common.nucleotide_accession',side_effect=fetch):
            rows=resolve_nr(Client(),'NR_WP_123456.1','MAKK')
        self.assertEqual({r['nucleotide_id'] for r in rows},{'AB123456.1','AB123457.1'})
        self.assertTrue(all(r['sequence'].startswith('GGG') and len(r['ipg_rows'])==1 for r in rows))
        self.assertTrue(all(r['evidence']=='NCBI_single_accession_IPG_group' for r in rows))

    def test_group_ambiguity_and_error_reply_are_not_missing_accessions(self):
        with self.assertRaises(ValueError):single_ipg_links('<ERROR>temporary failure</ERROR>')
        with self.assertRaises(ValueError):single_ipg_links(HEADER+'1\tRefSeq\tAB123456.1\t1\t2\t+\tWP_1.1\t\n'+'2\tRefSeq\tAB123457.1\t1\t2\t+\tWP_2.1\t\n')
        self.assertEqual(single_ipg_links(HEADER),[])
        self.assertEqual(single_ipg_links(HEADER+'1\tRefSeq\tN/A\tN/A\tN/A\tN/A\tWP_123456.1\tN/A\n'),[])

    def test_elink_rescues_missing_ipg_nucleotide_without_similarity_search(self):
        link='<eLinkResult><LinkSet><LinkSetDb><DbTo>nuccore</DbTo><LinkName>protein_nuccore_wp</LinkName><Link><Id>902</Id></Link></LinkSetDb></LinkSet></eLinkResult>'
        class Client:
            def text(self,url):
                if 'elink.fcgi' in url:return link
                if 'rettype=ipg' in url:return HEADER+'1\tRefSeq\tN/A\tN/A\tN/A\tN/A\tWP_123456.1\tN/A\n'
                return XML
            def json(self,url):
                return {'result':{'uids':['902'],'902':{'accessionversion':'AB123456.1','slen':21}}}
        with patch('scripts.deepclust.common.nucleotide_common.nucleotide_accession',return_value=dict(nucleotide_id='AB123456.1',sequence='GGGATGGCTAAAAAATAACCC',header='AB123456.1')) as fetch:
            rows=resolve_nr(Client(),'NR_WP_123456.1','MAKK')
        self.assertEqual(rows[0]['evidence'],'NCBI_protein_nuccore_ELink')
        self.assertEqual(fetch.call_args.args[1],'AB123456.1')

    def test_public_mapping_does_not_download_nucleotide_sequence(self):
        class Client:
            def text(self,url):
                if 'rettype=ipg' in url:return HEADER+'91\tINSDC\tAB123456.1\t1\t12\t+\tABC12345.1\tGCA_1.1\n'
                return XML
        with patch('scripts.deepclust.common.nucleotide_common.nucleotide_accession',side_effect=AssertionError('Mapping downloaded DNA')):
            links=map_nr_public(Client(),'NR_WP_123456.1','MAKK')
        self.assertEqual(links[0]['nucleotide_accession'],'AB123456.1')

    def test_exact_protein_version_sequence_and_nucleotide_version_required(self):
        validate_protein(XML,'WP_123456.1','MAKK*')
        with self.assertRaises(ValueError):validate_protein(XML,'WP_123456.2','MAKK')
        with self.assertRaises(ValueError):validate_protein(XML,'WP_123456.1','MAKA')
        payload={'result':{'uids':['1'],'1':{'accessionversion':'AB123456.2','slen':900}}}
        self.assertEqual(verify_summaries(payload,{'AB123456.1'}),{})
        self.assertEqual(verify_summaries(payload,{'AB123456.2'})['AB123456.2']['length'],900)
        with self.assertRaises(ValueError):verify_summaries({'error':'timeout'},set())

    def test_sequence_mismatch_rejects_ipg_links(self):
        class Client:
            def text(self,url):
                if 'rettype=ipg' in url:return HEADER
                return XML
        with self.assertRaises(Unresolved) as error:resolve_nr(Client(),'NR_WP_123456.1','MAKA')
        self.assertEqual(error.exception.reason,'protein_sequence_mismatch')

    def test_missing_nucleotide_reports_provider_reason_and_keeps_request_errors_distinct(self):
        class Client:
            def text(self,url):
                if 'elink.fcgi' in url:return '<eLinkResult><LinkSet/></eLinkResult>'
                if 'rettype=ipg' in url:return HEADER
                return XML
            def json(self,url):
                return {'result':{'uids':['1'],'1':{'accessionversion':'WP_123456.1',
                    'status':'suppressed','comment':'No longer annotated on any genome'}}}
        with self.assertRaises(Unresolved) as error:resolve_nr(Client(),'NR_WP_123456.1','MAKK')
        self.assertEqual(error.exception.reason,'suppressed_protein_no_nucleotide_mapping')
        self.assertIn('No longer annotated on any genome',error.exception.detail)
        with patch.object(Client,'json',return_value={'error':'Temporary failure'}):
            with self.assertRaises(ValueError):resolve_nr(Client(),'NR_WP_123456.1','MAKK')

if __name__=='__main__':unittest.main()
