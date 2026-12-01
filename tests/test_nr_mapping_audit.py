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


    def test_group_ambiguity_and_error_reply_are_not_missing_accessions(self):
        with self.assertRaises(ValueError):single_ipg_links('<ERROR>temporary failure</ERROR>')
        with self.assertRaises(ValueError):single_ipg_links(HEADER+'1\tRefSeq\tAB123456.1\t1\t2\t+\tWP_1.1\t\n'+'2\tRefSeq\tAB123457.1\t1\t2\t+\tWP_2.1\t\n')
        self.assertEqual(single_ipg_links(HEADER),[])
        self.assertEqual(single_ipg_links(HEADER+'1\tRefSeq\tN/A\tN/A\tN/A\tN/A\tWP_123456.1\tN/A\n'),[])


    def test_exact_protein_version_sequence_and_nucleotide_version_required(self):
        validate_protein(XML,'WP_123456.1','MAKK*')
        with self.assertRaises(ValueError):validate_protein(XML,'WP_123456.2','MAKK')
        with self.assertRaises(ValueError):validate_protein(XML,'WP_123456.1','MAKA')
        payload={'result':{'uids':['1'],'1':{'accessionversion':'AB123456.2','slen':900}}}
        self.assertEqual(verify_summaries(payload,{'AB123456.1'}),{})
        self.assertEqual(verify_summaries(payload,{'AB123456.2'})['AB123456.2']['length'],900)
        with self.assertRaises(ValueError):verify_summaries({'error':'timeout'},set())


if __name__=='__main__':unittest.main()
