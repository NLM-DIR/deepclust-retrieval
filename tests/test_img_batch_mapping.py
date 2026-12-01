"""Batch identities, pagination, cache reuse and partial results must be durable."""
import json
from pathlib import Path
import sys
import tempfile
import types
import threading
import unittest
from unittest.mock import patch
from urllib.parse import urlsplit, parse_qs

from scripts.deepclust.providers.img.img_batch_mapping import BatchMapper, ParallelBatchMapper, validated_links
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.common.nucleotide_common import Unresolved

BASE = 'https://example.org/cgi-bin/mer/main.cgi'
CONTROLS = dict(query=dict(section='MetaGeneTable', page='showExpandGeneTable',
                          expand_gene_table='inc_gene_scaf'), protein_parameter='gene_oid',
                columns=dict(protein='GeneID', taxon='TaxonID', assembly_type='Assembled',
                             scaffold='Scaffold', length='ScaffoldLength', scaffold_display='ScaffoldDisp',
                             gene_name='GeneName',gene_name_display='GeneNameDisp'))


def record(native, scaffold):
    return dict(GeneID='1 assembled '+native, TaxonID='1', Assembled='assembled',
                Scaffold=scaffold, ScaffoldLength='100',
                ScaffoldDisp='<a href="?section=MetaScaffoldDetail&taxon_oid=1&scaffold_oid='+scaffold+'">'+scaffold+'</a>')


class BatchMappingTests(unittest.TestCase):

    def test_rejects_wrong_identity_length_and_link(self):
        requested=[dict(protein='P1', native='G1', taxon='1')]
        for key, value in [('GeneID', '1 assembled OTHER'), ('TaxonID', '2'),
                           ('ScaffoldLength', '0'), ('Assembled', 'unassembled'),
                           ('ScaffoldDisp', '<a href="https://elsewhere.org/?scaffold_oid=S1">S1</a>')]:
            r=record('G1', 'S1');r[key]=value
            with self.subTest(key=key), self.assertRaises(Unresolved):
                validated_links([r], requested, CONTROLS, BASE)
        r=record('G1', 'S1');other=dict(r, ScaffoldLength='101')
        with self.assertRaises(Unresolved): validated_links([r, other], requested, CONTROLS, BASE)
        links=validated_links([r, record('G1', 'S2')], requested, CONTROLS, BASE)
        self.assertEqual(len(links[('1', 'G1')]), 2)


if __name__ == '__main__': unittest.main()
