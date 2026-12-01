import contextlib
import io
import json
from pathlib import Path
import sqlite3
import tarfile
import tempfile
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.agnostos import smags_metadata as s
from scripts.deepclust.providers.agnostos import agnostos_metadata as a
from scripts.deepclust.providers.agnostos import agnostos_source_contigs as c
from scripts.deepclust.retrieval import metadata_mapping as m


class SmagsMetadataTests(unittest.TestCase):


    def test_completed_index_and_exact_identifier_required(self):
        self.assertIsNone(s.native_id('AGNOSTOS_mRNA.TARA_AON_82_MAG_00304_1.1.1_assembled_CDS_extra'))
        self.assertIsNone(s.native_id('SMAGs_TARA_AON_82_MAG_00304_1.1.1'))
        self.assertIsNone(s.parse_row('c\tGmove\tCDS\t1\t9\t.\t+\t.\tParent=x\n'))
        with self.assertRaisesRegex(ValueError,'missing ID'):
            s.parse_row('c\tGmove\tmRNA\t1\t9\t.\t+\t.\tParent=x\n')


if __name__=='__main__':
    unittest.main()
