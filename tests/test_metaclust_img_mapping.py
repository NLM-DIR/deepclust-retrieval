"""Project hash indexes must preserve duplicates and reject incomplete sources."""
import hashlib
import io
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch
from scripts.deepclust.providers.metaclust import metaclust_img_mapping as m
from scripts.deepclust.common.nucleotide_common import Unresolved, fasta_records

BASE='https://img.jgi.doe.gov/cgi-bin/mer/main.cgi'
PROTEIN='metaclust_all_Project_27_FD_contig_31_12_length_537_multi_19_in_0_out_0_1'

class MetaclustImgMappingTests(unittest.TestCase):


    def test_identifier_and_sequence_input_are_not_guessed(self):
        self.assertEqual(m.parse_fd(PROTEIN)['portal'],'Project_27')
        self.assertIsNone(m.parse_fd('metaclust_all_UPI000001'))
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'input.faa';p.write_text('>same\nMAA\n>same\nMAB\n')
            with self.assertRaises(ValueError):m.input_sequences(['same'],[str(p)])


if __name__=='__main__':unittest.main()
