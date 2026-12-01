import csv
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch
from scripts.deepclust.providers.img.img_project_statistics import parse_statistics
from scripts.deepclust.plots.plot_img_model_lengths import run


class IMGLengthReportTests(unittest.TestCase):
    def test_complete_project_bins_reconcile_and_wrong_taxon_or_counts_fail(self):
        genome='<table><tr><td>Taxon Object ID</td><td>12</td></tr></table><div id="genomedetail2">Number of sequences 3 Number of bases 450</div>'
        histogram='Scaffold length between 100 .. 199 ( 2 ) Scaffold length between 200 .. 299 ( 1 )'
        result=parse_statistics(genome,histogram,'12')
        self.assertEqual(result['mean_length'],150)
        self.assertEqual(result['binned_count'],3)
        for g,h,t in [(genome,histogram,'13'),(genome,histogram.replace('( 2 )','( 1 )'),'12'),
                      (genome,histogram.replace('200 ..','201 ..'),'12')]:
            with self.assertRaises(ValueError):parse_statistics(g,h,t)


if __name__=='__main__':unittest.main()
