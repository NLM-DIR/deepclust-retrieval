"""Project extraction follows the existing IMG accession parser across provenance forms."""
from pathlib import Path
import sys
import unittest

import pyarrow as pa

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from catalogue_deepclust_img import summarize
from nucleotide_common import jgi_project


class ImgCatalogueTests(unittest.TestCase):
    def test_all_sources_and_legacy_labels(self):
        proteins=['Environmental_JGI_Aquatic_Ga0123_123_456',
                  'Environmental_JGI_NON_Aquatic_Ga0123_456',
                  'HostAssociated_JGI_JGI123J456_gene_1',
                  'Environmental_JGI_NON_Aquatic_old_project_gene',
                  'Environmental_JGI_loc_123','nr_WP_123.1']
        got=summarize(pa.chunked_array([proteins[:3],proteins[3:]]))
        expected={}
        for protein in proteins:
            if '_JGI_' not in protein:continue
            label=jgi_project(protein)
            if label is not None:expected[label]=expected.get(label,0)+1
        self.assertEqual(got['projects'],expected)
        self.assertEqual(got['img_rows'],5)
        self.assertEqual(got['unmapped_loc'],1)

    def test_no_img_rows(self):
        got=summarize(pa.chunked_array([['nr_fixture','MGnify_fixture']]))
        self.assertEqual(got['projects'],{})
        self.assertEqual(got['img_rows'],0)


if __name__=='__main__':unittest.main()
