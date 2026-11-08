from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from novelfams_metadata import select_files


class NovelFamsTests(unittest.TestCase):
    def test_explicit_asset_selection_requires_safe_names_and_checksums(self):
        inventory=dict(files=[dict(key='metadata.tsv',size=3,checksum='md5:abc',links={'self':'https://fixture/metadata'}),dict(key='large.pdb.tar.gz',size=100,checksum='md5:def',links={'self':'https://fixture/model'})])
        selected=select_files(inventory,['metadata.tsv']);self.assertEqual(len(selected),1);self.assertEqual(selected[0]['bytes'],3)
        with self.assertRaises(ValueError):select_files(inventory,['metadata.tsv','metadata.tsv'])
        with self.assertRaises(KeyError):select_files(inventory,['missing'])
        with self.assertRaises(ValueError):select_files(inventory,['../metadata.tsv'])
        inventory['files'][0]['checksum']=''
        with self.assertRaises(ValueError):select_files(inventory,['metadata.tsv'])


if __name__=='__main__':unittest.main()
