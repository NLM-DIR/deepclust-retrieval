from pathlib import Path
import hashlib
import json
import sys
import tempfile
from types import SimpleNamespace
import unittest
from scripts.deepclust.providers.novelfams.novelfams_metadata import select_files, run


class NovelFamsTests(unittest.TestCase):
    def test_cached_asset_uses_receipt_object_path_without_links(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.tsv';source.write_text('fixture\n')
            inventory=root/'inventory.json'
            inventory.write_text(json.dumps(dict(id='fixture',files=[dict(key='metadata.tsv',size=source.stat().st_size,
                checksum='md5:'+hashlib.md5(source.read_bytes()).hexdigest(),links={'self':source.as_uri()})])))
            result=run(SimpleNamespace(cache=root/'cache',inventory=inventory,record='fixture',files=['metadata.tsv'],workers=1))
            self.assertEqual(Path(result['files'][0]['path']).read_bytes(),source.read_bytes())
            self.assertFalse(any(p.is_symlink() for p in (root/'cache').rglob('*')))
    def test_explicit_asset_selection_requires_safe_names_and_checksums(self):
        inventory=dict(files=[dict(key='metadata.tsv',size=3,checksum='md5:abc',links={'self':'https://fixture/metadata'}),dict(key='large.pdb.tar.gz',size=100,checksum='md5:def',links={'self':'https://fixture/model'})])
        selected=select_files(inventory,['metadata.tsv']);self.assertEqual(len(selected),1);self.assertEqual(selected[0]['bytes'],3)
        with self.assertRaises(ValueError):select_files(inventory,['metadata.tsv','metadata.tsv'])
        with self.assertRaises(KeyError):select_files(inventory,['missing'])
        with self.assertRaises(ValueError):select_files(inventory,['../metadata.tsv'])
        inventory['files'][0]['checksum']=''
        with self.assertRaises(ValueError):select_files(inventory,['metadata.tsv'])


if __name__=='__main__':unittest.main()
