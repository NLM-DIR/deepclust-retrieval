"""Verify IMG/VR ZIP import against the release inventory before caching bytes."""
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from img_project_cache import ProjectCache
from img_vr_cache import import_member, ENDPOINT


class ImgVrImportTests(unittest.TestCase):
    def test_verified_member_and_reusable_object(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cache = ProjectCache(root/'cache')
            project = cache.project('release')
            data = b'UVIG\tTaxon_oid\nvirus1\t3300000001\n'
            file = dict(_id='fixture', file_name='metadata.tsv', file_size=len(data),
                        md5sum=hashlib.md5(data).hexdigest())
            archive = root/'response.zip'
            with zipfile.ZipFile(archive, 'w') as out:
                out.writestr('Download_1_File_Manifest.csv', 'file,bytes\n')
                out.writestr('../../metadata.tsv', data)
            version, path, reused = import_member(cache, project, file, archive)
            self.assertEqual(path.read_bytes(), data)
            self.assertFalse(reused)
            self.assertEqual(cache.cached(version), path)
            self.assertEqual(cache.db.execute('SELECT source_url FROM files').fetchone()[0], ENDPOINT)
            self.assertFalse((root/'metadata.tsv').exists())
            cache.db.close()

    def test_bad_checksum_and_ambiguous_members_rejected(self):
        for duplicate in [False, True]:
            with self.subTest(duplicate=duplicate), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                cache = ProjectCache(root/'cache')
                project = cache.project('release')
                file = dict(_id='fixture', file_name='metadata.tsv', file_size=3, md5sum='0'*32)
                archive = root/'response.zip'
                with zipfile.ZipFile(archive, 'w') as out:
                    out.writestr('a/metadata.tsv', b'abc')
                    if duplicate:
                        out.writestr('b/metadata.tsv', b'abc')
                with self.assertRaises(ValueError):
                    import_member(cache, project, file, archive)
                self.assertEqual(cache.db.execute('SELECT COUNT(*) FROM files').fetchone()[0], 0)
                cache.db.close()


if __name__ == '__main__':
    unittest.main()
