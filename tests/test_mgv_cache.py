import gzip
import tempfile
import unittest
from pathlib import Path

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.mgv.mgv_cache import adopt


class MgvCacheTests(unittest.TestCase):
    def test_adoption_creates_independent_files_and_records_object(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); source=root/'source.fna'; source.write_text('>c\nACGT\n')
            index=root/'source.index'; index.write_bytes(b'index')
            cache=ProjectCache(root/'cache'); project=cache.project('fixture')
            try:
                version,path=adopt(cache,project,source,'https://example.invalid/source',source.name,index)
                cached_index=Path(str(path)+'.index.sqlite')
                self.assertEqual(path.read_bytes()[12:14], b"BC")
                self.assertEqual(gzip.decompress(path.read_bytes()),source.read_bytes())
                self.assertEqual(cached_index.read_bytes(),index.read_bytes())
                self.assertEqual(path.stat().st_nlink,1)
                self.assertEqual(cached_index.stat().st_nlink,1)
                self.assertNotEqual(path.stat().st_ino,source.stat().st_ino)
                self.assertEqual(cache.db.execute('SELECT object_path FROM files WHERE version_key=?',(version,)).fetchone()[0],str(path))
            finally:
                cache.db.close()
