import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from cache_release_files import acquire, run


class ReleaseFilesTests(unittest.TestCase):
    def test_reuse_and_resume_after_authorized_raw_cleanup(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root/'existing'; source.write_bytes(b'metadata')
            item = dict(id=1, name='metadata.tsv', bytes=8, md5=hashlib.md5(b'metadata').hexdigest(),
                        url='https://fixture/1', reuse_path=str(source))
            folder = root/'object'
            saved = acquire(item, {}, folder)
            self.assertFalse(saved['owned'])
            self.assertEqual(acquire(item, {}, folder), saved)
            retained = root/'retained'; retained.write_bytes(b'metadata')
            (folder/'inspection.complete.json').write_text(json.dumps(dict(
                source_sha256=saved['sha256'], raw_removed=True,
                retained=[dict(path=str(retained), bytes=8)])))
            source.unlink()
            self.assertEqual(acquire(item, {}, folder), saved)
            retained.unlink()
            with self.assertRaisesRegex(ValueError, 'metadata missing'):
                acquire(item, {}, folder)

    def test_batch_failure_never_claims_complete_download(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root/'existing'; source.write_bytes(b'valid')
            good = dict(id=1, name='good.tsv', bytes=5, md5=hashlib.md5(b'valid').hexdigest(),
                        url='https://fixture/1', reuse_path=str(source))
            bad = dict(good, id=2, name='bad.tsv', md5='0'*32)
            config = dict(release='fixture', files=[good, bad], file_workers=2,
                          status_seconds=1, ranges={})
            result = run(config, root/'out')
            self.assertFalse(result['success'])
            self.assertEqual((result['downloaded_files'], result['failed_files']), (1, 1))
            self.assertFalse((root/'out/objects/2/download.complete.json').exists())
            with self.assertRaisesRegex(ValueError, 'request differs'):
                run(dict(config, files=[good]), root/'out')
            with self.assertRaisesRegex(ValueError, 'filename'):
                run(dict(config, files=[dict(good, name='../outside')]), root/'other')


if __name__ == '__main__':
    unittest.main()
