"""Grouped JGI downloads publish only the exact, checksum-verified source file."""
import hashlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch
import zipfile

from scripts.deepclust.providers.img.img_project_cache import ProjectCache


class GroupedDownloadTests(unittest.TestCase):
    def run_case(self, member='nested/source.fna', bad_hash=False):
        body=b'>contig\nACGT\n'
        stream=io.BytesIO()
        with zipfile.ZipFile(stream,'w') as archive:
            archive.writestr(member,body)
        response=Mock(status_code=200,headers={'Content-Type':'application/zip'})
        response.__enter__=Mock(return_value=response)
        response.__exit__=Mock(return_value=False)
        response.iter_content.return_value=[stream.getvalue()]
        metadata=dict(organism_id='fixture',top_hit='top',file_id='id',file_name='source.fna',bytes=len(body))
        with tempfile.TemporaryDirectory() as directory:
            cache=ProjectCache(Path(directory)/'cache')
            project=cache.project('Ga0000001')
            kwargs=dict(expected_size=len(body),expected_md5='0'*32 if bad_hash else hashlib.md5(body).hexdigest(),
                        acquisition_mode='whole_project',jgi_context=metadata)
            with patch('scripts.deepclust.providers.img.img_project_cache.requests.get',return_value=Mock(status_code=500)) as get,patch('scripts.deepclust.providers.img.jgi_zip_transport.requests.post',return_value=response) as post:
                call=lambda:cache.fetch(project,'id','https://files-download.jgi.doe.gov/download_files/id/','source.fna','nucleotide',**kwargs)
                if member!='nested/source.fna' or bad_hash:
                    with self.assertRaises(ValueError):call()
                    self.assertEqual(cache.db.execute('SELECT count(*) FROM files').fetchone()[0],0)
                else:
                    _,path,reused=call()
                    self.assertEqual(path.read_bytes(),body)
                    self.assertFalse(reused)
                    self.assertTrue(call()[2])
                    get.assert_called_once()
                    post.assert_called_once()
                    self.assertFalse(list((cache.root/'partial').glob('*.jgi.zip')))
                cache.db.close()

    def test_fallback_and_cached_reuse(self):self.run_case()
    def test_wrong_member_rejected(self):self.run_case(member='different.fna')
    def test_wrong_hash_rejected(self):self.run_case(bad_hash=True)


if __name__=='__main__':unittest.main()
