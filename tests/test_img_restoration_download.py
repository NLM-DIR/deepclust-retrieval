"""Transient server failures remain queued until a verified download succeeds."""
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import requests
from scripts.deepclust.providers.img.manage_img_restoration import connection, download, download_candidates


class RestorationDownloadTests(unittest.TestCase):
    def test_new_failure_is_retried_during_ready_queue_with_fairness(self):
        with tempfile.TemporaryDirectory() as temporary:
            db=connection(Path(temporary))
            for name in ['first','second','third','fourth']:
                db.execute('INSERT INTO files VALUES (?,?,?,?,?,?)',(name,'{}','ready','','',0))
            db.commit()
            queue=download_candidates(db,120,time.monotonic()+10)
            first=next(queue)[0]
            db.execute("UPDATE files SET state='retry_wait',updated=? WHERE file_id=?",(time.time()-121,first));db.commit()
            second=next(queue)[0]
            self.assertNotEqual(first,second)
            db.execute("UPDATE files SET state='cached' WHERE file_id=?",(second,));db.commit()
            self.assertEqual(next(queue)[0],first)
            # An eligible persistent failure cannot starve the remaining ready files.
            third=next(queue)[0]
            self.assertNotIn(third,[first,second])
            db.close()

    def test_retry_cooldown_and_deadline_respected(self):
        with tempfile.TemporaryDirectory() as temporary:
            db=connection(Path(temporary))
            db.execute('INSERT INTO files VALUES (?,?,?,?,?,?)',('fixture','{}','retry_wait','','',time.time()));db.commit()
            self.assertEqual(list(download_candidates(db,120,time.monotonic()+10)),[])
            self.assertEqual(list(download_candidates(db,0,time.monotonic()-1)),[])
            db.close()

    def test_pair_uses_compatible_queued_versions_instead_of_arbitrary_cache_roles(self):
        from scripts.deepclust.providers.img.manage_img_restoration import prepare_cached_plan_pair
        with tempfile.TemporaryDirectory() as temporary:
            db=connection(Path(temporary));cache=Mock()
            for identifier,name,role in [('rna','Ga1_rfam.gff','gff'),('raw','final.contigs.fasta','nucleotide'),('g','42.assembled.gff','gff'),('n','42.assembled.fna','nucleotide')]:
                metadata=dict(project_key='IMG_1',file_name=name,role=role,bytes=10)
                db.execute('INSERT INTO files VALUES (?,?,?,?,?,?)',(identifier,json.dumps(metadata),'cached',identifier+'-version','',0))
            db.commit()
            self.assertTrue(prepare_cached_plan_pair(cache,'IMG_1',db))
            cache.prepare_sources.assert_called_once_with('IMG_1',{'gff':'g-version','nucleotide':'n-version'})
            cache.index_project.assert_not_called()
            cache.db.execute.assert_not_called()
            db.close()

    def test_http500_is_retried_and_bundle_prepared_after_success(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);db=connection(root)
            metadata=dict(project_key='IMG_fixture',file_name='fixture.tar.gz',role='bundle',bytes=4,md5=None)
            db.execute('INSERT INTO files VALUES (?,?,?,?,?,?)',('fixture',json.dumps(metadata),'ready','','',0));db.commit()
            error=requests.HTTPError('fixture HTTP500',response=SimpleNamespace(status_code=500))
            cache=Mock();cache.fetch.side_effect=[error,error,('version',root/'object',False)]
            args=SimpleNamespace(root=root,watch=True,max_wait_hours=1,poll_seconds=0,retry_seconds=0,
                                 token_file=root/'token',acquisition_mode='whole_project',
                                 failure_backoff_after=2,failure_backoff_seconds=300)
            with patch('scripts.deepclust.providers.img.manage_img_restoration.ProjectCache',return_value=cache),patch('scripts.deepclust.providers.img.manage_img_restoration.authenticate',return_value={}),patch('scripts.deepclust.providers.img.manage_img_restoration.time.sleep') as sleep:
                download(args,db,{})
            self.assertEqual(cache.fetch.call_count,3)
            self.assertTrue(any(call.args and call.args[0]==300 for call in sleep.call_args_list))
            self.assertEqual(db.execute('SELECT state,version FROM files').fetchone(),('cached','version'))
            cache.unpack_bundle.assert_called_once_with('IMG_fixture','version')
            db.close()


if __name__=='__main__':unittest.main()
