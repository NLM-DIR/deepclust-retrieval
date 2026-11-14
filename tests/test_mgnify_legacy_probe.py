"""Check native exact-ID scans against local gzip fixtures and corrupt input."""
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
import sys
from scripts.deepclust.providers.mgnify.probe_mgnify_legacy import normalize_assemblies,main
from unittest.mock import patch


@unittest.skipUnless(shutil.which('g++'),'g++ is required')
class LegacyProbeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.build=tempfile.TemporaryDirectory();cls.scanner=Path(cls.build.name)/'scanner'
        source=Path(__file__).resolve().parents[1]/'src/deepclust/scan_gzip_mgyp_ids.cpp'
        subprocess.run(['g++','-O2','-std=c++17',str(source),'-o',str(cls.scanner),'-lz'],check=True)
    @classmethod
    def tearDownClass(cls):cls.build.cleanup()
    def test_exact_ids_preserve_duplicate_rows_and_gzip_crc_failure_is_fatal(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.gz';ids=root/'ids';out=root/'matches.tsv';receipt=root/'receipt.json'
            ids.write_text('7\n99\n')
            with gzip.open(source,'wt') as f:f.write('MGYP000000000017\tERZwrong\nMGYP000000000007\tERZ1;ERZ2\nMGYP000000000007\tERZ3\n')
            command=[str(self.scanner),str(source),str(ids),str(out),str(receipt),'60']
            subprocess.run(command,check=True)
            self.assertEqual(out.read_text(),'MGYP000000000007\tERZ1;ERZ2\nMGYP000000000007\tERZ3\n')
            data=json.loads(receipt.read_text());self.assertEqual(data['scanned_rows'],3);self.assertEqual(data['matched_rows'],2);self.assertEqual(data['matched_unique_ids'],1)
            damaged=bytearray(source.read_bytes());damaged[-8]^=1;source.write_bytes(damaged);receipt.unlink();out.unlink()
            result=subprocess.run(command,capture_output=True,text=True)
            self.assertNotEqual(result.returncode,0);self.assertFalse(receipt.exists());self.assertFalse(out.exists())

    def test_release_specific_delimiter_preserves_every_parent_and_duplicate(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.tsv';out=root/'normalized.tsv'
            source.write_text('MGYP000000000007\tERZ1,ERZ2\nMGYP000000000007\tERZ1\n')
            result=normalize_assemblies(source,out,',')
            self.assertEqual(result,dict(proteins=1,assemblies=2,links=3,distinct_pairs=2,separator=','))
            self.assertEqual(len(out.read_text().splitlines()),4)
            with self.assertRaisesRegex(ValueError,'wrong release delimiter'):normalize_assemblies(source,root/'wrong.tsv',';')
            self.assertFalse((root/'wrong.tsv').exists())

    def test_range_jobs_do_not_initialize_shared_project_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'out';ids=root/'ids';ids.write_text('7\n');source=root/'source.gz';source.write_bytes(b'fixture')
            config=root/'config.json';config.write_text(json.dumps(dict(release='fixture',range_download={},progress_seconds=60,files=[dict(name='headers.gz',url='https://fixture/source',bytes=7,md5='fixture')])) )
            def scan(command,**kwargs):Path(command[4]).write_text(json.dumps(dict(matched_unique_ids=1)))
            args=['probe_mgnify_legacy.py','--config',str(config),'--cache',str(root/'shared'),'--ids',str(ids),'--output',str(out),'--scanner',str(self.scanner)]
            with patch.object(sys,'argv',args),patch('scripts.deepclust.providers.mgnify.probe_mgnify_legacy.ProjectCache',side_effect=AssertionError('Unused shared metadata write')),patch('scripts.deepclust.providers.mgnify.probe_mgnify_legacy.cache_ranges',return_value=source),patch('scripts.deepclust.providers.mgnify.probe_mgnify_legacy.subprocess.run',side_effect=scan):main()
            self.assertTrue((out/'headers.gz.complete.json').exists())


if __name__=='__main__':unittest.main()
