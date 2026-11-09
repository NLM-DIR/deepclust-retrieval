"""Check native exact-ID scans against local gzip fixtures and corrupt input."""
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from probe_mgnify_legacy import normalize_assemblies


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


if __name__=='__main__':unittest.main()
