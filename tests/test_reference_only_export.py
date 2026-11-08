"""Reference-only output covers the leading, internal and trailing set gaps."""
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/deepclust'))
from hash_all_deepclust import fingerprint


class ReferenceOnlyTest(unittest.TestCase):
    def test_export_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);index=root/'reference';index.mkdir()
            values=[bytes([i])*32 for i in range(5)]
            query=b''.join(values[i].hex().encode()+b'\n' for i in (1,3))
            q=root/'query.gz';q.write_bytes(gzip.compress(query,mtime=0))
            receipt=root/'query.json';receipt.write_text(json.dumps(dict(input=dict(alphabet=20),output=fingerprint(q),unique_hashes=2,text_sha256=hashlib.sha256(query).hexdigest())))
            (index/'hashes.bin').write_bytes(b''.join(values[i] for i in (0,1,2,4)))
            (index/'manifest.json').write_text(json.dumps(dict(unique_hashes=4,alphabet=20)))
            output=root/'export';config=dict(output_dir=str(output),query_receipt=str(receipt),
                reference_index=str(index),reference_label='IPG20',cxx=shutil.which('g++'),
                decoder_command=[shutil.which('gzip'),'-dc','{input}'],pigz=shutil.which('pigz'),
                compression_threads=2,gzip_level=1,heartbeat_seconds=0.1)
            cfg=root/'job.json';cfg.write_text(json.dumps(config));command=[sys.executable,str(ROOT/'scripts/deepclust/export_reference_only_hashes.py'),'--config',str(cfg)]
            result=subprocess.run(command,capture_output=True);self.assertEqual(result.returncode,0,result.stderr.decode())
            expected=[values[i].hex() for i in (0,2,4)]
            with gzip.open(output/'reference_only.sha256.sorted.gz','rt') as handle:self.assertEqual(handle.read().splitlines(),expected)
            counts=json.loads((output/'counts.json').read_text())
            self.assertEqual(counts['counts']['reference_only'],3);self.assertEqual(counts['counts']['common'],1)
            self.assertEqual(counts['output_lines'],3)
            before=(output/'counts.json').stat().st_mtime_ns
            result=subprocess.run(command,capture_output=True);self.assertEqual(result.returncode,0,result.stderr.decode())
            self.assertEqual((output/'counts.json').stat().st_mtime_ns,before)
            rapid=Path(sys.executable).parent/'rapidgzip'
            if rapid.exists():
                parallel=root/'parallel'
                config.update(output_dir=str(parallel),decoder_command=[str(rapid),'-d','--verify','-c','-P','2','{input}'])
                cfg.write_text(json.dumps(config));result=subprocess.run(command,capture_output=True)
                self.assertEqual(result.returncode,0,result.stderr.decode())
                with gzip.open(parallel/'reference_only.sha256.sorted.gz','rt') as handle:self.assertEqual(handle.read().splitlines(),expected)
            # A failed decoder cannot publish even when its partial output ends
            # on an intact hash boundary.
            config.update(output_dir=str(root/'bad'),decoder_command=[sys.executable,'-c',"import sys; sys.stdout.buffer.write(b'11'*32+b'\\n'); sys.exit(1)",'{input}'])
            cfg.write_text(json.dumps(config));failed=subprocess.run(command,capture_output=True)
            self.assertNotEqual(failed.returncode,0);self.assertFalse((root/'bad/counts.json').exists())


if __name__=='__main__':unittest.main()
