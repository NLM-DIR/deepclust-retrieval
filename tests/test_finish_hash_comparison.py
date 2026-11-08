"""Adoption must preserve source identity and reject inconsistent set counts."""
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from finish_hash_comparison import validate_result,worker_alive
from hash_all_deepclust import fingerprint


class FinishComparisonTest(unittest.TestCase):
    def test_validated_result_and_changed_sources(self):
        with tempfile.TemporaryDirectory() as tmp:
            binary=Path(tmp)/'hashes.bin';binary.write_bytes(b'x'*64)
            reference=dict(binary=fingerprint(binary),manifest=dict(unique_hashes=2))
            receipt=dict(unique_hashes=3,text_sha256='expected')
            result=dict(query_unique_hashes=3,query_text_sha256='expected',
                        reference_unique_hashes=2,common=1,query_only=2,
                        reference_only=1,union=4)
            validate_result(result,receipt,reference,binary)
            for field,value in [('query_text_sha256','wrong'),('query_unique_hashes',4),
                                ('common',3),('query_only',0),('union',5)]:
                with self.assertRaises(ValueError):
                    validate_result(dict(result,**{field:value}),receipt,reference,binary)
            binary.write_bytes(b'changed')
            with self.assertRaises(ValueError):validate_result(result,receipt,reference,binary)

    def test_pid_reuse_guard(self):
        pid=os.getpid();ticks=int(Path(f'/proc/{pid}/stat').read_text().split(') ',1)[1].split()[19])
        self.assertTrue(worker_alive(pid,ticks))
        self.assertFalse(worker_alive(pid,ticks+1))


if __name__=='__main__':unittest.main()
