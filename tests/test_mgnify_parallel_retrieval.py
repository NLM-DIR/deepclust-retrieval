"""Concurrent retrieval preserves links and builds shared assembly indexes once."""
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import sqlite3
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch, MagicMock

import scripts.deepclust.common.nucleotide_common as common
class MgnifyParallelTests(unittest.TestCase):

    def test_missing_or_job_local_http_cache_fails_before_creating_files(self):
        with tempfile.TemporaryDirectory() as temporary:
            base=Path(temporary); output=base/'run'
            for cache in (None,output,output/'cache'):
                with self.subTest(cache=cache):
                    with self.assertRaisesRegex(ValueError,'http-cache'):
                        common.Runner(SimpleNamespace(root=output,mapping=None,http_cache=cache),'topaz')
                    self.assertFalse(output.exists())

    def test_two_workers_share_one_decompression_and_validated_fasta_index(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);compressed=root/'assembly.gz'
            with gzip.open(compressed,'wt') as handle:
                handle.write('>first\nACGT\n>second\nAAAA\n')
            client=SimpleNamespace(download=lambda url:compressed)
            opener=gzip.open
            def retrieve(identifier):
                fasta,index=common.make_catalogue_index(client,'fixture',True)
                try:return common.catalogue_record(fasta,index,identifier)
                finally:index.close()
            with patch('scripts.deepclust.common.nucleotide_common.gzip.open',wraps=opener) as opened:
                with ThreadPoolExecutor(max_workers=2) as pool:
                    results=list(pool.map(retrieve,['first','second']))
            self.assertEqual(results,[('first','ACGT'),('second','AAAA')])
            self.assertEqual(opened.call_count,1)


if __name__=='__main__':unittest.main()
