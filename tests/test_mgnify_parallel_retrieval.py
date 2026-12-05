"""Concurrent retrieval preserves links and builds shared assembly indexes once."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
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

    def test_two_workers_share_bgzf_index_without_uncompressed_fasta(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);compressed=root/'assembly.gz'
            with gzip.open(compressed,'wt') as handle:
                handle.write('>first description\n'+'ACGT'*20000+'\n>second\nAAAA\n')
            client=SimpleNamespace(cache=root,download=lambda url:compressed)
            opener=gzip.open
            def retrieve(identifier):
                fasta,index=common.make_catalogue_index(client,'fixture',True)
                try:return common.catalogue_record(fasta,index,identifier)
                finally:index.close()
            with patch('scripts.deepclust.common.nucleotide_common.gzip.open',wraps=opener) as opened:
                with ThreadPoolExecutor(max_workers=2) as pool:
                    results=list(pool.map(retrieve,['first','second']))
            self.assertEqual(results,[('first description','ACGT'*20000),('second','AAAA')])
            self.assertEqual(opened.call_count,1)
            self.assertFalse(list(root.glob('*.fna')))
            self.assertEqual(len(list(root.glob('*.bgzf'))),1)

    def test_owned_gzip_removed_after_build_and_cached_bgzf_reused(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary); url='https://example.org/assembly.fasta.gz'
            compressed=root/hashlib.sha256(url.encode()).hexdigest()
            with gzip.open(compressed,'wt') as handle:handle.write('>one\nACGT\n>two\nTTAA\n')
            client=SimpleNamespace(cache=root,download=MagicMock(return_value=compressed))
            fasta,index=common.make_catalogue_index(client,url,True)
            try:self.assertEqual(common.catalogue_record(fasta,index,'two'),('two','TTAA'))
            finally:index.close()
            self.assertFalse(compressed.exists())
            fasta,index=common.make_catalogue_index(client,url,True)
            try:self.assertEqual(common.catalogue_record(fasta,index,'one'),('one','ACGT'))
            finally:index.close()
            client.download.assert_called_once_with(url)

    def test_duplicate_headers_fail_without_discarding_source(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);url='https://example.org/duplicate.fasta.gz'
            compressed=root/hashlib.sha256(url.encode()).hexdigest()
            with gzip.open(compressed,'wt') as handle:handle.write('>same\nACGT\n>same\nTTAA\n')
            client=SimpleNamespace(cache=root,download=lambda _:compressed)
            with self.assertRaises(sqlite3.IntegrityError):common.make_catalogue_index(client,url,True)
            self.assertTrue(compressed.exists())
            self.assertFalse(list(root.glob('*.bgzf')))


if __name__=='__main__':unittest.main()
