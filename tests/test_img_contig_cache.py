"""Global full-scaffold objects remain reusable without transfer/batch files."""
from pathlib import Path
import sys,tempfile,unittest
import json,hashlib
import threading
from unittest.mock import patch

from scripts.deepclust.providers.img.img_contig_cache import ContigCache
from scripts.deepclust.providers.img.download_img_scaffolds import download


class ContigTests(unittest.TestCase):


    def test_cross_job_reuse_and_idempotent_publication(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);cache=ContigCache(root/'global.sqlite',root/'objects',1)
            first=cache.put('1','S',8,'acgtnnac','https://example.org/IMG')
            self.assertEqual(cache.put('1','S',8,'ACGTNNAC','https://example.org/IMG'),first)
            cache.close();cache=ContigCache(root/'global.sqlite',root/'objects',1)
            self.assertEqual(cache.get('1','S',8),'ACGTNNAC')
            self.assertIsNone(cache.get('2','S',8))
            self.assertIsNone(cache.get('1','S',7));cache.close()

    def test_corruption_length_and_conflicting_versions_are_not_silently_reused(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);cache=ContigCache(root/'global.sqlite',root/'objects',1)
            with self.assertRaises(ValueError):cache.put('1','S',9,'ACGT','source')
            h=cache.put('1','S',4,'ACGT','source')
            (root/'objects'/h).write_text('bad')
            with self.assertRaises(ValueError):cache.get('1','S',4)
            (root/'objects'/h).unlink()
            cache.put('1','S',4,'ACGT','source');cache.put('1','S',4,'AAAA','source')
            with self.assertRaises(ValueError):cache.get('1','S',4)
            cache.close()


if __name__=='__main__':unittest.main()
