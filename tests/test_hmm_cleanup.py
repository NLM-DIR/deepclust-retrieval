"""Cleanup retains verified merged results and raw archives before deleting shards."""
import gzip
import json
from pathlib import Path
import tempfile
import unittest
from scripts.deepclust.hmm.cleanup_hmm_run import cleanup, sha


class HmmCleanupTests(unittest.TestCase):
    def fixture(self, root):
        (root/'manifest.json').write_text(json.dumps({'volumes':[{'prefix':'fixture'}]}))
        outputs={}
        for name in ('hits','domains','excluded'):
            p=root/(name+'.tsv');p.write_text('merged '+name+'\n');outputs[name]={'path':p.name,'sha256':sha(p)}
        (root/'summary.json').write_text(json.dumps({'status':'complete','shards':1,'outputs':outputs}))
        shard_outputs={}
        for name in ('hits','domains'):
            p=root/f'shard_001.{name}.tbl';p.write_text('# raw\n'+name+' data\n# [ok]\n');shard_outputs[name]={'path':p.name,'sha256':sha(p)}
        (root/'shard_001.complete.json').write_text(json.dumps({'status':'complete','manifest_sha256':sha(root/'manifest.json'),'outputs':shard_outputs}))
        (root/'shard_001.extract.log').write_text('retain log\n')
        (root/'shard_001.qc.json.tmp').write_text('temporary\n')

    def test_archives_verify_before_shard_cleanup_and_rerun_is_safe(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);self.fixture(root);result=cleanup(root)
            self.assertEqual(result['status'],'complete')
            for name in ('hits','domains'):
                self.assertFalse((root/f'shard_001.{name}.tbl').exists())
                self.assertEqual(gzip.open(root/f'raw_{name}.tbl.gz','rt').read(),'# raw\n'+name+' data\n# [ok]\n')
                self.assertEqual(result['sources'][name][0]['offset'],0)
            self.assertFalse((root/'shard_001.qc.json.tmp').exists())
            self.assertTrue((root/'shard_001.complete.json').exists());self.assertTrue((root/'shard_001.extract.log').exists())
            self.assertEqual(cleanup(root)['status'],'complete')

    def test_bad_final_checksum_prevents_all_deletion(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);self.fixture(root);(root/'hits.tsv').write_text('corrupt')
            with self.assertRaisesRegex(ValueError,'Merged output checksum'):cleanup(root)
            self.assertTrue((root/'shard_001.hits.tbl').exists());self.assertTrue((root/'shard_001.qc.json.tmp').exists())
            self.assertFalse((root/'raw_hits.tbl.gz').exists())


if __name__=='__main__':unittest.main()
