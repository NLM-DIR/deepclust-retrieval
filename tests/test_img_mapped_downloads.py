"""Direct mapped downloads preserve bounded batches and resume verified DNA."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from run_img_mapped_downloads import run


class DirectBatchTests(unittest.TestCase):
    def test_5000_batch_bound_and_resume_preserve_verified_results(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);source=root/'entries.json'
            entries=[dict(taxon='1',scaffold='S'+str(i),length=4,selection='1 assembled S'+str(i)) for i in range(5001)]
            source.write_text(json.dumps(entries))
            cfg=dict(input=str(source),output=str(root/'job'),batch_size=5000,max_batch_size=5000,python=sys.executable,download={})
            calls=[];interrupt=[True]
            def child(command,**kwargs):
                job=json.loads(Path(command[-1]).read_text());batch=json.loads(Path(job['snapshot']).read_text())
                self.assertLessEqual(len(batch),5000)
                self.assertEqual(job['selection_source'],'official_mapping')
                self.assertFalse(job['clear_downloaded_entries'])
                if len(batch)==1 and interrupt[0]:raise RuntimeError('Interrupted before second batch')
                calls.append(len(batch));out=Path(job['output']);out.mkdir(parents=True,exist_ok=True)
                data=''.join('>'+e['taxon']+'|'+e['scaffold']+'\nACGT\n' for e in batch).encode()
                (out/'full_scaffolds.fna').write_bytes(data)
                (out/'download_verified.json').write_text(json.dumps(dict(fasta_sha256=hashlib.sha256(data).hexdigest(),scaffolds=len(batch),unavailable_scaffolds=0)))
                return types.SimpleNamespace(returncode=0)
            with patch('run_img_mapped_downloads.subprocess.run',side_effect=child):
                with self.assertRaises(RuntimeError):run(cfg)
                interrupt[0]=False;run(cfg)
            self.assertEqual(calls,[5000,1])
            done=json.loads((root/'job/completion.json').read_text())
            self.assertEqual(done['scaffolds'],5001)
            self.assertEqual(done['nucleotides'],20004)
            self.assertFalse(done['browser_cart_read'])
            self.assertFalse(done['browser_cart_mutated'])


if __name__=='__main__':unittest.main()
