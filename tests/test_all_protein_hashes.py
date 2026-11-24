"""Independent hash encodings, original-row coverage, sorting and restart safety."""
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import pyarrow as pa
import pyarrow.parquet as pq

ROOT=Path(__file__).resolve().parents[1]
SCRIPT=ROOT/'scripts/deepclust/hashing/hash_all_deepclust.py'
sys.path.insert(0,str(SCRIPT.parent))
spec=importlib.util.spec_from_file_location('all_hashes',SCRIPT)
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)


class AllHashesTest(unittest.TestCase):
    def test_native_offsets_and_invalid_sequences(self):
        with tempfile.TemporaryDirectory() as tmp:
            libpath=Path(tmp)/'hash.so'
            subprocess.run(['g++','-shared','-fPIC','-O2','-static-libstdc++','-static-libgcc',str(ROOT/'src/deepclust/parquet_sha256.cpp'),
                            '-lcrypto','-o',str(libpath)],check=True)
            # Run the native checks in a child so its loaded library is closed
            # before the parent removes the VAST/NFS fixture directory.
            code='''
import ctypes, hashlib, importlib.util, sys
import pyarrow as pa
spec=importlib.util.spec_from_file_location("all_hashes_child",sys.argv[1])
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
lib=module.load_native(sys.argv[2]);table=ctypes.create_string_buffer(module.translation_table(10))
for dtype in (pa.string(),pa.large_string()):
    array=pa.array(["ignored","acdiKV*","BZJOUX**","ACEIKV","ignored"],type=dtype).slice(1,3)
    h20,h10=module.hashes(lib,array,table)
    assert h20==b"".join(hashlib.sha256(x).digest() for x in [b"ACDIKV",b"BZJOUX*",b"ACEIKV"])
    assert h10==b"".join(hashlib.sha256(x).digest() for x in [b"ACBIKI",b"BBIXXXX",b"ACBIKI"])
for bad in ("","*","A C","é",None):
    try:module.hashes(lib,pa.array([bad],type=pa.string()),table)
    except ValueError:continue
    raise AssertionError("Invalid sequence was accepted: "+repr(bad))
'''
            result=subprocess.run([sys.executable,'-c',code,str(SCRIPT),str(libpath)],
                                  capture_output=True,text=True,timeout=30)
            self.assertEqual(result.returncode,0,result.stderr)

    def test_all_rows_sort_resume_and_truncation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'proteins.parquet';output=root/'out'
            sequences=['acdiKV*','BZJOUX**','ACEIKV','ACDIKV']
            pq.write_table(pa.table({'f0':['member1','member2','member3','member4'],'f1':sequences}),source,row_group_size=1)
            config=dict(parquet=str(source),output_dir=str(output),sequence_column='f1',
                        workers=2,rowgroups_per_chunk=2,batch_size=1,heartbeat_seconds=0.1,
                        sort_final=True,sort_threads=2,sort_memory='1M',compression_threads=2,
                        gzip_level=1,scratch_dir=str(root/'scratch'))
            config['compare_references']={}
            for alphabet,encoded,label in [(20,b'ACDIKV','IPG20'),(10,b'ACBIKI','NR10')]:
                index=root/f'ref{alphabet}';index.mkdir()
                (index/'hashes.bin').write_bytes(hashlib.sha256(encoded).digest())
                (index/'manifest.json').write_text(json.dumps(dict(alphabet=alphabet,unique_hashes=1)))
                config['compare_references'][str(alphabet)]=dict(index_dir=str(index),label=label)
            for key,command in [('cxx','g++'),('cat','cat'),('sort','sort'),('pigz','pigz'),('zstd','zstd')]:
                config[key]=shutil.which(command)
            cfg=root/'job.json';cfg.write_text(json.dumps(config))
            command=[sys.executable,str(SCRIPT),'--config',str(cfg)]
            result=subprocess.run(command,capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr.decode())
            encodings={20:['ACDIKV','BZJOUX*','ACEIKV','ACDIKV'],10:['ACBIKI','BBIXXXX','ACBIKI','ACBIKI']}
            for alphabet,encoded in encodings.items():
                expected=[hashlib.sha256(s.encode()).digest() for s in encoded]
                raw=b''.join(p.read_bytes() for p in sorted((output/'chunks').glob(f'*.A{alphabet}.bin')))
                self.assertEqual(raw,b''.join(expected))
                with gzip.open(output/f'deepclust.all.A{alphabet}.sha256.sorted.gz','rt') as handle:
                    self.assertEqual(handle.read().splitlines(),sorted({h.hex() for h in expected}))
                comparison=json.loads((output/f'comparison.A{alphabet}.json').read_text())
                self.assertEqual(comparison['common'],1)
                self.assertEqual(comparison['query_only'],len(set(expected))-1)
            self.assertEqual(json.loads((output/'status.json').read_text())['rows_complete'],4)
            self.assertEqual(json.loads((output/'status.json').read_text())['status'],'complete')
            receipt=output/'chunks/000000.json';before=receipt.stat().st_mtime_ns
            subprocess.run(command,check=True,capture_output=True)
            self.assertEqual(receipt.stat().st_mtime_ns,before)
            (output/'chunks/000000.A20.bin').write_bytes(b'broken')
            failed=subprocess.run(command,capture_output=True)
            self.assertNotEqual(failed.returncode,0)
            self.assertIn(b'Truncated completed chunk',failed.stderr)


if __name__=='__main__':unittest.main()
