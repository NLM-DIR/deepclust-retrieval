"""Independent hash encodings, original-row coverage, sorting and restart safety."""
import ctypes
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
import textwrap

import pyarrow as pa
import pyarrow.parquet as pq

ROOT=Path(__file__).resolve().parents[1]
SCRIPT=ROOT/'scripts/deepclust/hashing/hash_all_deepclust.py'
sys.path.insert(0,str(SCRIPT.parent))
spec=importlib.util.spec_from_file_location('all_hashes',SCRIPT)
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)


class AllHashesTest(unittest.TestCase):
    def test_parallel_controller_handoff(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);output=root/'out';source=root/'proteins.parquet'
            pq.write_table(pa.table({'f1':['ACDIKV','ACEIKV','W','ACDIKV']}),source,row_group_size=1)
            config=dict(parquet=str(source),output_dir=str(output),sequence_column='f1',
                        workers=2,rowgroups_per_chunk=2,batch_size=2,heartbeat_seconds=0.1,
                        sort_final=False,sort_threads=2,sort_memory='1M',compression_threads=2,
                        gzip_level=1,scratch_dir=str(root/'scratch'),compare_references={})
            for key,command in [('cxx','g++'),('cat','cat'),('sort','sort'),('pigz','pigz'),('zstd','zstd')]:
                config[key]=shutil.which(command)
            cfg=root/'job.json';cfg.write_text(json.dumps(config))
            subprocess.run([sys.executable,str(SCRIPT),'--config',str(cfg)],check=True,capture_output=True)
            config['sort_final']=True;cfg.write_text(json.dumps(config))
            controller=root/'hash_all_deepclust.py'
            controller.write_text(textwrap.dedent('''\
                import sys,json,threading,signal
                from pathlib import Path
                sys.path.insert(0,sys.argv[3])
                from scripts.deepclust.hashing.hash_all_deepclust import sort_final
                config=json.loads(Path(sys.argv[2]).read_text());out=Path(config['output_dir'])
                shards=[json.loads(p.read_text()) for p in sorted((out/'chunks').glob('*.json'))]
                sort_final(config,out,20,shards,out/'bin/binary_to_hex',threading.Event())
                signal.pause()
                '''))
            child=subprocess.Popen([sys.executable,str(controller),'--config',str(cfg),str(ROOT)],
                                   start_new_session=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
            try:
                result=subprocess.run([sys.executable,str(SCRIPT.with_name('parallel_hash_sort.py')),
                                       '--config',str(cfg),'--original-pid',str(child.pid)],
                                      capture_output=True,timeout=40)
                self.assertEqual(result.returncode,0,result.stderr.decode())
                for a in (20,10):
                    receipt=json.loads((output/f'deepclust.all.A{a}.sha256.sorted.json').read_text())
                    self.assertEqual(receipt['input']['sequences'],4)
                self.assertEqual(json.loads((output/'status.json').read_text())['status'],'complete')
                self.assertIsNotNone(child.poll())
            finally:
                if child.poll() is None:child.kill()
                child.wait()

    def test_native_offsets_and_invalid_sequences(self):
        with tempfile.TemporaryDirectory() as tmp:
            libpath=Path(tmp)/'hash.so'
            subprocess.run(['g++','-shared','-fPIC','-O2','-static-libstdc++','-static-libgcc',str(ROOT/'src/deepclust/parquet_sha256.cpp'),
                            '-lcrypto','-o',str(libpath)],check=True)
            lib=module.load_native(libpath)
            table=ctypes.create_string_buffer(module.translation_table(10))
            for dtype in (pa.string(),pa.large_string()):
                array=pa.array(['ignored','acdiKV*','BZJOUX**','ACEIKV','ignored'],type=dtype).slice(1,3)
                h20,h10=module.hashes(lib,array,table)
                self.assertEqual(h20,b''.join(hashlib.sha256(x).digest() for x in [b'ACDIKV',b'BZJOUX*',b'ACEIKV']))
                self.assertEqual(h10,b''.join(hashlib.sha256(x).digest() for x in [b'ACBIKI',b'BBIXXXX',b'ACBIKI']))
            for bad in ('','*','A C','é'):
                with self.assertRaises(ValueError):module.hashes(lib,pa.array([bad]),table)
            with self.assertRaises(ValueError):module.hashes(lib,pa.array([None],type=pa.string()),table)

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
