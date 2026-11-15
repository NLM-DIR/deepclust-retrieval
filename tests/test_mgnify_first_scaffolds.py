"""Native first-row extraction checks; binary path is supplied explicitly."""
import json
import contextlib
import hashlib
import io
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import pyarrow as pa
import pyarrow.parquet as pq


@unittest.skipUnless(os.environ.get('MGNIFY_FIRST_SCAFFOLDS_BINARY'), 'Supply compiled native extractor')
class FirstScaffoldsTests(unittest.TestCase):
    def run_extract(self, root, records, *, threads=4, maximum=100, limit=0, links=False, protein_ids=None):
        source=root/'source.parquet'; output=root/'output.parquet'; status=root/'status.json'
        schema=pa.schema([('protein_id',pa.int64()),('contig_id',pa.int64()),
            ('contig_name',pa.string()),('contig_length',pa.int64()),
            ('assembly_accession',pa.string()),('pipeline_version',pa.float32())])
        rows=[dict(protein_id=i if protein_ids is None else protein_ids[i],contig_id=r[0],contig_name=r[1],contig_length=r[2],
                   assembly_accession=r[3],pipeline_version=r[4]) for i,r in enumerate(records)]
        pq.write_table(pa.Table.from_pylist(rows,schema=schema),source,row_group_size=7)
        command=[os.environ['MGNIFY_FIRST_SCAFFOLDS_BINARY'],str(source),str(output),str(status),
                 '0',str(maximum),str(threads),'5','11','3','1',str(limit)]
        if links:command.append(str(root/'links.parquet'))
        result=subprocess.run(command,capture_output=True,text=True)
        return result,output,json.loads(status.read_text()),rows

    def test_first_source_row_survives_later_conflicts_and_batch_boundaries(self):
        records=[(3,'first',111,'ERZfirst',4.1),(1,'second',222,'ERZ2',5.0)]
        records += [(3,'later',999,'ERZdifferent',5.0)]*200
        records += [(2,None,None,None,None),(1,'wrong',777,'ERZwrong',4.1)]
        for threads in [1,4]:
            with tempfile.TemporaryDirectory() as tmp:
                result,path,status,rows=self.run_extract(Path(tmp),records,threads=threads)
                self.assertEqual(result.returncode,0,result.stderr)
                got=pq.read_table(path).to_pylist()
                self.assertEqual([r['contig_id'] for r in got],[3,1,2])
                expected={}
                # Read back float32 so the independent comparison uses source values.
                for row in pq.read_table(Path(tmp)/'source.parquet').to_pylist():
                    row.pop('protein_id');expected.setdefault(row['contig_id'],row)
                self.assertEqual(got,list(expected.values()))
                self.assertEqual(status['source_rows_processed'],len(records))
                self.assertEqual(status['unique_scaffolds_written'],3)
                self.assertEqual(status['duplicate_rows_skipped'],len(records)-3)
                self.assertFalse(Path(str(path)+'.partial').exists())

    def test_id_above_32_bit_and_both_bitmap_boundaries(self):
        maximum=4530943981
        records=[(i,str(i),100,'ERZ1',5.0) for i in [0,63,64,4294967296,maximum,0,maximum]]
        with tempfile.TemporaryDirectory() as tmp:
            result,path,status,_=self.run_extract(Path(tmp),records,maximum=maximum)
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(pq.read_table(path)['contig_id'].to_pylist(),[0,63,64,4294967296,maximum])
            self.assertEqual(status['unique_scaffolds_written'],5)

    def test_same_scan_protein_links_preserve_all_occurrences(self):
        records=[(3,'a',100,'ERZ1',5.0),(1,'b',200,'ERZ2',4.1),
                 (3,'different',500,'ERZ3',4.1),(1,'b',200,'ERZ2',4.1)]
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            result,path,status,_=self.run_extract(root,records,links=True,protein_ids=[7,7,7,8])
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(pq.read_table(root/'links.parquet').to_pylist(),
                [dict(protein_id=p,contig_id=c) for p,c in [(7,3),(7,1),(7,3),(8,1)]])
            self.assertEqual(pq.read_table(path)['contig_id'].to_pylist(),[3,1])
            self.assertEqual(status['protein_link_rows_written'],4)

    def test_invalid_ids_do_not_publish_completed_output(self):
        for bad in [None,-1,101]:
            with tempfile.TemporaryDirectory() as tmp:
                result,path,status,_=self.run_extract(Path(tmp),[(1,'ok',100,'ERZ1',5.0),(bad,'bad',100,'ERZ1',5.0)])
                self.assertNotEqual(result.returncode,0)
                self.assertFalse(path.exists());self.assertEqual(status['state'],'failed')

    def test_explicit_pilot_scope_and_existing_output_protection(self):
        records=[(i,str(i),100,'ERZ1',5.0) for i in range(20)]
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            result,path,status,_=self.run_extract(root,records,limit=1)
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(status['source_rows_processed'],7)
            before=path.read_bytes()
            result,_,_,_=self.run_extract(root,records,limit=1)
            self.assertNotEqual(result.returncode,0)
            self.assertEqual(before,path.read_bytes())

    def test_parallel_sorted_tables_and_thousands_of_source_independent_lookups(self):
        from scripts.deepclust.providers.mgnify.mgnify_first_scaffolds import build
        from scripts.deepclust.providers.mgnify.mgnify_global_index import identity
        from scripts.deepclust.providers.mgnify.mgnify_scaffold_index import ScaffoldIndex
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.parquet';binary=Path(os.environ['MGNIFY_FIRST_SCAFFOLDS_BINARY'])
            records=[dict(protein_id=p,contig_id=p%23,contig_name='scaf'+str(p%23),contig_length=100+p%23,
                          assembly_accession='ERZ'+str(p),pipeline_version=5.0) for p in range(3500,0,-1)]
            records+=records[:10]
            pq.write_table(pa.Table.from_pylist(records),source,row_group_size=127)
            cfg=dict(input=str(source),index=str(root/'index'),binary=str(binary),source_identity=identity(source),
                binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),minimum_id=0,maximum_id=22,
                threads=4,batch_rows=55,output_group_rows=2048,zstd_level=3,progress_seconds=1,source_group_limit=0,
                expected_rows=len(records),sort_memory_per_table='256MB',sort_threads_per_table=2,max_sort_files_per_table=32)
            receipt=build(cfg)
            self.assertEqual(receipt['counts'],{'scaffolds':23,'links':3510})
            index_root=Path(cfg['index'])
            self.assertFalse(list(index_root.glob('*.first.parquet')))
            self.assertEqual(pq.read_table(index_root/'scaffolds.parquet')['contig_id'].to_pylist(),list(range(23)))
            pairs=pq.read_table(index_root/'links.parquet').to_pylist()
            self.assertEqual([(r['protein_id'],r['contig_id']) for r in pairs],sorted((r['protein_id'],r['contig_id']) for r in records))
            # A completed stage can be reused without rewriting its output.
            before=(index_root/'scaffolds.parquet').stat().st_mtime_ns
            build(cfg)
            self.assertEqual(before,(index_root/'scaffolds.parquet').stat().st_mtime_ns)
            source.unlink()
            first={}
            for r in records:first.setdefault(r['contig_id'],r['assembly_accession'])
            got,stats=ScaffoldIndex(index_root).lookup([*range(1,3501),9999])
            self.assertEqual(stats['source_metadata_blocks_read'],0)
            for protein in range(1,3501):
                self.assertEqual(len(got[protein]),1)
                self.assertEqual(got[protein][0]['assembly_accession'],first[protein%23])
            self.assertEqual(got[9999],[])


if __name__=='__main__':unittest.main()
