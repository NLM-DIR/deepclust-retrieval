import gc
import contextlib
from collections import Counter
import io
import json
import hashlib
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

import pyarrow as pa
import pyarrow.parquet as pq
from scripts.deepclust.providers.mgnify import mgnify_scaffold_index as index


def row(protein,contig,assembly='ERZ1',version=5.0,length=1000):
    contig_id=int.from_bytes(hashlib.sha256(str((contig,assembly,version)).encode()).digest()[:7],'little')
    return dict(protein_id=protein,contig_id=contig_id,contig_name=contig,contig_length=length,
                assembly_accession=assembly,pipeline_version=version)


class ScaffoldIndexTests(unittest.TestCase):
    def fixture(self,root,records=None,groups=None):
        records=records or ([row(7,'scaffold_'+str(i)) for i in range(4500)] +
                           [row(i,'shared','ERZ2') for i in range(100,3101)] +
                           [row(8,'shared','ERZ2'),row(8,'shared','ERZ2'),row(8,'other','ERZ3',4.1)])
        source=root/'source.parquet';pq.write_table(pa.Table.from_pylist(records),source,row_group_size=127)
        cfg=dict(metadata_file=str(source),index=str(root/'index'),temporary_directory=str(root/'scratch'),
                 build_order=['scaffolds','links'],memory_limit='256MB',threads=2,max_temp_directory_size='1GB',minimum_free_bytes=0,
                 column_encoding={'links': {'protein_id': 'DELTA_BINARY_PACKED', 'contig_id': 'DELTA_BINARY_PACKED'}, 'scaffolds': {'contig_id': 'DELTA_BINARY_PACKED', 'contig_name': 'DELTA_BYTE_ARRAY', 'contig_length': 'DELTA_BINARY_PACKED', 'assembly_accession': 'DELTA_BYTE_ARRAY', 'pipeline_version': 'BYTE_STREAM_SPLIT'}},conflict_policy='most_frequent_then_lexical_first',max_files=32,progress_seconds=.1,row_group_size=2048,stream_batch_size=2048,compression='ZSTD',
                 maximum_output_bytes=10000000,maximum_working_bytes=100000000,source_row_groups=groups)
        with contextlib.redirect_stdout(io.StringIO()):receipt=index.build(cfg)
        return cfg,records,receipt

    def test_thousands_of_ids_and_cross_block_duplicates_without_source_reads(self):
        tmp = self.enterContext(tempfile.TemporaryDirectory())
        self.addCleanup(gc.collect)
        cfg,records,receipt=self.fixture(Path(tmp))
        self.assertEqual(receipt['source_rows'],len(records))
        self.assertEqual(receipt['counts']['links'],len({(r['protein_id'],r['contig_id']) for r in records}))
        for name,cols in index.TABLES.items():
            self.assertEqual(pq.ParquetFile(Path(cfg['index'])/(name+'.parquet')).schema_arrow.names,cols)
        fields=['protein_id',*index.TABLES['scaffolds']]
        Path(cfg['metadata_file']).rename(Path(tmp)/'source_unavailable.parquet')
        reader=index.ScaffoldIndex(cfg['index'])
        wanted=[7,8,*range(100,3101),99999]
        result,stats=reader.lookup(wanted)
        for p in wanted:
            self.assertEqual(Counter(tuple(r[c] for c in fields) for r in result[p]),
                Counter({tuple(r[c] for c in fields) for r in records if r['protein_id']==p}))
        self.assertEqual(stats['source_metadata_blocks_read'],0)
        self.assertEqual(result[99999],[])
        self.assertLess(len(list(Path(tmp).rglob('*'))),20)

    def test_deduplicated_assembly_plan_preserves_proteins_and_missing_routes(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg,_,_=self.fixture(Path(tmp),[row(1,'same'),row(1,'same'),row(2,'same'),
                row(3,'another','ERZ2',4.1),row(4,'unroutable',None)])
            plan=index.ScaffoldIndex(cfg['index']).scaffold_plan([1,2,3,4,999])
            self.assertEqual(plan['unique_scaffold_requests'],2)
            self.assertEqual(plan['groups'][0]['scaffolds'][0]['protein_ids'],[1,2])
            self.assertEqual(len(plan['groups']),2)
            issues=[json.loads(s) for s in (Path(cfg['index'])/'scaffold_attribute_problems.jsonl').read_text().splitlines()]
            self.assertEqual(len(issues),1)
            self.assertEqual(issues[0]['kind'],'invalid_attributes')
            self.assertIn('missing_assembly_accession',issues[0]['reasons'])
            self.assertEqual({r['reason'] for r in plan['unresolved']},
                             {'incomplete_scaffold_route','not_present_in_pinned_release'})

    def test_conflict_frequency_and_tie_are_logged_not_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            records=[row(1,'same',length=10)]*2500+[row(2,'same',length=20)]*3000
            records += [row(3,'tie',length=30),row(4,'tie',length=40)]
            cfg,_,receipt=self.fixture(Path(tmp),records)
            self.assertEqual(receipt['scaffold_conflicts'],2)
            got=index.ScaffoldIndex(cfg['index']).lookup([1,2,3,4])[0]
            self.assertEqual(got[1][0]['contig_length'],20)
            self.assertEqual(got[3][0]['contig_length'],30)
            logs=[json.loads(line) for line in (Path(cfg['index'])/'scaffold_attribute_problems.jsonl').read_text().splitlines()]
            self.assertEqual(len(logs),2)
            self.assertEqual(sorted(sum(v['votes'] for v in r['alternatives']) for r in logs),[2,5500])

    def test_invalid_attributes_are_logged_and_retained(self):
        with tempfile.TemporaryDirectory() as tmp:
            records=[row(1,'valid'),row(2,'  ',None,float('nan'),0),
                     row(3,None,'  ',None,None)]
            cfg,_,receipt=self.fixture(Path(tmp),records)
            self.assertEqual(receipt['scaffold_attribute_problems'],2)
            self.assertEqual(set(receipt['attribute_counts'].values()),{2})
            issues=[json.loads(s) for s in (Path(cfg['index'])/'scaffold_attribute_problems.jsonl').read_text().splitlines()]
            self.assertEqual(len(issues),2)
            self.assertTrue(all(r['kind']=='invalid_attributes' and len(r['reasons'])==4 for r in issues))
            got=index.ScaffoldIndex(cfg['index']).lookup([1,2,3])[0]
            self.assertTrue(all(len(got[p])==1 for p in (1,2,3)))
            self.assertEqual(got[2][0]['contig_length'],0)
            self.assertIsNone(got[3][0]['contig_name'])

    def test_completion_scope_integrity_and_reuse(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            with self.assertRaisesRegex(Exception,'not_ready'):index.ScaffoldIndex(root/'absent')
            cfg,_,_=self.fixture(root,groups=[0,1])
            with self.assertRaisesRegex(ValueError,'Pilot'):index.ScaffoldIndex(cfg['index'])
            self.assertTrue(index.ScaffoldIndex(cfg['index'],allow_pilot=True).lookup([7])[0][7])
            links=Path(cfg['index'])/'links.parquet'
            before=links.stat().st_mtime_ns
            index.build(cfg);self.assertEqual(links.stat().st_mtime_ns,before)
            with links.open('ab') as f:f.write(b'bad')
            with self.assertRaises(ValueError):index.ScaffoldIndex(cfg['index'],allow_pilot=True)

    def test_metadata_adapter_no_source_parquet_or_http(self):
        from scripts.deepclust.retrieval import metadata_mapping as mapping
        tmp = self.enterContext(tempfile.TemporaryDirectory())
        self.addCleanup(gc.collect)
        cfg,_,_=self.fixture(Path(tmp),[row(8,'one'),row(8,'two')])
        Path(cfg['metadata_file']).unlink()
        client=SimpleNamespace(json=Mock(side_effect=AssertionError('No HTTP permitted')))
        settings={'scaffold_index':cfg['index']}
        with contextlib.redirect_stdout(io.StringIO()):
            result=mapping.mgnify(['Mgnify_MGYP000000000008'],settings,client,{},mapping._load('source_releases.json'))
        self.assertEqual(len(result['Mgnify_MGYP000000000008']['records']),2)
        client.json.assert_not_called()

    def test_stage_resume_preserves_completed_scaffolds(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg,_,_=self.fixture(Path(tmp))
            root=Path(cfg['index']);scaffolds=root/'scaffolds.parquet';before=scaffolds.stat().st_mtime_ns
            for name in ('complete.json','links.complete.json','links.parquet'):
                (root/name).unlink()
            with contextlib.redirect_stdout(io.StringIO()):index.build(cfg)
            self.assertEqual(scaffolds.stat().st_mtime_ns,before)
            self.assertTrue(index.ScaffoldIndex(root).lookup([8])[0][8])

    def test_duplicate_scaffold_rows_across_stream_batches_collapse(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg,_,receipt=self.fixture(Path(tmp),[row(7,'same')]*5000+[row(8,'other')])
            self.assertEqual(receipt['counts'],{'links':2,'scaffolds':2})
            self.assertEqual(len(index.ScaffoldIndex(cfg['index']).lookup([7])[0][7]),1)

    def test_normalized_benchmark_without_original_metadata(self):
        from scripts.deepclust.providers.mgnify.benchmark_mgnify_index import benchmark
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg,_,_=self.fixture(root)
            Path(cfg['metadata_file']).unlink()
            (root/'ids.json').write_text(json.dumps({'sample_ids':[7,8,100]}))
            result=benchmark(dict(index_kind='normalized',index=cfg['index'],output=str(root/'benchmark.json'),
                sample_ids_file=str(root/'ids.json'),batch_sizes=[1,3],repeats=2,
                wait_timeout_seconds=1,poll_seconds=.01))
            self.assertEqual(result['status'],'complete')
            self.assertEqual(len(result['measurements']),4)
            self.assertTrue(all(r['source_metadata_blocks_read']==0 for r in result['measurements']))


if __name__=='__main__':unittest.main()
