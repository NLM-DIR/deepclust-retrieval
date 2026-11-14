import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock

import pyarrow as pa
import pyarrow.parquet as pq
from scripts.deepclust.providers.mgnify import mgnify_global_index as g


def row(protein,n):
    return dict(protein_id=protein,occurrence_id=n,contig_id=100+n,contig_name='contig_'+str(n),
                contig_length=1000+n,assembly_accession='ERZ'+str(n),pipeline_version=5.0)


class GlobalIndexTests(unittest.TestCase):
    def test_benchmark_checks_rows_and_negative_control(self):
        from scripts.deepclust.providers.mgnify.benchmark_mgnify_index import benchmark
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg,_=self.fixture(root)
            with contextlib.redirect_stdout(io.StringIO()):g.build(cfg)
            report=benchmark(dict(index=cfg['index'],metadata_file=cfg['metadata_file'],
                output=str(root/'benchmark.json'),sample_groups=20,ids_per_group=5,
                batch_sizes=[1,50],repeats=2,poll_seconds=.01,wait_timeout_seconds=1))
            self.assertEqual(report['status'],'complete')
            self.assertEqual(len(report['measurements']),4)
            self.assertGreater(report['validated_returned_rows'],50)
            self.assertEqual(report['negative_control'],103)

    def fixture(self,root):
        path=root/'metadata.parquet'
        records=[row((i*7)%103,i) for i in range(6001)]
        pq.write_table(pa.Table.from_pylist(records),path,row_group_size=127)
        cfg=dict(metadata_file=str(path),index=str(root/'index.parquet'),temporary_directory=str(root/'scratch'),
            memory_limit='256MB',threads=2,max_temp_directory_size='1GB',minimum_free_bytes=0,
            max_files=32,progress_seconds=.1,row_group_size=2048,compression='ZSTD')
        return cfg,records

    def test_complete_all_occurrences_exact_lookup_and_row_conservation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg,records=self.fixture(root)
            with contextlib.redirect_stdout(io.StringIO()):result=g.build(cfg)
            self.assertEqual(result['source_rows'],len(records))
            self.assertEqual(result['index_pairs'],len({(r['protein_id'],i//127) for i,r in enumerate(records)}))
            self.assertEqual(pq.ParquetFile(cfg['index']).schema_arrow.names,['packed_location'])
            index=g.GlobalIndex(cfg['index'],cfg['metadata_file'])
            selected,stats=index.lookup([1,77,200])
            for p in (1,77):
                self.assertEqual({r['occurrence_id'] for r in selected[p]},
                                 {r['occurrence_id'] for r in records if r['protein_id']==p})
                for r in selected[p]:
                    self.assertEqual(r['protein_id'],records[r['source_row']]['protein_id'])
                    self.assertEqual(r['contig_length'],records[r['source_row']]['contig_length'])
            self.assertEqual(selected[200],[])
            self.assertLess(stats['index_row_groups_read'],index.parquet.num_row_groups)
            before=Path(cfg['index']).stat().st_mtime_ns
            with contextlib.redirect_stdout(io.StringIO()):g.build(cfg)
            self.assertEqual(before,Path(cfg['index']).stat().st_mtime_ns)
            self.assertLess(len(list(root.rglob('*'))),15)

    def test_changed_source_and_incomplete_index_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg,records=self.fixture(root)
            with self.assertRaisesRegex(Exception,'not_ready'):g.GlobalIndex(cfg['index'],cfg['metadata_file'])
            with contextlib.redirect_stdout(io.StringIO()):g.build(cfg)
            pq.write_table(pa.Table.from_pylist(records+[row(200,99999)]),cfg['metadata_file'])
            with self.assertRaisesRegex(ValueError,'different metadata'):g.GlobalIndex(cfg['index'],cfg['metadata_file'])

    def test_batch_metadata_adapter_uses_index_without_http_or_full_scan(self):
        from scripts.deepclust.retrieval import metadata_mapping as m
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg,records=self.fixture(root)
            with contextlib.redirect_stdout(io.StringIO()):g.build(cfg)
            client=type('Client',(),{})();client.json=Mock(side_effect=AssertionError('No HTTP expected'))
            settings=dict(global_index=cfg['index'],metadata_parquet=cfg['metadata_file'])
            proteins=['Mgnify_MGYP000000000001','Mgnify_MGYP000000000200']
            with contextlib.redirect_stdout(io.StringIO()):
                value=m.mgnify(proteins,settings,client,{},m._load('source_releases.json'))
            self.assertEqual(value[proteins[0]]['status'],'mapped')
            self.assertTrue(value[proteins[0]]['complete'])
            self.assertEqual(value[proteins[1]]['reason'],'not_present_in_pinned_release')
            self.assertTrue(value[proteins[1]]['complete']);client.json.assert_not_called()

if __name__=='__main__':unittest.main()
