"""Two-table SQLite conversion, deduplication and safe source retirement."""
import hashlib
import json
import math
import os
from pathlib import Path
import sqlite3
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import pyarrow as pa
import pyarrow.parquet as pq
from scripts.deepclust.providers.mgnify.mgnify_sqlite_index import build, SQLiteIndex
from scripts.deepclust.providers.mgnify.mgnify_global_index import identity

@unittest.skipUnless(os.environ.get('MGNIFY_SQLITE_BINARY'), 'Supply compiled SQLite importer')
class SQLiteTests(unittest.TestCase):
    def prepare(self, root, pairs=None):
        source=root/'source'; source.mkdir()
        schema=pa.schema([('contig_id',pa.int64()),('contig_name',pa.string()),('contig_length',pa.int64()),('assembly_accession',pa.string()),('pipeline_version',pa.float32())])
        rows=[dict(contig_id=i,contig_name='name'+str(i),contig_length=100+i,assembly_accession='ERZ1',pipeline_version=5.0) for i in range(3)]
        rows[1].update(contig_name=None,pipeline_version=float('nan'))
        pq.write_table(pa.Table.from_pylist(rows,schema=schema),source/'scaffolds.parquet',row_group_size=2)
        if pairs is None:pairs=[(i,c) for i in range(3000) for c in (0,0,1,2)]
        pq.write_table(pa.table({'protein_id':pa.array([p for p,c in pairs],type=pa.int64()),'contig_id':pa.array([c for p,c in pairs],type=pa.int64())}),source/'links.parquet',row_group_size=3)
        receipt=dict(schema='mgnify_first_scaffold_routes_v1',status='complete',scope='full_release',source={'fixture':True},counts={'scaffolds':3,'links':len(pairs)},tables={n:identity(source/(n+'.parquet')) for n in ['scaffolds','links']})
        (source/'complete.json').write_text(json.dumps(receipt))
        ids=root/'ids.json';ids.write_text(json.dumps({'sample_ids':sorted(set(p for p,c in pairs))}))
        binary=Path(os.environ['MGNIFY_SQLITE_BINARY'])
        return dict(source_index=str(source),index=str(root/'result'),scratch=str(root/'scratch'),binary=str(binary),binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),minimum_id=0,maximum_id=2,batch_rows=2,page_size=4096,build_cache_kib=4096,progress_seconds=1,copy_buffer_bytes=65536,sample_ids_file=str(ids),validation_proteins=3,lookup_cache_kib=4096,benchmark_sizes=[1],benchmark_repeats=1,delete_source_parquet=True)

    def test_dedup_batch_lookup_and_validated_deletion(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.prepare(root);receipt=build(cfg)
            self.assertEqual(receipt['counts'],{'scaffolds':3,'links':9000})
            self.assertEqual(receipt['duplicates_removed'],3000)
            index=SQLiteIndex(cfg['index']);found,stats=index.lookup(range(3000))
            self.assertEqual(stats['returned_links'],9000)
            self.assertTrue(all([r['contig_id'] for r in rows]==[0,1,2] for rows in found.values()))
            self.assertTrue(math.isnan(found[0][1]['pipeline_version']))
            tables=index.connection.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name").fetchall()
            self.assertEqual([r[0] for r in tables],['links','scaffolds']);index.close()
            from scripts.deepclust.retrieval import metadata_mapping
            client=SimpleNamespace()
            settings={'sqlite_index':cfg['index'],'sqlite_cache_kib':4096}
            found=metadata_mapping.mgnify(['Mgnify_MGYP000000000001'],settings,client,{},
                {'mgnify_bulk_mapping.py':{'RELEASE':'fixture'}})
            self.assertEqual(len(found['Mgnify_MGYP000000000001']['records']),2)
            client._mgnify_index.close()

            self.assertFalse((root/'source/links.parquet').exists())
            self.assertFalse((root/'source/scaffolds.parquet').exists())
            self.assertFalse((root/'scratch/mgnify.sqlite').exists())
            self.assertTrue((root/'result/parquet_retirement.json').exists())

    def test_validation_failure_preserves_sources_and_hides_completion(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.prepare(root,[(1,0)])
            with patch('scripts.deepclust.providers.mgnify.mgnify_sqlite_index.benchmark',side_effect=ValueError('injected validation failure')):
                with self.assertRaisesRegex(ValueError,'injected'):build(cfg)
            self.assertFalse((root/'result/complete.json').exists())
            self.assertTrue((root/'source/links.parquet').exists())
            self.assertTrue((root/'source/scaffolds.parquet').exists())

    def test_unsorted_links_rejected_without_retirement(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.prepare(root,[(2,0),(1,1)])
            with self.assertRaises(subprocess.CalledProcessError):build(cfg)
            self.assertFalse((root/'result/complete.json').exists())
            self.assertTrue((root/'source/links.parquet').exists())

    def test_missing_scaffold_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.prepare(root,[(1,3)]);cfg['maximum_id']=3
            with self.assertRaises(subprocess.CalledProcessError):build(cfg)
            self.assertTrue((root/'source/links.parquet').exists())

    def test_large_protein_ids_and_changed_database(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.prepare(root,[(11140256432,0),(11140256432,0)])
            build(cfg);index=SQLiteIndex(cfg['index'])
            self.assertEqual(len(index.lookup([11140256432])[0][11140256432]),1);index.close()
            with (root/'result/mgnify.sqlite').open('ab') as f:f.write(b'changed')
            with self.assertRaisesRegex(ValueError,'changed'):SQLiteIndex(cfg['index'])
