"""A shard hold is insufficient: validate receipts and bytes before publication."""
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('shards', Path(__file__).parents[1] / 'scripts/deepclust/search/search_diamond_shards.py')
shards = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shards)


class ShardMergeTests(unittest.TestCase):
    def fixture(self, root):
        volumes = [{'prefix': 'volume0'}, {'prefix': 'volume1'}]
        (root / 'manifest.json').write_text(json.dumps({'volumes': volumes, 'created': '2026-01-01T00:00:00+00:00'}))
        for n, volume in enumerate(volumes):
            d = root / ('shard_%02d' % n)
            d.mkdir()
            data = ('q\ts%d\t99\t10\t0\t0\t1\t10\t1\t10\t1e-10\t50\n' % n).encode()
            (d / 'hits.tsv').write_bytes(data)
            (d / 'complete.json').write_text(json.dumps(dict(status='complete', volume=volume,
                alignment_rows=1, sha256=hashlib.sha256(data).hexdigest(), task=n+1,
                hostname='fixture', elapsed_seconds=2.0, started='2026-01-01T00:00:01+00:00',
                finished='2026-01-01T00:00:03+00:00')))

    def test_merge_retains_both_shards_and_checks_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fixture(root)
            shards.merge(root)
            self.assertEqual(len((root / 'diamond.tsv').read_text().splitlines()), 2)
            summary = json.loads((root / 'summary.json').read_text())
            self.assertEqual(summary['alignment_rows'], 2)
            self.assertEqual(summary['distinct_subjects'], 2)

    def test_modified_output_is_not_published(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fixture(root)
            p = root / 'shard_01/hits.tsv'
            p.write_bytes(p.read_bytes().replace(b'99', b'98'))
            with self.assertRaisesRegex(RuntimeError, 'checksum/count'):
                shards.merge(root)
            self.assertFalse((root / 'diamond.tsv').exists())

    def test_failed_task_receipt_is_not_accepted(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fixture(root)
            p = root / 'shard_00/complete.json'
            receipt = json.loads(p.read_text())
            receipt['status'] = 'failed'
            p.write_text(json.dumps(receipt))
            with self.assertRaisesRegex(RuntimeError, 'Incomplete'):
                shards.merge(root)
            self.assertFalse((root / 'diamond.tsv').exists())

class CoverageTests(ShardMergeTests):
    def add_coverage(self,root):
        manifest=json.loads((root/'manifest.json').read_text());manifest['columns']=shards.COLUMNS;(root/'manifest.json').write_text(json.dumps(manifest))
        for n,extra in enumerate(['20\t10\t50\t100','20\t20\t50\t50']):
            work=root/('shard_%02d'%n);data=(work/'hits.tsv').read_bytes().rstrip(b'\n')+b'\t'+extra.encode()+b'\n';(work/'hits.tsv').write_bytes(data)
            receipt=json.loads((work/'complete.json').read_text());receipt['sha256']=hashlib.sha256(data).hexdigest();(work/'complete.json').write_text(json.dumps(receipt))

    def test_mandatory_fields_are_added_even_to_legacy_config(self):
        self.assertEqual(shards.output_columns({'columns':shards.BLAST_COLUMNS}),shards.COLUMNS)
        self.assertEqual(shards.output_columns({}),shards.COLUMNS)

    def test_partial_coverage_rows_are_retained_and_summarized(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);self.fixture(root);self.add_coverage(root);shards.merge(root)
            summary=json.loads((root/'summary.json').read_text());coverage=summary['coverage']
            self.assertEqual(summary['alignment_rows'],2)
            self.assertEqual(coverage['query']['median_percent'],50)
            self.assertEqual(coverage['subject']['median_percent'],75)
            self.assertEqual(coverage['full_coordinate_coverage'],dict(query_hsps=0,subject_hsps=1,both_hsps=0))
            self.assertEqual((root/'diamond.with_headers.tsv').read_text().splitlines()[0].split('\t'),shards.COLUMNS)
            self.assertTrue(all(len(r.split('\t'))==16 for r in (root/'diamond.tsv').read_text().splitlines()))

    def test_invalid_coverage_is_not_published(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);self.fixture(root);self.add_coverage(root)
            p=root/'shard_00/hits.tsv';data=p.read_bytes().replace(b'\t50\t100\n',b'\t101\t100\n');p.write_bytes(data)
            r=root/'shard_00/complete.json';receipt=json.loads(r.read_text());receipt['sha256']=hashlib.sha256(data).hexdigest();r.write_text(json.dumps(receipt))
            with self.assertRaisesRegex(RuntimeError,'coverage percentage'):shards.merge(root)
            self.assertFalse((root/'diamond.tsv').exists())


class NestedAliasTests(unittest.TestCase):
    def test_nested_aliases_expand_all_physical_volumes_in_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'part').mkdir()
            (root/'master.pal').write_text('DBLIST "part/db"\n')
            (root/'part/db.pal').write_text('DBLIST db.00 db.01\n')
            for volume in ['db.00','db.01']:
                for ext in ['.pin','.phr','.psq']:(root/'part'/(volume+ext)).touch()
            self.assertEqual(shards.leaf_volumes(root/'master'),[str(root/'part/db.00'),str(root/'part/db.01')])
            (root/'master.pal').write_text('DBLIST part/db part/db\n')
            with self.assertRaisesRegex(ValueError,'Duplicate'):shards.leaf_volumes(root/'master')
            (root/'part/db.pal').write_text('DBLIST ../master\n')
            with self.assertRaisesRegex(ValueError,'Cyclic'):shards.leaf_volumes(root/'master')

    def test_incomplete_volume_and_invalid_concurrency_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError,'Incomplete'):shards.leaf_volumes(Path(tmp)/'missing')
        self.assertEqual(shards.parallel_tasks({'max_parallel_jobs':100},896),100)
        self.assertEqual(shards.parallel_tasks({'max_parallel_jobs':100},53),53)
        with self.assertRaises(ValueError):shards.parallel_tasks({'max_parallel_jobs':0},896)


class UniformRunTests(unittest.TestCase):
    def fixture(self, root):
        manifest=dict(run_protocol='uniform-v1',volumes=[dict(prefix='volume0')],threads=8,
            full_database_letters=1000000,columns=shards.COLUMNS,runner_sha256='runner',diamond_sha256='diamond',
            search_settings=dict(sensitivity='very-sensitive',evalue=0.01,max_target_seqs=0,
                                 max_hsps=0,block_size=0.5,index_chunks=4,no_ranking=True))
        (root/'manifest.json').write_text(json.dumps(manifest))
        command=shards.search_command(root,manifest,manifest['volumes'][0],root/'tmp')
        command+=['--out',str(root/'shard_00/hits.partial.tsv'),'--outfmt','6']+manifest['columns']
        receipt=dict(origin='fresh_shard_search',manifest_sha256=hashlib.sha256((root/'manifest.json').read_bytes()).hexdigest(),
                     runner_sha256='runner',diamond_sha256='diamond',command=command)
        return manifest,receipt

    def test_uniform_command_includes_ranking_setting(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);manifest,receipt=self.fixture(root)
            self.assertIn('--no-ranking',receipt['command'])
            shards.validate_run_receipt(root,manifest,receipt,0)
            receipt['command'].remove('--no-ranking')
            with self.assertRaisesRegex(RuntimeError,'settings differ'):
                shards.validate_run_receipt(root,manifest,receipt,0)

    def test_imported_receipt_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);manifest,receipt=self.fixture(root)
            receipt['manifest_sha256']='different run'
            with self.assertRaisesRegex(RuntimeError,'fresh uniform run'):
                shards.validate_run_receipt(root,manifest,receipt,0)

    def test_ranking_setting_cannot_be_implicit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);manifest,receipt=self.fixture(root)
            del manifest['search_settings']['no_ranking']
            with self.assertRaisesRegex(ValueError,'explicitly'):
                shards.search_command(root,manifest,manifest['volumes'][0],root/'tmp')
