"""Count cluster members once despite model overlap; verify unindexed IDs in Parquet."""
import json
from pathlib import Path
import tempfile
import unittest
import pyarrow as pa
import pyarrow.parquet as pq
from scripts.deepclust.hmm.plan_hmm_cluster_members import census,hit_ids

class ClusterMemberTests(unittest.TestCase):
    def fixture(self,root):
        run=root/'run';run.mkdir()
        (run/'manifest.json').write_text(json.dumps({'volumes':[{}]}))
        def line(model,protein):return f'{model} - {protein} - 1e-8 40 0 1e-8 40 0 1 1 0 0 1 1 1 1 desc\n'
        (run/'shard_001.complete.json').write_text('{}')
        (run/'shard_001.hits.hmmscan.tbl').write_text(line('m1','A')+line('m2','A')+line('m1','C')+line('m1','M'))
        seq=root/'seq.parquet';index=root/'index.parquet'
        pq.write_table(pa.table({'f0':['a1','a2','a3','c1','c2'],'f1':['AAA']*5,'f2':['A']*3+['C']*2}),seq,row_group_size=2)
        pq.write_table(pa.table({'CLUSTER':['A'],'NMEMBER':['3'],'RowGroup':['0,1']}),index)
        return dict(output=str(root/'result'),representative_run=str(run),checkpoint_root=None,sequences=str(seq),cluster_index=str(index),threads=2,memory_limit='256MB',pilot_minimum_members=1,pilot_maximum_members=10,progress_groups=1)
    def test_model_overlap_and_unindexed_nonsingleton_and_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);r=census(self.fixture(root))
            self.assertEqual(r['hit_rows'],4);self.assertEqual(r['distinct_representatives'],3)
            self.assertEqual(r['indexed_member_rows'],3);self.assertEqual(r['unindexed_member_rows'],2)
            self.assertEqual(r['total_cluster_member_records'],5)
            self.assertEqual(r['unresolved_representatives'],['M']);self.assertEqual(r['singleton_clusters'],0)
            self.assertEqual(r['pilot']['cluster_id'],'A')
            self.assertEqual(len((root/'result/pilot_hits.tsv').read_text().splitlines()),3)
            self.assertFalse(list(root.rglob('*.faa')))
    def test_torn_tail_and_checkpoint_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.fixture(root);run=Path(cfg['representative_run'])
            (run/'shard_001.complete.json').unlink();checkpoint=root/'checkpoint';attempt=checkpoint/'shard_001';attempt.mkdir(parents=True)
            (attempt/'checkpoint.json').write_text('{}')
            lines=(run/'shard_001.hits.hmmscan.tbl').read_text().splitlines(keepends=True)
            (attempt/'prefix.hits.tbl').write_text(''.join(lines[:2]))
            (attempt/'suffix.hits.partial').write_text(lines[2]+'torn incomplete')
            ids,count,sources,_=hit_ids(run,checkpoint)
            self.assertEqual(ids,['A','C']);self.assertEqual(count,3)
            self.assertEqual(len(sources),2);self.assertTrue(all(s['kind']=='continuation' for s in sources))
    def test_duplicate_index_key_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg=self.fixture(Path(tmp));pq.write_table(pa.table({'CLUSTER':['A','A'],'NMEMBER':['3','3'],'RowGroup':['0,1','0,1']}),cfg['cluster_index'])
            with self.assertRaisesRegex(ValueError,'Duplicate cluster'):census(cfg)

    def test_followup_requires_file_count_approval_before_preparation(self):
        from unittest.mock import patch
        from scripts.deepclust.hmm.plan_hmm_cluster_members import followup
        from scripts.deepclust.search.search_hmm_shards import sha
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source';source.mkdir();out=root/'out';out.mkdir()
            hits=source/'hits.tsv';hits.write_text('fixture')
            (source/'summary.json').write_text(json.dumps({'status':'complete','shards':0,'outputs':{'hits':{'sha256':sha(hits)}}}))
            (source/'manifest.json').write_text(json.dumps({'volumes':[],'frozen_files':{},'config':{'engine':'hmmscan','length_limit':100000}}))
            plan=dict(status='planned',hits_sha256=sha(hits),targets=[str(i) for i in range(50)],tasks=[[str(i)] for i in range(50)],expected={str(i):2 for i in range(50)},task_estimated_member_rows=[2]*50)
            (out/'member_plan.json').write_text(json.dumps(plan))
            control=root/'control.json';control.write_text(json.dumps({'tasks':50,'submit':True,'file_count_explicitly_approved':False}))
            cfg=dict(output=str(out),representative_run=str(source),control=str(control),sequences='fixture',cluster_index='fixture',parquet_threads=1,parquet_memory_limit='1GB',scan_overrides={'model_storage':{'mode':'node_local'},'scheduler':{'max_parallel_jobs':50}})
            with patch('scripts.deepclust.search.search_hmm_shards.prepare_parquet') as prepare,patch('scripts.deepclust.search.search_hmm_shards.submit') as submit:
                result=followup(cfg)
                self.assertEqual(result['stage'],'prepared_not_submitted')
                self.assertEqual(result['estimated_file_count'],1089)
                prepare.assert_not_called();submit.assert_not_called()
            self.assertFalse((out/'run').exists())

    def test_direct_audit_detects_incorrect_index_size(self):
        from scripts.deepclust.hmm.plan_hmm_cluster_members import audit,selected_cluster_counts
        column=pa.chunked_array([pa.array(['A','A','B']).dictionary_encode(),pa.array(['C','A']).dictionary_encode()])
        self.assertEqual(selected_cluster_counts(column,['A','C']),{'A':3,'C':1})
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.fixture(root);counts=root/'counts.parquet'
            pq.write_table(pa.table({'cluster_id':['A','C'],'members':[4,2]}),counts)
            result=audit(dict(output=str(root/'audit'),count_table=str(counts),sequences=cfg['sequences'],threads=2,progress_groups=1))
            self.assertEqual(result['expected_member_rows'],6)
            self.assertEqual(result['actual_member_rows'],5)
            self.assertEqual(result['mismatched_clusters'],1);self.assertFalse(result['verified_exact_match'])
            self.assertEqual(pq.read_table(root/'audit/count_discrepancies.parquet').to_pylist(),[{'cluster_id':'A','expected_rows':4,'actual_rows':3}])

    def test_followup_waits_without_submitting_incomplete_representatives(self):
        from unittest.mock import patch
        from scripts.deepclust.hmm.plan_hmm_cluster_members import followup
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source';source.mkdir()
            (source/'manifest.json').write_text(json.dumps({'volumes':[{}],'frozen_files':{}}))
            cfg=dict(output=str(root/'out'),representative_run=str(source),wait_timeout_seconds=0,poll_seconds=0)
            with patch('scripts.deepclust.search.search_hmm_shards.prepare_parquet') as prepare,patch('scripts.deepclust.search.search_hmm_shards.submit') as submit:
                with self.assertRaises(TimeoutError):followup(cfg)
                prepare.assert_not_called();submit.assert_not_called()
            self.assertEqual(json.loads((root/'out/followup.status.json').read_text())['completed_shards'],0)
