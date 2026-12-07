"""Explicit hit schemas preserve coverage and duplicate HSPs during expansion."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

import pyarrow as pa
import pyarrow.parquet as pq

spec=importlib.util.spec_from_file_location('expand_hits',Path(__file__).resolve().parents[1]/'scripts/deepclust/search/LOGAN.expand_diamond_hit_clusters.py')
expand_hits=importlib.util.module_from_spec(spec);spec.loader.exec_module(expand_hits)


class ExpansionSchemaTests(unittest.TestCase):
    def fixture(self,root,coverage):
        seq=root/'sequences.parquet';index=root/'index.parquet'
        pq.write_table(pa.table(dict(f0=['member_a','member_b'],f1=['ACGTF','ACDEF'],f2=['clusterA','clusterA'],f3=[0,1])),seq)
        pq.write_table(pa.table(dict(CLUSTER=['clusterA'],NMEMBER=[2],RowGroup=['0'])),index)
        columns=expand_hits.COLUMNS+(['qlen','slen','qcovhsp','scovhsp'] if coverage else [])
        rows=[['q','clusterA','100','10','0','0',str(start),str(start+9),'1','10','1e-10','50']+(['100','10','10','100'] if coverage else []) for start in (1,11)]
        hits=root/'hits.tsv';hits.write_text(''.join('\t'.join(row)+'\n' for row in rows))
        manifest=root/'manifest.json';manifest.write_text(json.dumps(dict(columns=columns)))
        return hits,seq,index,manifest,columns,rows

    def test_all_declared_coverage_columns_survive_expansion(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);hits,seq,index,manifest,columns,rows=self.fixture(root,True);output=root/'expanded.tsv'
            receipt=expand_hits.expand(hits,seq,index,output,threads=1,memory_limit='128MB',hits_manifest=manifest)
            with output.open() as f:result=list(csv.reader(f,delimiter='\t'))
            self.assertEqual(result[0],columns+['cluster_id','member_id','member_sequence'])
            self.assertEqual(len(result)-1,4)
            self.assertEqual([r[:16] for r in result[1:]].count(rows[0]),2)
            self.assertEqual([r[:16] for r in result[1:]].count(rows[1]),2)
            self.assertEqual(receipt['hit_columns'],columns)
            self.assertEqual(receipt['unique_proteins'],2)
            self.assertTrue(all(r[13]=='10' for r in result[1:]))

    def test_legacy_twelve_columns_remain_supported(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);hits,seq,index,manifest,columns,rows=self.fixture(root,False);output=root/'expanded.tsv'
            expand_hits.expand(hits,seq,index,output,threads=1,memory_limit='128MB')
            with output.open() as f:result=list(csv.reader(f,delimiter='\t'))
            self.assertEqual(result[0][:12],expand_hits.COLUMNS)
            self.assertEqual(len(result)-1,4)

    def test_hmmer_fields_preserved_and_fasta_not_multiplied_by_hits(self):
        import gzip
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);hits,seq,index,manifest,_,_=self.fixture(root,False)
            pq.write_table(pa.table(dict(f0=['member_a','member_b'],f1=['ACX*F','ACDEF'],f2=['clusterA','clusterA'],f3=[0,1])),seq)
            hits.write_text('target\tmodel_accession\tsequence_evalue\tsequence_score\nclusterA\tPF03354.22\t1e-10\t50\nclusterA\tPF03354.22\t2e-10\t49\n')
            output=root/'expanded.tsv.gz';fasta=root/'members.faa.gz'
            r=expand_hits.expand(hits,seq,index,output,threads=1,memory_limit='128MB',hits_format='hmmer',fasta_output=fasta)
            self.assertEqual((r['hit_rows'],r['cluster_members'],r['output_rows'],r['fasta']['records']),(2,2,4,2))
            with gzip.open(output,'rt') as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual({r['sequence_score'] for r in rows},{'49','50'})
            self.assertEqual(gzip.open(fasta,'rt').read(),'>member_a cluster_id=clusterA\nACX*F\n>member_b cluster_id=clusterA\nACDEF\n')

    def test_raw_hmmsearch_target_is_expanded_and_descriptions_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);hits,seq,index,_,_,_=self.fixture(root,False)
            hits.write_text('# hmmsearch table\nclusterA - RVT_1 PF00078.34 1e-20 75.0 0.0 1e-20 75.0 0.0 1.0 1 1 0 1 1 1 1 protein description here\n# [ok]\n')
            output=root/'expanded.tsv'
            receipt=expand_hits.expand(hits,seq,index,output,threads=1,memory_limit='128MB',hits_format='hmmsearch')
            with output.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(receipt['cluster_members'],2)
            self.assertEqual({r['target'] for r in rows},{'clusterA'})
            self.assertEqual({r['model'] for r in rows},{'RVT_1'})
            self.assertEqual({r['description'] for r in rows},{'protein description here'})
            self.assertEqual({r['member_id'] for r in rows},{'member_a','member_b'})

    def test_streams_complete_members_without_sequence_files(self):
        import io,contextlib
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);hits,seq,index,manifest,_,_=self.fixture(root,False)
            output=root/'stream';stream=io.StringIO()
            with contextlib.redirect_stdout(stream):
                r=expand_hits.expand(hits,seq,index,output,threads=1,memory_limit='128MB',stream_fasta=True)
            self.assertEqual(stream.getvalue(),'>member_a cluster_id=clusterA\nACGTF\n>member_b cluster_id=clusterA\nACDEF\n')
            self.assertEqual(r['streamed_records'],2);self.assertIsNone(r['output_sha256'])
            self.assertFalse(output.exists());self.assertFalse(Path(str(output)+'.partial').exists())
            self.assertTrue(Path(str(output)+'.json').exists())

    def test_partitioned_stream_covers_each_cluster_once(self):
        import io,contextlib
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);hits=root/'hits.tsv';hits.write_text('target\tmodel_accession\tsequence_evalue\tsequence_score\nA\tPFtest\t1e-9\t50\nB\tPFtest\t1e-8\t45\n')
            seq=root/'seq.parquet';index=root/'index.parquet'
            pq.write_table(pa.table(dict(f0=['a1','a2','b1'],f1=['AAA','XXX','CCC'],f2=['A','A','B'],f3=[0,1,2])),seq,row_group_size=1)
            pq.write_table(pa.table(dict(CLUSTER=['A'],NMEMBER=[2],RowGroup=['0,1'])),index)
            plan=expand_hits.expand(hits,seq,index,root/'plan',threads=1,memory_limit='128MB',hits_format='hmmer',plan_tasks=2)
            self.assertEqual(plan['tasks'],[['A'],['B']]);results=[];combined=''
            for task in (1,2):
                stream=io.StringIO()
                with contextlib.redirect_stdout(stream):
                    r=expand_hits.expand(hits,seq,index,root/str(task),threads=1,memory_limit='128MB',hits_format='hmmer',stream_fasta=True,plan_file=root/'plan.json',plan_task=task)
                combined+=stream.getvalue();results.append(r)
            self.assertEqual(combined.count('>'),3);self.assertIn('XXX',combined)
            self.assertEqual([r['cluster_members'] for r in results],[2,1])
            self.assertFalse(any(root.glob('*.faa')))

    def test_member_weighted_plan_preserves_locality_and_whole_clusters(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);hits=root/'hits.tsv';keys=['A','B','C','D','E'];sizes=[80,5,5,5,5]
            hits.write_text('target\tmodel_accession\tsequence_evalue\tsequence_score\n'+''.join(k+'\tPFtest\t1e-9\t50\n' for k in keys))
            clusters=[k for k,n in zip(keys,sizes) for _ in range(n)]
            seq=root/'seq.parquet';index=root/'index.parquet'
            pq.write_table(pa.table({'f0':[str(i) for i in range(100)],'f1':['AAA']*100,'f2':clusters}),seq,row_group_size=10)
            groups=[','.join(map(str,sorted({i//10 for i,v in enumerate(clusters) if v==k}))) for k in keys]
            pq.write_table(pa.table({'CLUSTER':keys,'NMEMBER':sizes,'RowGroup':groups}),index)
            plan=expand_hits.expand(hits,seq,index,root/'plan',threads=1,memory_limit='128MB',hits_format='hmmer',plan_tasks=2,plan_balance='members')
            self.assertEqual(plan['tasks'],[['A'],['B','C','D','E']])
            self.assertEqual(plan['task_estimated_member_rows'],[80,20])
