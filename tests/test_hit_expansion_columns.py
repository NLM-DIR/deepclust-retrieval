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

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
spec=importlib.util.spec_from_file_location('expand_hits',Path(__file__).resolve().parents[1]/'scripts/deepclust/LOGAN.expand_diamond_hit_clusters.py')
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
