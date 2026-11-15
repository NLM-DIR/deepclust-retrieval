"""Exhaustive SRC-row counting and exact-run comparison against MGnify mappings."""
import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest
import pyarrow as pa
import pyarrow.parquet as pq
from scripts.deepclust.audit.compare_src_mgnify_runs import compare,sha

class RunComparisonTests(unittest.TestCase):
    def fixture(self,root):
        index=root/'index';(index/'buckets').mkdir(parents=True);buckets=[]
        for name,values in [('00',['SRC_SRR1_1','SRC_SRR1_1','SRC_ERR2_3','NR_X1']),('01',['SRC_SRR1_4','SRC_ERR2_5'])]:
            p=index/'buckets'/(name+'.parquet');pq.write_table(pa.table({'accession':sorted(values)}),p,row_group_size=2);s=p.stat()
            buckets.append(dict(bucket=name,bytes=s.st_size,mtime_ns=s.st_mtime_ns))
        (index/'complete.json').write_text(json.dumps(dict(status='complete',buckets=buckets,source={'fixture':True},rows=6)))
        mapping=root/'mapping.tsv.gz'
        with gzip.open(mapping,'wt',newline='') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(['assembly_accession','run_accession','sample_accessions','pipeline_versions','mapping_status','source_url'])
            for a,r,v in [('ERZ1','SRR1','4.1'),('ERZ2','DRR3','5.0'),('ERZ3','',''),('ERZ4','SRR1','5.0')]:w.writerow([a,r,'',v,'official' if r else 'unresolved','https://example.org/'+a])
        receipt=root/'mapping.json';receipt.write_text(json.dumps(dict(output={'sha256':sha(mapping)},counts=dict(release_erz=4,mapped_assemblies=3,unmapped_assemblies=1,pairs=3,unique_runs=2),source_identity={'fixture':True})))
        return dict(accession_index=str(index),expected_buckets=2,expected_src_rows=5,mgnify_mapping=str(mapping),mgnify_receipt=str(receipt),output=str(root/'out'),workers=2,threads_per_worker=1,memory_per_worker='128MB',example_runs=2)
    def test_exact_sets_row_weights_and_unresolved_scope(self):
        with tempfile.TemporaryDirectory() as tmp:
            r=compare(self.fixture(Path(tmp)))
            self.assertEqual(r['counts'],dict(SRC=2,MGnify=2,shared=1,SRC_only=1,MGnify_only=1))
            self.assertEqual(r['src_protein_rows'],5);self.assertEqual(r['src_rows_on_shared_runs'],3)
            self.assertEqual(r['mgnify_assemblies_with_SRC_run'],2)
            self.assertEqual(r['mgnify_mapping_coverage']['unmapped_assemblies'],1)
            with gzip.open(r['output']['path'],'rt') as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(rows),3);self.assertEqual({x['run_accession'] for x in rows},{'ERR2','SRR1','DRR3'})
    def test_source_row_census_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg=self.fixture(Path(tmp));cfg['expected_src_rows']=6
            with self.assertRaisesRegex(ValueError,'independent full-source census'):compare(cfg)
    def test_changed_mapping_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg=self.fixture(Path(tmp))
            with Path(cfg['mgnify_mapping']).open('ab') as f:f.write(b'x')
            with self.assertRaisesRegex(ValueError,'checksum mismatch'):compare(cfg)
