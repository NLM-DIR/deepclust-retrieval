"""Coordinate separation must not be confused with missing or partial data."""
import gc
import csv
import json
import gzip
import os
from pathlib import Path
import tempfile
import unittest

from scripts.deepclust.hmm.analyze_model_pair_regions import classify,overlap,run,select


def domain(start,end,env_start=None,env_end=None,length=500):
    return dict(target_start=start,target_end=end,envelope_start=start if env_start is None else env_start,
                envelope_end=end if env_end is None else env_end,target_length=length)


class RegionTests(unittest.TestCase):
    def test_abundant_pair_sampling_is_reproducible_without_replacement(self):
        parent=Path(os.environ['DEEPCLUST_TEST_TMP_ROOT']);parent.mkdir(parents=True,exist_ok=True)
        temp = self.enterContext(tempfile.TemporaryDirectory(dir=parent))
        self.addCleanup(gc.collect)
        root=Path(temp);source=root/'pairs.tsv.gz'
        counts=[('A','B',7),('A','C',2),('B','C',11)]
        with gzip.open(source,'wt') as f:
            f.write('protein_id\tmodel_count\tmodels\n')
            for a,b,n in counts:
                for i in range(n):f.write(f'{a}_{b}_{i}\t2\t{a};{b}\n')
        config=dict(intersections=str(source),min_pair_proteins=3,max_pair_proteins=None,max_proteins_per_pair=3,sample_seed=123)
        record=dict(exact_two_model_pairs=dict(counts=[dict(model_a=a,model_b=b,unique_proteins=n) for a,b,n in counts]))
        out1=root/'one';out2=root/'two';out1.mkdir();out2.mkdir()
        a=select(config,record,out1);b=select(config,record,out2)
        self.assertEqual(a,b);self.assertEqual(len(a['proteins']),6)
        self.assertEqual({r['population'] for r in a['pairs']},{7,11})
        self.assertTrue(all(r['selected']==3 for r in a['pairs']))
        self.assertNotIn(['A','C'],a['proteins'].values())

    def test_inclusive_alignment_overlap(self):
        r=classify('A','B',{'A':[domain(10,20)],'B':[domain(20,30)]})
        self.assertEqual(r['status'],'overlapping_regions');self.assertEqual(r['aligned_overlap_aa'],1)

    def test_disjoint_regions_and_overlapping_envelopes_are_different(self):
        r=classify('A','B',{'A':[domain(10,20,8,22)],'B':[domain(30,40,28,42)]})
        self.assertEqual(r['status'],'separate_regions')
        r=classify('A','B',{'A':[domain(10,20,8,28)],'B':[domain(25,40,24,42)]})
        self.assertEqual(r['status'],'boundary_ambiguous');self.assertEqual(r['envelope_overlap_aa'],5)

    def test_all_domains_and_union_not_only_best_hit(self):
        r=classify('A','B',{'A':[domain(1,20),domain(100,120),domain(100,120)],'B':[domain(110,130)]})
        self.assertEqual(r['status'],'overlapping_regions');self.assertEqual(r['aligned_overlap_aa'],11)
        self.assertEqual(overlap([(1,20),(10,30)],[(15,25)]),11)

    def test_missing_and_inconsistent_domains_not_called_fusion(self):
        self.assertEqual(classify('A','B',{'A':[domain(1,20)]})['status'],'missing_domain_coordinates')
        self.assertEqual(classify('A','B',{'A':[domain(1,20)],'B':[domain(30,40,length=600)]})['status'],'inconsistent_target_lengths')
        self.assertEqual(classify('A','B',{'A':[domain(1,20,5,22)],'B':[domain(30,40)]})['status'],'invalid_coordinates')

    def test_batch_selection_extraction_classification_and_resume(self):
        parent=Path(os.environ['DEEPCLUST_TEST_TMP_ROOT']);parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=parent) as temp:
            root=Path(temp);evidence=root/'evidence.json';intersections=root/'proteins.tsv.gz';domains=root/'domains.tsv'
            evidence.write_text(json.dumps({'records':{'fixture':{'exact_two_model_pairs':{'counts':[
                dict(model_a='A',model_b='B',unique_proteins=2),dict(model_a='A',model_b='C',unique_proteins=1),dict(model_a='B',model_b='C',unique_proteins=1)]}}}}))
            with gzip.open(intersections,'wt') as f:f.write('protein_id\tmodel_count\tmodels\np1\t2\tA;B\np2\t2\tA;B\np3\t2\tA;C\np4\t2\tB;C\np5\t3\tA;B;C\n')
            entries=[('p1','A',domain(1,20)),('p1','B',domain(10,30)),('p2','A',domain(1,20)),('p2','B',domain(30,40)),
                     ('p3','A',domain(10,20,8,28)),('p3','C',domain(25,40,24,42)),('p4','B',domain(1,20)),('p5','A',domain(1,20))]
            fields=['shard','target','target_accession','target_length','model','model_start','model_end','model_length','target_start','target_end','envelope_start','envelope_end','domain_score','independent_evalue']
            with domains.open('w') as f:
                w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
                for acc,model,d in entries:w.writerow(dict(d,shard=1,target=acc,target_accession='-',model=model,model_start=1,model_end=20,model_length=20,domain_score=30,independent_evalue='1e-8'))
            config=dict(evidence=str(evidence),evidence_key='fixture',intersections=str(intersections),domains=str(domains),expected_domain_rows=len(entries),output=str(root/'out'),min_pair_proteins=1,max_pair_proteins=2,max_proteins_per_pair=20,sample_seed=123)
            run(config);result=json.loads((root/'out/summary.json').read_text())
            self.assertEqual(result['proteins_analyzed'],4);self.assertTrue(result['exhaustive'])
            self.assertEqual(result['eligible_region_proteins'],3)
            self.assertEqual(result['excluded_no_usable_coordinates'],1)
            with (root/'out/proteins.tsv').open() as f:usable=list(csv.DictReader(f,delimiter='\t'))
            with (root/'out/excluded.tsv').open() as f:excluded=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual({x['protein_id'] for x in usable},{'p1','p2','p3'})
            self.assertEqual([x['protein_id'] for x in excluded],['p4'])
            self.assertEqual(result['protein_classifications'],dict(overlapping_regions=1,separate_regions=1,boundary_ambiguous=1,missing_domain_coordinates=1,inconsistent_target_lengths=0,invalid_coordinates=0))
            self.assertEqual(result['graph_pairs'],[dict(model_a='A',model_b='B',unique_proteins=1)])
            self.assertEqual(result['pairs'][0]['assessment'],'mixed')
            self.assertEqual(result['pair_classifications_usable'],dict(mixed=1,boundary_ambiguous=1,excluded_no_coordinates=1))
            self.assertEqual(result['domain_extraction']['matched_rows'],7)
            mtime=(root/'out/selected_domains.tsv').stat().st_mtime_ns;run(config)
            self.assertEqual((root/'out/selected_domains.tsv').stat().st_mtime_ns,mtime)
            changed=dict(config,max_pair_proteins=1)
            with self.assertRaisesRegex(ValueError,'configuration/input changed'):run(changed)


if __name__=='__main__':unittest.main()
