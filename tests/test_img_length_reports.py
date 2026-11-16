import csv
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch
from scripts.deepclust.providers.img.img_project_statistics import parse_statistics
from scripts.deepclust.plots.plot_img_model_lengths import run


class IMGLengthReportTests(unittest.TestCase):
    def test_complete_project_bins_reconcile_and_wrong_taxon_or_counts_fail(self):
        genome='<table><tr><td>Taxon Object ID</td><td>12</td></tr></table><div id="genomedetail2">Number of sequences 3 Number of bases 450</div>'
        histogram='Scaffold length between 100 .. 199 ( 2 ) Scaffold length between 200 .. 299 ( 1 )'
        result=parse_statistics(genome,histogram,'12')
        self.assertEqual(result['mean_length'],150)
        self.assertEqual(result['binned_count'],3)
        for g,h,t in [(genome,histogram,'13'),(genome,histogram.replace('( 2 )','( 1 )'),'12'),
                      (genome,histogram.replace('200 ..','201 ..'),'12')]:
            with self.assertRaises(ValueError):parse_statistics(g,h,t)

    def test_model_union_mapped_once_counts_each_protein_scaffold_link(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);hits=root/'hits.tsv'
            hits.write_text('target\tmodel\tscore\nX_JGI_P1\tA\t5\nX_JGI_P2\tA\t5\nX_JGI_P1\tB\t5\nX_JGI_P3\tB\t5\n')
            summary=root/'summary.json';summary.write_text(json.dumps(dict(status='complete',outputs={'hits':dict(rows=4,sha256=hashlib.sha256(hits.read_bytes()).hexdigest())})))
            cfg=dict(output_directory=str(root/'out'),models=[dict(model='A',expected_hit_rows=2),dict(model='B',expected_hit_rows=2)],
                     completion_receipt=str(summary),hits=str(hits),progress_rows=100,retrieval_script='fixture.py',
                     metadata_cache=str(root/'cache'),mapping_config=str(root/'mapping.json'),
                     figure_directory=str(root/'figures'),figure_filename_template='{model}.png',title_template='{model}',
                     plot=dict(histogram_bins=3,percentiles=[50,99]),regression={})
            calls=[]
            def retrieve(command,check):
                calls.append(command)
                self.assertFalse(check)
                self.assertEqual((root/'out/proteins.txt').read_text().splitlines(),['X_JGI_P1','X_JGI_P2','X_JGI_P3'])
                out=root/'out/mapping';out.mkdir()
                with (out/'protein_to_nucleotide.tsv').open('w') as f:
                    w=csv.writer(f,delimiter='\t');w.writerow(['protein_id','taxon','nucleotide_id','nucleotide_length','sequence_kind','reason'])
                    w.writerows([['X_JGI_P1','1','S1',100,'genomic_scaffold',''],['X_JGI_P1','1','S2',200,'genomic_scaffold',''],
                                 ['X_JGI_P1','1','S1',100,'genomic_scaffold',''],['X_JGI_P2','1','S1',100,'genomic_scaffold',''],
                                 ['X_JGI_P3','','','','','not_found']])
                (out/'report.json').write_text(json.dumps(dict(status='finished_with_unresolved',unique_proteins=3)))
                return SimpleNamespace(returncode=1)
            with patch('scripts.deepclust.plots.plot_img_model_lengths.subprocess.run',side_effect=retrieve), \
                 patch('scripts.deepclust.plots.plot_img_model_lengths.draw'):
                run(cfg)
            a=json.loads((root/'out/A.json').read_text());b=json.loads((root/'out/B.json').read_text())
            self.assertEqual(len(calls),1)
            self.assertEqual((a['plotted_links'],a['distinct_scaffolds'],a['proteins_with_valid_lengths']),(3,2,2))
            self.assertEqual((b['plotted_links'],b['proteins_without_valid_lengths']),(2,1))
            self.assertEqual(sum(a['histogram_counts']),3)


if __name__=='__main__':unittest.main()
