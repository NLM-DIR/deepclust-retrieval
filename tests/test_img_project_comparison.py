"""Compare complete project catalogues while keeping protein identifiers out of genome lists."""
import csv
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest


class ProjectComparisonTests(unittest.TestCase):
    def test_exact_sets_and_unresolved_identifier_accounting(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);deep=root/'deep';current=root/'current';deep.mkdir();current.mkdir()
            c=sqlite3.connect(deep/'deepclust_img.sqlite');c.execute('CREATE TABLE projects(label TEXT,protein_rows INTEGER)');c.executemany('INSERT INTO projects VALUES (?,?)',[('Ga1',5),('Ga2',3),('12345',1),('old_label',1)]);c.commit();c.close()
            (deep/'status.json').write_text(json.dumps(dict(status='complete',rows_scanned=10,input={'rows':10},img_protein_rows=10,unmapped_loc_protein_rows=0)))
            (current/'status.json').write_text(json.dumps({'status':'complete'}))
            with (current/'current_img_genomes.tsv').open('w') as handle:
                writer=csv.writer(handle,delimiter='\t');writer.writerow(['img_taxon_id','project_id','name','dataset_type']);writer.writerows([['1','Ga1','one','Metagenome Analysis'],['3','Ga3','three','Genome Analysis (Isolate)']])
            gold=root/'gold.sqlite';c=sqlite3.connect(gold);c.execute('CREATE TABLE analysis_projects(gold_id TEXT,name TEXT,type TEXT,img_taxon_ids TEXT)');c.commit();c.close()
            expected=root/'expected.json';expected.write_text(json.dumps({'reported_final_count':2}))
            script=Path(__file__).resolve().parents[1]/'scripts/deepclust/providers/img/compare_img_project_lists.py'
            command=[sys.executable,str(script),'--deepclust-output',str(deep),'--current-img-output',str(current),'--gold-db',str(gold),'--expected-current-count-file',str(expected),'--output',str(root/'out')]
            result=subprocess.run(command,capture_output=True,text=True);self.assertEqual(result.returncode,0,result.stderr)
            summary=json.loads((root/'out/summary.json').read_text())
            self.assertEqual([summary[k] for k in ['common_projects','deepclust_only_projects','current_only_projects']],[1,1,1])
            self.assertEqual(summary['deepclust_identifiable_projects'],2)
            self.assertEqual(sum(summary['unresolved_native_labels'].values()),2)
            expected.write_text(json.dumps({'reported_final_count':3}))
            result=subprocess.run(command,capture_output=True,text=True);self.assertNotEqual(result.returncode,0)


class ProjectTypeTests(unittest.TestCase):
    def test_exact_and_candidate_counts_do_not_merge_or_double_count_projects(self):
        from scripts.deepclust.providers.img.compare_img_project_lists import project_type_summary
        with tempfile.TemporaryDirectory() as directory:
            with sqlite3.connect(Path(directory)/'catalogue.sqlite') as con:
                con.execute('create table analysis_projects(gold_id text,type text)')
                con.executemany('insert into analysis_projects values (?,?)',[
                    ('Ga1','Metatranscriptome Analysis'),('Ga2','Metagenome Analysis')])
                result=project_type_summary({'Ga1':5,'Ga9':3},[('Ga1J1',2),('Ga2J2',4),('Ga2J3',6),('old',7)],con)
            con.close()
        self.assertEqual(result['exact_projects_by_type'],{'Metatranscriptome Analysis':1,'Unclassified':1})
        self.assertEqual(result['composite_candidate_labels'],3)
        self.assertEqual(result['composite_candidate_projects_by_type']['Metagenome Analysis'],1)
        self.assertEqual(result['composite_candidate_protein_rows_by_type']['Metagenome Analysis'],10)
        self.assertEqual(result['composite_candidate_additional_projects_by_type']['Metatranscriptome Analysis'],0)


if __name__=='__main__':unittest.main()
