"""Current dispatch must preserve internal fallbacks and the configured search cutoff."""
import contextlib
import fcntl
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

SCRIPTS=Path(__file__).resolve().parents[1]/'scripts/deepclust'
import scripts.deepclust.retrieval.launch_nucleotide_jobs as launcher
spec=importlib.util.spec_from_file_location('representative_entry',SCRIPTS/'search/LOGAN.search_representatives.py')
representatives=importlib.util.module_from_spec(spec);spec.loader.exec_module(representatives)


class LauncherTests(unittest.TestCase):
    def inputs(self,p):
        for source,protein in [('jgi','IMG_gene'),('nr','NR_WP_123.1'),('mgnify','Mgnify_MGYP1')]:
            folder=p/source;folder.mkdir()
            (folder/'proteins.tsv').write_text('protein_id\tsequence\n'+protein+'\tMAAA\n')
            (folder/'hits.tsv').write_text('member_id\n'+protein+'\n')
        img=p/'img.json';img.write_text(json.dumps(dict(input=str(p/'jgi/hits.tsv'),output=str(p/'img-output'),project_cache=str(p/'projects'))))
        accessions=p/'nr.txt';accessions.write_text('WP_123.1\n')
        nr=p/'nr.json';cfg={k:str(p/k) for k in launcher.NR_PATHS};cfg['accessions']=str(accessions);nr.write_text(json.dumps(cfg))
        return SimpleNamespace(root=p,img_config=img,nr_config=nr,project_cache=None,mgnify_cache=p/'mgnify-cache',defaults_file=None,sources_file=None)

    def test_current_routes_and_internal_state_publication(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);args=self.inputs(p);plan=launcher.plans(args)
            self.assertTrue(plan['jgi']['command'][2].endswith('/retrieve_img_batch.py'))
            self.assertIn(str(p/'img-output/worker.lock'),plan['jgi']['lock_paths'])
            self.assertTrue(plan['nr']['command'][2].endswith('/nr_internal_id.py'))
            self.assertIn('--update-run',plan['nr']['command'])
            self.assertIn('--public-cache',plan['nr']['command'])
            self.assertIn('--mgnify-cache',plan['mgnify']['command'])
            self.assertFalse((p/'launch.json').exists())

    def test_missing_current_route_fails_before_any_worker_is_started(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);args=self.inputs(p)
            with patch.object(sys,'argv',['launcher','--root',str(p),'--img-config',str(args.img_config),'--mgnify-cache',str(args.mgnify_cache)]),patch.object(launcher.subprocess,'Popen') as popen,contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):launcher.main()
            popen.assert_not_called()
            self.assertFalse(any(p.glob('*/worker.log')))
            args.img_config=None
            with self.assertRaisesRegex(ValueError,'--img-config'):launcher.plans(args)

    def test_mismatched_batch_and_partial_nr_list_are_rejected(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);args=self.inputs(p)
            (p/'nr.txt').write_text('WP_999.1\n')
            with self.assertRaisesRegex(ValueError,'exactly all proteins'):launcher.plans(args)
            (p/'nr.txt').write_text('WP_123.1\n')
            cfg=json.loads(args.img_config.read_text());cfg['input']=str(p/'another/hits.tsv');args.img_config.write_text(json.dumps(cfg))
            with self.assertRaisesRegex(ValueError,'prepared run'):launcher.plans(args)

    def test_dry_run_creates_no_logs_or_jobs_and_reports_current_commands(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);args=self.inputs(p);out=io.StringIO()
            argv=['launcher','--root',str(p),'--img-config',str(args.img_config),'--nr-config',str(args.nr_config),'--mgnify-cache',str(args.mgnify_cache),'--dry-run']
            with patch.object(sys,'argv',argv),patch.object(launcher.subprocess,'Popen') as popen,contextlib.redirect_stdout(out):launcher.main()
            self.assertEqual(set(json.loads(out.getvalue())),{'jgi','nr','mgnify'})
            popen.assert_not_called();self.assertFalse((p/'launch.json').exists())
            self.assertFalse(any(p.glob('*/worker.log')))

    def test_current_img_output_lock_is_respected(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'worker.lock'
            with p.open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                self.assertTrue(launcher.worker_active([str(p)]))
            self.assertFalse(launcher.worker_active([str(p)]))


class RepresentativeEntryTests(unittest.TestCase):
    def run_fixture(self,p,cutoff,evalue='0.05',coverage='12.5',extra=()):
        root=p/'db';root.mkdir();(root/'reconstruction.json').write_text(json.dumps(dict(status='complete',database_prefix=str(root/'reps'))))
        query=p/'q.faa';query.write_text('>q\nMAAA\n');output=p/'result'
        argv=['search','--root',str(root),'--query',str(query),'--output-dir',str(output),'--diamond','fixture-diamond','--evalue',str(cutoff),*extra]
        calls=[]
        def fake(command,**kwargs):
            calls.append(command)
            Path(command[command.index('--out')+1]).write_text('\t'.join(['q','s','50','1','0','0','1','1','1','1',evalue,'30','8','4',coverage,'25'])+'\n')
        with patch.object(sys,'argv',argv),patch.object(representatives.subprocess,'run',side_effect=fake),contextlib.redirect_stdout(io.StringIO()):representatives.main()
        return json.loads((output/'search.json').read_text()),calls[0]

    def test_custom_cutoff_and_partial_coverage_are_retained(self):
        with tempfile.TemporaryDirectory() as t:
            r,cmd=self.run_fixture(Path(t),.1)
            self.assertEqual(r['status'],'complete');self.assertEqual(r['alignment_rows'],1)
            self.assertEqual(r['columns'][-4:],['qlen','slen','qcovhsp','scovhsp'])
            self.assertIn('--no-ranking',cmd);self.assertTrue(r['no_ranking'])
            self.assertEqual(cmd[cmd.index('--evalue')+1],'0.1')

    def test_selected_cutoff_is_enforced(self):
        with tempfile.TemporaryDirectory() as t:
            with self.assertRaisesRegex(ValueError,'Invalid output row'):self.run_fixture(Path(t),.001,evalue='0.005')
            self.assertEqual(json.loads((Path(t)/'result/search.json').read_text())['status'],'failed')

    def test_nonfinite_evalue_and_invalid_coverage_fail(self):
        for evalue,coverage in [('nan','12.5'),('0.0001','101')]:
            with self.subTest(evalue=evalue,coverage=coverage),tempfile.TemporaryDirectory() as t:
                with self.assertRaisesRegex(ValueError,'Invalid output row'):self.run_fixture(Path(t),.01,evalue,coverage)

    def test_explicit_ranking_setting_is_recorded(self):
        with tempfile.TemporaryDirectory() as t:
            r,cmd=self.run_fixture(Path(t),.1,extra=['--ranking'])
            self.assertNotIn('--no-ranking',cmd);self.assertFalse(r['no_ranking'])


if __name__=='__main__':unittest.main()
