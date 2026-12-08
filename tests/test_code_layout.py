"""Provider dispatch and frozen workers must survive directory reorganization."""
import contextlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from scripts.deepclust.paths import LOCATIONS, ROOT, script_path
from scripts.deepclust.search.search_hmm_shards import freeze_run, parquet_dependency_files


class LayoutTests(unittest.TestCase):
    def test_registered_helpers_exist_and_retired_route_is_rejected(self):
        self.assertTrue(all((ROOT/path).is_file() for path in LOCATIONS.values()))
        with self.assertRaises(ValueError):script_path('retrieve_jgi_contigs.py')

    def test_all_thematic_python_helpers_have_unique_registered_paths(self):
        helpers=[p for p in ROOT.rglob('*.py') if p.name!='__init__.py']
        self.assertEqual(len(helpers),len({p.name for p in helpers}))
        self.assertEqual({p.relative_to(ROOT).as_posix() for p in helpers},set(LOCATIONS.values()))
        for path in helpers:
            self.assertEqual(script_path(path.name),path)

    def test_direct_commands_work_outside_checkout(self):
        with tempfile.TemporaryDirectory() as directory:
            for name in ('report_hmm_progress.py','retrieve_img_batch.py','nr_internal_id.py',
                         'launch_nucleotide_jobs.py','metaclust_jgi.py','LOGAN.expand_diamond_hit_clusters.py'):
                result=subprocess.run([sys.executable,str(script_path(name)),'--help'],
                    cwd=directory,capture_output=True,text=True,timeout=30)
                self.assertEqual(result.returncode,0,result.stderr)

    def test_frozen_parquet_extractor_has_its_own_dependencies(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);run=root/'run';run.mkdir()
            model=root/'source.hmm';model.write_text('HMMER3/f\nNAME fixture\nLENG 4\n//\n')
            config=root/'config.json';config.write_text('{}')
            binary=root/'filter';binary.write_text('fixture')
            cfg=dict(model=str(model),filter_executable=str(binary),python=sys.executable)
            extra=parquet_dependency_files()
            with contextlib.redirect_stdout(io.StringIO()):
                freeze_run(config,cfg,run,model.read_text(),[],1,[],extra,'fixture','fixture')
            manifest=json.loads((run/'manifest.json').read_text())
            self.assertTrue(all(name in manifest['frozen_files'] for _,name in extra))
            foreign=root/'foreign';(foreign/'scripts').mkdir(parents=True)
            (foreign/'scripts/__init__.py').write_text("raise RuntimeError('Imported non-frozen package')\n")
            result=subprocess.run([sys.executable,str(run/'scripts/deepclust/search/LOGAN.expand_diamond_hit_clusters.py'),'--help'],
                                  cwd=root,env=dict(os.environ,PYTHONPATH=str(foreign)),capture_output=True,text=True,timeout=30)
            self.assertEqual(result.returncode,0,result.stderr)


if __name__=='__main__':unittest.main()
