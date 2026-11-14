"""Provider dispatch and frozen workers must survive directory reorganization."""
import contextlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from scripts.deepclust.paths import LOCATIONS, ROOT, script_path
from search_hmm_shards import freeze_run


class LayoutTests(unittest.TestCase):
    def test_registered_helpers_exist_and_retired_route_is_rejected(self):
        self.assertTrue(all((ROOT/path).is_file() for path in LOCATIONS.values()))
        with self.assertRaises(ValueError):script_path('retrieve_jgi_contigs.py')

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
            names=['search/LOGAN.expand_diamond_hit_clusters.py','common/script_config.py',
                   'runtime_defaults.json','source_releases.json']
            extra=[(ROOT/name,'scripts/deepclust/'+name) for name in names]
            with contextlib.redirect_stdout(io.StringIO()):
                freeze_run(config,cfg,run,model.read_text(),[],1,[],extra,'fixture','fixture')
            manifest=json.loads((run/'manifest.json').read_text())
            self.assertTrue(all('scripts/deepclust/'+name in manifest['frozen_files'] for name in names))
            result=subprocess.run([sys.executable,str(run/'scripts/deepclust/search/LOGAN.expand_diamond_hit_clusters.py'),'--help'],
                                  cwd=root,capture_output=True,text=True,timeout=30)
            self.assertEqual(result.returncode,0,result.stderr)


if __name__=='__main__':unittest.main()
