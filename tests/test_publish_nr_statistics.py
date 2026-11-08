"""Consolidated statistics publication must not include unrelated staged changes."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from publish_nr_statistics import publish


class StatisticsPublicationTest(unittest.TestCase):
    def test_one_file_publication_and_staged_change_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);repo=root/'repo';repo.mkdir();remote=root/'remote.git'
            git=shutil.which('git')
            subprocess.run([git,'init','--bare',str(remote)],check=True,capture_output=True)
            subprocess.run([git,'-C',str(repo),'init','-b','main'],check=True,capture_output=True)
            for key,value in [('user.name','Test'),('user.email','tolstoy@nih.gov')]:
                subprocess.run([git,'-C',str(repo),'config',key,value],check=True)
            (repo/'data').mkdir();stats=repo/'data/project-evidence.json';stats.write_text(json.dumps(dict(records=dict(existing=1),tables=dict(sample=dict(columns=['x'],rows=[['preserve']])))))
            subprocess.run([git,'-C',str(repo),'add','.'],check=True)
            subprocess.run([git,'-C',str(repo),'commit','-m','fixture'],check=True,capture_output=True)
            subprocess.run([git,'-C',str(repo),'remote','add','origin',str(remote)],check=True)
            config=dict(statistics=dict(repo=str(repo),file=str(stats),git=git,branch='main',email='tolstoy@nih.gov',section='nr_classification'))
            publish(config,dict(found=2,absent=1))
            content=json.loads(stats.read_text());self.assertEqual(content['records']['existing'],1);self.assertEqual(content['records']['nr_classification']['found'],2)
            self.assertEqual(content['tables']['sample']['rows'],[['preserve']])
            changed=subprocess.check_output([git,'-C',str(repo),'diff-tree','--no-commit-id','--name-only','-r','HEAD'],text=True).splitlines()
            self.assertEqual(changed,['data/project-evidence.json'])
            self.assertEqual(subprocess.check_output([git,'-C',str(repo),'rev-parse','HEAD']),subprocess.check_output([git,'--git-dir',str(remote),'rev-parse','refs/heads/main']))
            other=repo/'unrelated.txt';other.write_text('user work');subprocess.run([git,'-C',str(repo),'add','unrelated.txt'],check=True)
            before=stats.read_bytes()
            with self.assertRaises(RuntimeError):publish(config,dict(found=99))
            self.assertEqual(stats.read_bytes(),before)


if __name__=='__main__':unittest.main()
