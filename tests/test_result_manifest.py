import hashlib,json
from pathlib import Path
import subprocess,sys,tempfile,unittest
SCRIPT=Path(__file__).resolve().parents[1]/'scripts/deepclust/audit/build_result_manifest.py'
class ManifestTests(unittest.TestCase):
    def test_checksums_and_missing_artifacts_are_distinct(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);source=p/'source';source.write_bytes(b'original\n');out=p/'out.json';config=p/'config.json'
            config.write_text(json.dumps({'output':str(out),'results':[{'result':'fixture','artifacts':[{'path':str(source),'compute_sha256':True,'expected_sha256':hashlib.sha256(source.read_bytes()).hexdigest()},{'path':str(p/'missing'),'compute_sha256':True}]}]}))
            subprocess.run([sys.executable,str(SCRIPT),'--config',str(config)],check=True,capture_output=True)
            rows=json.loads(out.read_text())['results'][0]['artifacts'];self.assertEqual(rows[0]['state'],'present');self.assertEqual(rows[1]['state'],'missing');self.assertIn('sha256',rows[0]);self.assertNotIn('sha256',rows[1])
    def test_wrong_expected_checksum_rejects_publication(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);source=p/'source';source.write_bytes(b'x');out=p/'out.json';config=p/'config.json'
            config.write_text(json.dumps({'output':str(out),'results':[{'artifacts':[{'path':str(source),'compute_sha256':True,'expected_sha256':'0'*64}]}]}))
            result=subprocess.run([sys.executable,str(SCRIPT),'--config',str(config)],capture_output=True)
            self.assertNotEqual(result.returncode,0);self.assertFalse(out.exists())
if __name__=='__main__':unittest.main()
