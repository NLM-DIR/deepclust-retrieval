import json,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock,patch
import scripts.deepclust.providers.img.manage_img_restoration as m
class CapacityTests(unittest.TestCase):
    def test_locally_cached_file_does_not_require_restoration(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);file={'file_id':'one','file_status':'PURGED','bytes':100};(p/'download_plan.json').write_text(json.dumps({'files':[file]}));db=m.connection(p);db.execute('insert into files values (?,?,?,?,?,?)',('one',json.dumps(file),'cached','version','',0));db.commit()
            with patch.object(m,'json_request') as request,patch.object(m,'authenticate',return_value={}):m.restore(SimpleNamespace(root=p,token_file=p/'unused',watch=False,max_wait_hours=1,poll_seconds=.01),db,Mock())
            request.assert_not_called();self.assertEqual(db.execute('select state from files').fetchone()[0],'cached');db.close()

if __name__=='__main__':unittest.main()
