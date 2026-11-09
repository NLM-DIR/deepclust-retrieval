import json,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock,patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
import manage_img_restoration as m

class CapacityTests(unittest.TestCase):
    def test_zero_staging_space_blocks_post_without_recording_uncertain_submission(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);(p/'download_plan.json').write_text(json.dumps({'files':[{'file_id':'one','file_status':'PURGED','bytes':100}]}));db=m.connection(p)
            with patch.object(m,'json_request',return_value={'available_disk_space':0,'daily_disk_remaining':10000}) as request:
                with self.assertRaises(m.RestorationCapacityUnavailable):m.restore(SimpleNamespace(root=p),db,Mock())
            self.assertEqual([call.args[1] for call in request.call_args_list],['GET']);self.assertEqual(db.execute('select count(*) from requests').fetchone()[0],0);db.close()
    def test_accepted_request_is_polled_without_requiring_new_staging_space(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);(p/'download_plan.json').write_text(json.dumps({'files':[{'file_id':'one','file_status':'PURGED','bytes':100}]}));db=m.connection(p)
            payload=json.dumps({'ids':{'org':{'file_ids':['one']}}});db.execute('insert into requests values (?,?,?,?,?,?)',('key',payload,'https://files.jgi.doe.gov/request_archived_files/requests/1','registered','{}',0));db.commit()
            args=SimpleNamespace(root=p,token_file=p/'unused',watch=False,max_wait_hours=1,poll_seconds=.01)
            with patch.object(m,'json_request',return_value={'status':'ready'}) as request,patch.object(m,'authenticate',return_value={}):m.restore(args,db,Mock())
            self.assertEqual(request.call_count,1);self.assertTrue(request.call_args.args[2].endswith('/1'));self.assertEqual(db.execute('select state from files').fetchone()[0],'ready');db.close()
    def test_locally_cached_file_does_not_require_restoration(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);file={'file_id':'one','file_status':'PURGED','bytes':100};(p/'download_plan.json').write_text(json.dumps({'files':[file]}));db=m.connection(p);db.execute('insert into files values (?,?,?,?,?,?)',('one',json.dumps(file),'cached','version','',0));db.commit()
            with patch.object(m,'json_request') as request,patch.object(m,'authenticate',return_value={}):m.restore(SimpleNamespace(root=p,token_file=p/'unused',watch=False,max_wait_hours=1,poll_seconds=.01),db,Mock())
            request.assert_not_called();self.assertEqual(db.execute('select state from files').fetchone()[0],'cached');db.close()
    def test_missing_capacity_is_not_reported_as_disk_full(self):
        with patch.object(m,'json_request',return_value={'daily_disk_remaining':10000}):
            with self.assertRaises(ValueError):m.check_restoration_capacity(Mock(),100)
    def test_sufficient_staging_but_exhausted_personal_quota_is_distinct(self):
        with patch.object(m,'json_request',return_value={'available_disk_space':10000,'daily_disk_remaining':0}):
            with self.assertRaisesRegex(m.RestorationCapacityUnavailable,'daily restoration quota'):m.check_restoration_capacity(Mock(),100)
    def test_sufficient_capacity_passes(self):
        with patch.object(m,'json_request',return_value={'available_disk_space':10000,'daily_disk_remaining':20000}):
            self.assertEqual(m.check_restoration_capacity(Mock(),100)['available_disk_space'],10000)

if __name__=='__main__':unittest.main()
