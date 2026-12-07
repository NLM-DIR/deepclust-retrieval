import importlib.util,json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
import zstandard

spec=importlib.util.spec_from_file_location('logan_indexed',Path(__file__).resolve().parents[1]/'scripts/deepclust/providers/logan/retrieve_indexed_clusters.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)

class IndexedLoganTests(unittest.TestCase):
 def test_batched_frames_and_exact_membership(self):
  with tempfile.TemporaryDirectory() as tmp:
   root=Path(tmp); hits=root/'hits.tsv';hits.write_text('S_EVE\tclusterA\nI_EVE\tclusterA\n')
   plain={'membership':b'clusterA protein1\nclusterA protein2\n','proteins':b'>protein1 # data CL:clusterA\nACDEF\n>protein2 # data CL:clusterA\nGGGHH\n'}
   bodies={k:zstandard.ZstdCompressor().compress(v) for k,v in plain.items()};sources={}
   for name in plain:
    index=root/(name+'.index');index.write_text('clusterA\t0\n~~~~EOF~~~~\t'+str(len(bodies[name]))+'\n');sources[name]={'url':'https://example.test/'+name,'index':str(index),'bytes':len(bodies[name]),'etag':'test-etag'}
   cfg={'hits':str(hits),'output':str(root/'out'),'sources':sources,'attempts':1,'timeout_seconds':[1,1],'backoff_seconds':1};config=root/'config.json';config.write_text(json.dumps(cfg))
   def fake_fetch(session,settings,start,end,total=None,identity=None):
    name=settings['url'].split('/')[-1];info={'url':settings['url'],'bytes':len(bodies[name]),'etag':'test-etag','last_modified':'test'}
    return (bodies[name][start:end+1],info)
   with patch.object(module,'fetch',fake_fetch):module.run(config)
   receipt=json.loads((root/'out/retrieval_receipt.json').read_text());self.assertEqual(receipt['clusters'],1);self.assertEqual(receipt['members'],2)
   self.assertIn('>protein1 # data CL:clusterA\nACDEF\n',(root/'out/selected_members.faa').read_text())
   self.assertIn('clusterA\tprotein2',(root/'out/selected_members.tsv').read_text())

if __name__=='__main__':unittest.main()
