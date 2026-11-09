import hashlib
import http.server
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import threading
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from cache_http_ranges import cache


class RangeObjectTests(unittest.TestCase):
    def test_seed_resume_out_of_order_and_provider_checksum(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);data=b'ACGT'*1234;calls=[]
            class Handler(http.server.BaseHTTPRequestHandler):
                def log_message(self,*args):pass
                def do_GET(self):
                    first,last=map(int,self.headers['Range'][6:].split('-'));calls.append((first,last));self.send_response(206);self.send_header('Content-Range',f'bytes {first}-{last}/{len(data)}');self.send_header('ETag','"fixed"');self.end_headers();self.wfile.write(data[first:last+1])
            server=http.server.ThreadingHTTPServer(('127.0.0.1',0),Handler);thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
            try:
                config=dict(url=f'http://127.0.0.1:{server.server_port}/file',name='source.gz',bytes=len(data),md5=hashlib.md5(data).hexdigest(),workers=2,attempts=2,chunk_bytes=1024,timeout_seconds=[2,2],backoff_seconds=0,checkpoint_seconds=0)
                seed=root/'prefix';seed.write_bytes(data[:123]);out=root/'cache';result=cache(config,out,seed)
                self.assertEqual(result.read_bytes(),data);self.assertTrue((out/'complete.json').exists())
                result.rename(out/'source.gz.partial')
                with sqlite3.connect(out/'ranges.sqlite') as db:db.execute('DELETE FROM chunks WHERE start=123')
                calls.clear();result=cache(config,out,seed);self.assertEqual(result.read_bytes(),data);self.assertEqual(set(calls),{(0,0),(123,1146)})
                bad=dict(config,md5='0'*32)
                with self.assertRaisesRegex(ValueError,'MD5 differs'):cache(bad,root/'bad')
                self.assertFalse((root/'bad/source.gz').exists());self.assertFalse((root/'bad/complete.json').exists())
            finally:server.shutdown();server.server_close();thread.join()


if __name__=='__main__':unittest.main()
