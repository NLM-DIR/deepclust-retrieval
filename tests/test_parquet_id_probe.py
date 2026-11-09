"""Validate selected-column range reads and resumable exact ID membership."""
import csv
import http.server
import json
from pathlib import Path
import sys
import tempfile
import threading
import unittest

import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from probe_parquet_ids import SparseReader,run


class ParquetIDProbeTests(unittest.TestCase):
    def test_unsorted_groups_exact_membership_resume_corruption_and_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.parquet'
            pq.write_table(pa.table({'protein_id':[100,1,50,2,100,60],'sequence':['MPEPTIDE']*6}),source,row_group_size=2)
            data=source.read_bytes();requests=[]
            class Handler(http.server.BaseHTTPRequestHandler):
                etag='"v1"'
                def log_message(self,*args):pass
                def do_GET(self):
                    first,last=map(int,self.headers['Range'][6:].split('-'));requests.append((first,last))
                    self.send_response(206);self.send_header('Content-Range',f'bytes {first}-{last}/{len(data)}');self.send_header('Content-Length',str(last-first+1));self.send_header('ETag',self.etag);self.end_headers();self.wfile.write(data[first:last+1])
            server=http.server.ThreadingHTTPServer(('127.0.0.1',0),Handler);thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
            try:
                config=dict(url=f'http://127.0.0.1:{server.server_port}/source',release='fixture',id_column='protein_id',workers=2,attempts=2,timeout_seconds=[2,2],backoff_seconds=0,checkpoint_seconds=0)
                inputs=root/'input.tsv';inputs.write_text('protein_id\trole\n1\ttarget\n2\ttarget\n3\ttarget\n100\tcontrol\n')
                output=root/'out';result=run(config,inputs,output)
                self.assertEqual(result['found_ids'],3);self.assertEqual(result['absent_ids'],1)
                with (output/'membership.tsv').open() as f:membership={int(r['protein_id']):int(r['present']) for r in csv.DictReader(f,delimiter='\t')}
                self.assertEqual(membership,{1:1,2:1,3:0,100:1})
                requests.clear();run(config,inputs,output);self.assertEqual(len(requests),3)
                next((output/'id_columns').glob('*.bin')).write_bytes(b'corrupt')
                requests.clear();run(config,inputs,output);self.assertEqual(len(requests),4)
                Handler.etag='"v2"'
                with self.assertRaisesRegex(ValueError,'identity changed'):run(config,inputs,output)
            finally:server.shutdown();server.server_close();thread.join()

    def test_sparse_reader_forbids_unselected_sequence_reads(self):
        reader=SparseReader(100,[(10,b'ABCD')]);reader.seek(10)
        self.assertEqual(reader.read(4),b'ABCD')
        reader.seek(20)
        with self.assertRaisesRegex(ValueError,'outside selected column'):reader.read(10)


if __name__=='__main__':unittest.main()
