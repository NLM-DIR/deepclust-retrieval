"""Project hash indexes must preserve duplicates and reject incomplete sources."""
import hashlib
import io
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch
from scripts.deepclust.providers.metaclust import metaclust_img_mapping as m
from scripts.deepclust.common.nucleotide_common import Unresolved, fasta_records

BASE='https://img.jgi.doe.gov/cgi-bin/mer/main.cgi'
PROTEIN='metaclust_all_Project_27_FD_contig_31_12_length_537_multi_19_in_0_out_0_1'

class MetaclustImgMappingTests(unittest.TestCase):
    def test_hash_index_all_accessions_and_exact_symbols(self):
        data=b'>gene1\nMAAX*\n>gene2\nMAAX*\n>gene3\nMAAX\n>gene4\nmaax*\n'
        with tempfile.TemporaryDirectory() as tmp:
            db=sqlite3.connect(Path(tmp)/'hashes.sqlite')
            db.executescript('CREATE TABLE proteins(sha256 BLOB,accession TEXT,PRIMARY KEY(sha256,accession)) WITHOUT ROWID;CREATE TABLE receipt(payload TEXT);')
            class Response:
                def iter_content(self,size):
                    for i in range(0,len(data),3):yield data[i:i+3]
            receipt={};source=dict(size=len(data),md5=hashlib.md5(data).hexdigest(),file_id='id',name='p.faa')
            m.populate_hash_index(db,fasta_records(m.streamed_lines(Response(),receipt)),receipt,source,dict(hash_insert_batch_size=2))
            self.assertEqual(m.lookup_hashes(db,{'query':'MAAX*'}),{'query':['gene1','gene2']})
            self.assertEqual(db.execute('SELECT count(*) FROM proteins').fetchone()[0],4)
            self.assertEqual(db.execute('SELECT length(sha256) FROM proteins LIMIT 1').fetchone()[0],32)
            self.assertFalse(json.loads(db.execute('SELECT payload FROM receipt').fetchone()[0])['source_FASTA_retained'])
            source['md5']='bad'
            bad_receipt={}
            with self.assertRaises(Unresolved):
                m.populate_hash_index(db,fasta_records(m.streamed_lines(Response(),bad_receipt)),bad_receipt,source,dict(hash_insert_batch_size=2))
            self.assertIsNone(db.execute('SELECT payload FROM receipt').fetchone())
            db.close()

    def test_verified_original_id_required_after_identical_AA(self):
        inp=m.parse_fd(PROTEIN)
        class Web:
            base_url=BASE
            def __init__(self,original):self.original=original
            def request(self,method,url):
                if 'metaGeneDetail' in url:
                    return '<table><tr><th>Gene ID</th><td>gene1</td></tr><tr><th>Taxon ID</th><td>123</td></tr><tr><th>Scaffold</th><td><a href="?taxon_oid=123&amp;scaffold_oid=scaf1&amp;data_type=assembled&amp;seq_length=537">scaf1</a></td></tr></table>',url
                return f'<table><tr><th>Original Scaffold ID</th><td>{self.original}</td></tr><tr><th>Sequence Length</th><td>537</td></tr></table>',url
        self.assertEqual(m.verify_scaffold(Web('different_same_length'),'gene1','123',inp),[])
        rows=m.verify_scaffold(Web(inp['original']),'gene1','123',inp)
        self.assertEqual(rows[0]['scaffold_id'],'scaf1')
        with self.assertRaises(Unresolved):m.verify_scaffold(Web(inp['original']),'gene1','999',inp)

    def test_full_export_is_selected_scaffold_and_reuses_cache(self):
        class Cache:
            seq=None
            def get(self,*args):return self.seq
            def put(self,taxon,scaffold,length,seq,source):self.seq=seq
        row=dict(taxon='123',nucleotide_id='scaf1',nucleotide_length=4,evidence=dict(scaffold_url=BASE))
        from unittest.mock import Mock
        web=Mock(base_url=BASE);web.request.return_value=('body',BASE);cache=Cache()
        with patch.object(m,'selected_fasta',return_value='ACGT'):
            self.assertEqual(m.download_scaffold(web,cache,row),'ACGT')
            self.assertEqual(m.download_scaffold(web,cache,row),'ACGT')
        self.assertEqual(web.request.call_count,1)
        self.assertIn(('scaffold_oid','123 assembled scaf1'),web.request.call_args.args[2])

    def test_identifier_and_sequence_input_are_not_guessed(self):
        self.assertEqual(m.parse_fd(PROTEIN)['portal'],'Project_27')
        self.assertIsNone(m.parse_fd('metaclust_all_UPI000001'))
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'input.faa';p.write_text('>same\nMAA\n>same\nMAB\n')
            with self.assertRaises(ValueError):m.input_sequences(['same'],[str(p)])

    def test_completed_index_reused_without_network(self):
        data=b'>gene1\nMAA\n'
        f=dict(file_id='id',md5=hashlib.md5(data).hexdigest(),size=len(data),name='p.faa')
        project=dict(portal='project',protein_file=f)
        from contextlib import nullcontext
        class Response:
            def raise_for_status(self):pass
            def iter_content(self,size):yield data
        with tempfile.TemporaryDirectory() as tmp:
            cfg=dict(protein_hash_cache=tmp,protein_download_url='https://example/{file_id}',cache_timeout_seconds=1,
                hash_cache_kib=1024,hash_insert_batch_size=2,retry_delays_seconds=[],token_file='private',timeout=[1,1])
            with patch.object(m.requests,'get',return_value=nullcontext(Response())) as request,patch.object(m,'authenticate',return_value={}):
                first=m.scan_project_fasta(project,{'q':'MAA'},cfg)
                second=m.scan_project_fasta(project,{'another':'MAA'},cfg)
            self.assertEqual(request.call_count,1)
            self.assertFalse(first[1]['index_reused']);self.assertTrue(second[1]['index_reused'])
            self.assertEqual(second[0],{'another':['gene1']})
            self.assertFalse(list(Path(tmp).glob('*.faa')))

if __name__=='__main__':unittest.main()
