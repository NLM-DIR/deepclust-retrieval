from pathlib import Path
import sqlite3
import json
import sys
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace
import contextlib
import io

import requests

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
import nucleotide_common as common
from retry_mgnify_errors import persist_recovery,run


def response(status,body=b'busy'):
    r=requests.Response();r.status_code=status;r.url='https://fixture/contig';r.reason='Service Unavailable';r._content=body;r._content_consumed=True;return r


class ErrorRecoveryTests(unittest.TestCase):
    def test_capture_selects_errors_and_probe_mode_does_not_change_live_tasks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'mgnify').mkdir();db=sqlite3.connect(root/'mgnify/state.sqlite')
            db.execute('CREATE TABLE tasks(protein TEXT PRIMARY KEY,expected TEXT,priority INTEGER,status TEXT,detail TEXT,records TEXT)')
            db.executemany('INSERT INTO tasks VALUES (?,?,?,?,?,?)',[('failed','A',1,'error','old','[]'),('pending','A',2,'pending','','[]')]);db.commit()
            args=SimpleNamespace(root=root,mgnify_cache=root/'assembly_cache',snapshot=root/'snapshot.json',output=root/'audit',workers=1,apply=False,capture_errors=True)
            with patch('retry_mgnify_errors.resolve_mgnify',return_value=[dict(nucleotide_id='n',sequence='ACGT')]),contextlib.redirect_stdout(io.StringIO()):summary=run(args)
            self.assertEqual(summary['requested'],1);self.assertEqual(summary['retrieved'],1);self.assertEqual(summary['applied'],0)
            self.assertEqual([r['protein'] for r in json.loads(args.snapshot.read_text())],['failed'])
            self.assertEqual(dict(db.execute('SELECT protein,status FROM tasks')),{'failed':'error','pending':'pending'})
            with self.assertRaises(FileExistsError):run(args)
            db.close()

    def test_exhausted_http_status_remains_catchable_and_identifiable(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp)
            with patch.object(client.session,'get',side_effect=[response(503) for _ in range(3)]) as get,patch('nucleotide_common.time.sleep'):
                with self.assertRaises(requests.HTTPError) as error:client.request('https://fixture/contig')
            self.assertEqual(error.exception.response.status_code,503);self.assertEqual(get.call_count,3)
            client.session.close()

    def test_failed_occurrence_does_not_prevent_next_official_occurrence(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp)
            locations=[dict(assembly_accession='ERZ1',pipeline_version='5.0',contig_name=name,contig_length=4,start=1,end=3) for name in ['bad','good']]
            outcomes=[response(500),response(500),response(500),response(200,b'>good\nACGT\n')]
            with patch('nucleotide_common.mgnify_bulk_locations',return_value=locations),patch.object(client,'json',return_value={'data':[{'id':'MGYA1','attributes':{'pipeline-version':'5.0'}}]}),patch.object(client.session,'get',side_effect=outcomes),patch('nucleotide_common.time.sleep'):
                records=common.resolve_mgnify(client,'Mgnify_MGYP000000000001','A',Path(tmp))
            self.assertEqual([r['nucleotide_id'] for r in records],['good'])
            self.assertEqual(records[0]['sequence'],'ACGT');client.session.close()

    def test_all_occurrences_temporarily_failing_remain_request_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp)
            location=dict(assembly_accession='ERZ1',pipeline_version='5.0',contig_name='bad',contig_length=4,start=1,end=3)
            with patch('nucleotide_common.mgnify_bulk_locations',return_value=[location]),patch.object(client,'json',return_value={'data':[{'id':'MGYA1','attributes':{'pipeline-version':'5.0'}}]}),patch.object(client.session,'get',side_effect=[response(503) for _ in range(3)]),patch('nucleotide_common.time.sleep'):
                with self.assertRaises(requests.HTTPError) as error:common.resolve_mgnify(client,'Mgnify_MGYP000000000001','A',Path(tmp))
            self.assertEqual(error.exception.response.status_code,503);client.session.close()

    def test_only_unchanged_errors_are_merged_and_conflicts_rollback(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);db=sqlite3.connect(root/'state.sqlite')
            db.executescript('CREATE TABLE tasks(protein TEXT PRIMARY KEY,expected TEXT,priority INTEGER,status TEXT,detail TEXT,records TEXT);CREATE TABLE contigs(id TEXT PRIMARY KEY,path TEXT,sha256 TEXT,length INTEGER,metadata TEXT);')
            db.executemany('INSERT INTO tasks VALUES (?,?,?,?,?,?)',[('failed','A',1,'error','old error','[]'),('pending','A',2,'pending','','[]'),('absent','A',3,'not_found_release','','[]'),('other','A',4,'error','old error','[]')]);db.commit()
            original=dict(protein='failed',expected='A',detail='old error',records='[]')
            record=dict(nucleotide_id='contig',header='contig',sequence='ACGT',source_url='fixture',evidence='exact_official_occurrence')
            applied,stored=persist_recovery(db,root,original,[record]);self.assertTrue(applied);self.assertEqual(stored[0]['length'],4)
            self.assertEqual(db.execute("SELECT status FROM tasks WHERE protein='pending'").fetchone()[0],'pending')
            self.assertEqual(db.execute("SELECT status FROM tasks WHERE protein='absent'").fetchone()[0],'not_found_release')
            self.assertFalse(persist_recovery(db,root,original,[record])[0])
            bad=dict(record,sequence='AAAA');other=dict(original,protein='other')
            with self.assertRaisesRegex(ValueError,'Conflicting'):persist_recovery(db,root,other,[bad])
            self.assertEqual(db.execute("SELECT status FROM tasks WHERE protein='other'").fetchone()[0],'error')
            self.assertIn('ACGT',Path(stored[0]['path']).read_text());db.close()


if __name__=='__main__':unittest.main()
