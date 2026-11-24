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
import gzip
import hashlib
from unittest.mock import MagicMock

import scripts.deepclust.common.nucleotide_common as common
from scripts.deepclust.providers.mgnify.retry_mgnify_errors import persist_recovery,run
from scripts.deepclust.providers.mgnify.audit_mgnify_occurrences import audit


def response(status,body=b'busy'):
    r=requests.Response();r.status_code=status;r.url='https://fixture/contig';r.reason='Service Unavailable';r._content=body;r._content_consumed=True;return r


class ErrorRecoveryTests(unittest.TestCase):
    def test_capture_selects_errors_and_probe_mode_does_not_change_live_tasks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'mgnify').mkdir();db=sqlite3.connect(root/'mgnify/state.sqlite')
            db.execute('CREATE TABLE tasks(protein TEXT PRIMARY KEY,expected TEXT,priority INTEGER,status TEXT,detail TEXT,records TEXT)')
            db.executemany('INSERT INTO tasks VALUES (?,?,?,?,?,?)',[('failed','A',1,'error','old','[]'),('pending','A',2,'pending','','[]')]);db.commit()
            args=SimpleNamespace(root=root,mgnify_cache=root/'assembly_cache',snapshot=root/'snapshot.json',output=root/'audit',workers=1,apply=False,capture_errors=True)
            with patch('scripts.deepclust.providers.mgnify.retry_mgnify_errors.resolve_mgnify',return_value=[dict(nucleotide_id='n',sequence='ACGT')]),contextlib.redirect_stdout(io.StringIO()):summary=run(args)
            self.assertEqual(summary['requested'],1);self.assertEqual(summary['retrieved'],1);self.assertEqual(summary['applied'],0)
            self.assertEqual([r['protein'] for r in json.loads(args.snapshot.read_text())],['failed'])
            self.assertEqual(dict(db.execute('SELECT protein,status FROM tasks')),{'failed':'error','pending':'pending'})
            with self.assertRaises(FileExistsError):run(args)
            db.close()

    def test_exhausted_http_status_remains_catchable_and_identifiable(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp)
            with patch.object(client.session,'get',side_effect=[response(503) for _ in range(3)]) as get,patch('scripts.deepclust.common.nucleotide_common.time.sleep'):
                with self.assertRaises(requests.HTTPError) as error:client.request('https://fixture/contig')
            self.assertEqual(error.exception.response.status_code,503);self.assertEqual(get.call_count,3)
            client.session.close()

    def test_failed_occurrence_does_not_prevent_next_official_occurrence(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp)
            locations=[dict(assembly_accession='ERZ1',pipeline_version='5.0',contig_name=name,contig_length=4,start=1,end=3) for name in ['bad','good']]
            outcomes=[response(500),response(500),response(500),response(200,b'>good\nACGT\n')]
            with patch('scripts.deepclust.common.nucleotide_common.mgnify_bulk_locations',return_value=locations),patch.object(client,'json',return_value={'data':[{'id':'MGYA1','attributes':{'pipeline-version':'5.0'}}]}),patch.object(client.session,'get',side_effect=outcomes),patch('scripts.deepclust.common.nucleotide_common.time.sleep'):
                records=common.resolve_mgnify(client,'Mgnify_MGYP000000000001','A',Path(tmp))
            self.assertEqual([r['nucleotide_id'] for r in records],['good'])
            self.assertEqual(records[0]['sequence'],'ACGT')
            self.assertEqual(len(records.unresolved_occurrences),1)
            self.assertEqual(records.unresolved_occurrences[0]['reason'],'request_error');client.session.close()

    def test_all_occurrences_temporarily_failing_remain_request_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp)
            location=dict(assembly_accession='ERZ1',pipeline_version='5.0',contig_name='bad',contig_length=4,start=1,end=3)
            with patch('scripts.deepclust.common.nucleotide_common.mgnify_bulk_locations',return_value=[location]),patch.object(client,'json',return_value={'data':[{'id':'MGYA1','attributes':{'pipeline-version':'5.0'}}]}),patch.object(client.session,'get',side_effect=[response(503) for _ in range(3)]),patch('scripts.deepclust.common.nucleotide_common.time.sleep'):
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

    def test_stream_failure_retries_body_and_publishes_only_complete_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp)
            bad=MagicMock(headers={},url='https://fixture/source')
            def broken(size):
                yield b'BAD'
                raise requests.exceptions.ChunkedEncodingError('truncated')
            bad.iter_content.side_effect=broken
            good=MagicMock(headers={'Content-Length':'4'},url='https://fixture/source')
            good.iter_content.return_value=iter([b'ACGT'])
            with patch.object(client,'request',side_effect=[bad,good]) as request,patch('scripts.deepclust.common.nucleotide_common.time.sleep'):
                path=client.download('https://fixture/source')
                self.assertEqual(path.read_bytes(),b'ACGT')
                self.assertEqual(client.download('https://fixture/source'),path)
            self.assertEqual(request.call_count,2);bad.close.assert_called_once();good.close.assert_called_once()
            client.session.close()

    def test_stream_exhaustion_and_size_limit_do_not_publish_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp);url='https://fixture/source'
            bad=MagicMock(headers={},url=url)
            bad.iter_content.side_effect=requests.exceptions.ChunkedEncodingError('truncated')
            with patch.object(client,'request',return_value=bad),patch('scripts.deepclust.common.nucleotide_common.time.sleep'):
                with self.assertRaises(requests.exceptions.ChunkedEncodingError):client.download(url)
            self.assertFalse((client.cache/hashlib.sha256(url.encode()).hexdigest()).exists())
            good=MagicMock(headers={'Content-Length':'99'})
            with patch.object(client,'request',return_value=good):
                with self.assertRaisesRegex(ValueError,'byte limit'):client.download(url,max_bytes=4)
            good.close.assert_called_once();self.assertFalse((client.cache/hashlib.sha256(url.encode()).hexdigest()).exists())
            client.session.close()

    def test_partial_recovery_deduplicates_official_occurrence_and_retains_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);db=sqlite3.connect(root/'state.sqlite')
            db.executescript('CREATE TABLE tasks(protein TEXT PRIMARY KEY,expected TEXT,priority INTEGER,status TEXT,detail TEXT,records TEXT);CREATE TABLE contigs(id TEXT PRIMARY KEY,path TEXT,sha256 TEXT,length INTEGER,metadata TEXT);')
            loc=dict(assembly_accession='ERZ1',contig_name='contig',start=1,end=3,strand='+')
            record=dict(nucleotide_id='contig',header='contig',sequence='ACGT',location=loc)
            original=dict(protein='p',status='error',expected='A',detail='old',records='[]')
            db.execute('INSERT INTO tasks VALUES (?,?,?,?,?,?)',('p','A',1,'error','old','[]'));db.commit()
            _,stored=persist_recovery(db,root,original,[record])
            original.update(status='downloaded',detail='',records=json.dumps(stored))
            updated=dict(record,location=dict(loc,strand=1),extra_metadata='new')
            missing=[dict(location=dict(loc,contig_name='missing'),reason='request_error')]
            applied,stored=persist_recovery(db,root,original,common.MgnifyResults([updated],missing))
            self.assertTrue(applied);self.assertEqual(len(stored),1)
            status,detail=db.execute('SELECT status,detail FROM tasks').fetchone()
            self.assertEqual(status,'partially_downloaded');self.assertEqual(json.loads(detail),missing)
            db.close()

    def test_targeted_capture_preserves_unrelated_completed_and_release_misses(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'mgnify').mkdir();db=sqlite3.connect(root/'mgnify/state.sqlite')
            db.execute('CREATE TABLE tasks(protein TEXT PRIMARY KEY,expected TEXT,priority INTEGER,status TEXT,detail TEXT,records TEXT)')
            db.executemany('INSERT INTO tasks VALUES (?,?,?,?,?,?)',[(p,'A',i,status,'','[]') for i,(p,status) in enumerate([('partial','downloaded'),('complete','downloaded'),('absent','not_found_MGnify_release_metadata')])]);db.commit()
            ids=root/'ids.txt';ids.write_text('partial\n')
            args=SimpleNamespace(root=root,mgnify_cache=root/'cache',snapshot=root/'snapshot.json',output=root/'audit',workers=1,apply=False,capture_errors=False,capture_status=['downloaded'],protein_list=ids)
            with patch('scripts.deepclust.providers.mgnify.retry_mgnify_errors.resolve_mgnify',return_value=[]),contextlib.redirect_stdout(io.StringIO()):summary=run(args)
            self.assertEqual(summary['requested'],1);self.assertEqual(json.loads(args.snapshot.read_text())[0]['protein'],'partial')
            self.assertEqual(dict(db.execute('SELECT protein,status FROM tasks')),{'partial':'downloaded','complete':'downloaded','absent':'not_found_MGnify_release_metadata'})
            db.close()

    def test_exact_ena_fallback_handles_compressed_assembly_and_rejects_wrong_version(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'archive.gz'
            with gzip.open(path,'wt') as f:f.write('>ENA|UAFU01000450|UAFU01000450.1 original contig\nACGT\n>other\nAAAA\n')
            client=SimpleNamespace(download=lambda *a,**k:path)
            loc=dict(contig_name='ENA-UAFU01000450-UAFU01000450.1-original',contig_length=4,start=1,end=3)
            record=common.mgnify_ena_contig(client,loc)
            self.assertEqual(record['sequence'],'ACGT');self.assertEqual(record['ena_accession'],'UAFU01000450.1')
            with self.assertRaises(common.Unresolved):common.mgnify_ena_contig(client,dict(loc,contig_name='ENA-UAFU01000450-UAFU01000450.2-original'))
            with self.assertRaisesRegex(ValueError,'length'):common.mgnify_ena_contig(client,dict(loc,contig_length=5))
            with self.assertRaisesRegex(ValueError,'coordinates'):common.mgnify_ena_contig(client,dict(loc,end=8))

    def test_audit_finds_hidden_missing_occurrence_under_downloaded_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            state=Path(tmp)/'state.sqlite';occ=Path(tmp)/'occ.sqlite'
            with contextlib.closing(sqlite3.connect(state)) as db, db:
                db.execute('CREATE TABLE tasks(protein,status,records)')
                db.execute('INSERT INTO tasks VALUES (?,?,?)',('Mgnify_MGYP000000000001','downloaded','[]'))
            with contextlib.closing(sqlite3.connect(occ)) as db, db:
                db.executescript('CREATE TABLE occurrences(protein_id,payload);CREATE TABLE searched(protein_id,occurrences);')
                payload=dict(assembly_accession='ERZ1',contig_name='c',start_position=1,end_position=3,strand=-1,pipeline_version=5.0,contig_length=4)
                db.execute('INSERT INTO searched VALUES (1,1)');db.execute('INSERT INTO occurrences VALUES (1,?)',(json.dumps(payload),))
            result=audit(state,occ)
            self.assertEqual(result['missing_occurrences'],1)
            self.assertEqual(result['missing_by_task_status']['incorrectly_marked_complete'],1)
            self.assertEqual(result['missing_proteins'],['Mgnify_MGYP000000000001'])

    def test_exhausted_mgnify_transfer_can_recover_same_exact_ena_parent(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=common.Client(tmp)
            loc=dict(assembly_accession='ERZ1',pipeline_version=5.0,contig_name='ENA-UAFU01000450-UAFU01000450.1-original',contig_length=4,start=1,end=3)
            record=dict(nucleotide_id=loc['contig_name'],sequence='ACGT',location=loc)
            with patch('scripts.deepclust.common.nucleotide_common.mgnify_bulk_locations',return_value=[loc]),patch.object(client,'json',return_value={'data':[{'id':'MGYA1','attributes':{'pipeline-version':'5.0'}}]}),patch.object(client.session,'get',side_effect=[response(503) for _ in range(3)]),patch('scripts.deepclust.common.nucleotide_common.time.sleep'),patch('scripts.deepclust.common.nucleotide_common.mgnify_ena_contig',side_effect=[common.Unresolved('no_cached_exact_ENA_contig'),record]) as fallback:
                records=common.resolve_mgnify(client,'Mgnify_MGYP000000000001','A',Path(tmp))
            self.assertEqual(records[0]['sequence'],'ACGT');self.assertFalse(records.unresolved_occurrences)
            self.assertEqual(fallback.call_count,2);client.session.close()

    def test_file_audit_releases_read_cursor_before_slow_file_checks(self):
        with tempfile.TemporaryDirectory() as tmp:
            state=Path(tmp)/'state.sqlite';occ=Path(tmp)/'occ.sqlite';fasta=Path(tmp)/'contig.fna';fasta.write_text('>c\nACGT\n')
            loc=dict(assembly_accession='ERZ1',contig_name='c',start=1,end=3,strand=-1,pipeline_version=5.0)
            record=dict(nucleotide_id='c',header='c',location=loc,path=str(fasta),length=4,sha256=hashlib.sha256(b'ACGT').hexdigest())
            with contextlib.closing(sqlite3.connect(state)) as db, db:
                db.execute('CREATE TABLE tasks(protein,status,records)')
                db.executemany('INSERT INTO tasks VALUES (?,?,?)',[('Mgnify_MGYP000000000001','downloaded',json.dumps([record])),('Mgnify_MGYP000000000002','absent','[]')])
            with contextlib.closing(sqlite3.connect(occ)) as db, db:
                db.executescript('CREATE TABLE occurrences(protein_id,payload);CREATE TABLE searched(protein_id,occurrences);')
                payload=dict(loc,start_position=1,end_position=3,contig_length=4)
                db.executemany('INSERT INTO searched VALUES (?,?)',[(1,1),(2,0)]);db.execute('INSERT INTO occurrences VALUES (1,?)',(json.dumps(payload),))
            def reading(handle):
                with contextlib.closing(sqlite3.connect(state,timeout=0.1)) as writer, writer:writer.execute("UPDATE tasks SET status='updated' WHERE protein='Mgnify_MGYP000000000002'")
                return common.fasta_records(handle)
            with patch('scripts.deepclust.providers.mgnify.audit_mgnify_occurrences.fasta_records',side_effect=reading):result=audit(state,occ,verify_files=True,aggregate_fasta=fasta)
            self.assertEqual(result['verified_contig_files'],1);self.assertEqual(result['verified_aggregate_contigs'],1);self.assertEqual(result['missing_occurrences'],0)
            fasta.write_text('>c\nAAAA\n')
            with self.assertRaisesRegex(ValueError,'Aggregate FASTA record differs'):audit(state,occ,aggregate_fasta=fasta)


if __name__=='__main__':unittest.main()
