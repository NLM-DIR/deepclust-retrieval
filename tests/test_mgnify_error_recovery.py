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


    def test_exact_ena_fallback_handles_compressed_assembly_and_rejects_wrong_version(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'archive.gz'
            with gzip.open(path,'wt') as f:f.write('>ENA|UAFU01000450|UAFU01000450.1 original contig\nACGT\n>other\nAAAA\n')
            client=SimpleNamespace(cache=Path(tmp),download=lambda *a,**k:path)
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
