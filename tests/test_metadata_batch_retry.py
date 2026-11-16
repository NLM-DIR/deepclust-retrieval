from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch
from scripts.deepclust.retrieval import metadata_mapping as m


class BatchRetryTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.store=m.Store(Path(self.tmp.name)/'metadata.sqlite',1);self.addCleanup(self.store.close)

    def call(self,adapter,delays=(0,0)):
        with patch.dict(m.ADAPTERS,jgi=adapter),patch.object(m.time,'sleep') as sleep:
            m.retry_adapter_batch('jgi',['A','B'],{},None,{}, {},self.store,'scope',delays)
        return sleep

    def test_retry_only_failed_protein_after_checkpoint_preserves_partial_parents(self):
        calls=[];parent=m.record('S',10,'genomic_scaffold',{})
        def adapter(proteins,*args):
            calls.append(proteins)
            if len(calls)==1:return {'A':m.outcome([parent]),'B':m.outcome([parent],'sqlite_busy',False)}
            self.assertTrue(self.store.get('scope','jgi','A')['complete'])
            self.assertEqual(len(self.store.get('scope','jgi','B')['records']),1)
            return {'B':m.outcome([m.record('T',20,'genomic_scaffold',{})])}
        sleep=self.call(adapter)
        self.assertEqual(calls,[['A','B'],['B']]);sleep.assert_called_once_with(0)
        self.assertEqual({r['nucleotide_id'] for r in self.store.get('scope','jgi','B')['records']},{'S','T'})
        self.assertTrue(self.store.get('scope','jgi','B')['complete'])

    def test_transient_exception_has_bounded_retries_and_no_success_is_invented(self):
        error=sqlite3.OperationalError('database is locked');error.sqlite_errorcode=sqlite3.SQLITE_BUSY;error.sqlite_errorname='SQLITE_BUSY'
        with patch.dict(m.ADAPTERS,jgi=lambda *args:(_ for _ in ()).throw(error)),patch.object(m.time,'sleep') as sleep:
            m.retry_adapter_batch('jgi',['A'],{},None,{}, {},self.store,'scope',[1,2])
        self.assertEqual(sleep.call_count,2)
        result=self.store.get('scope','jgi','A');self.assertEqual(result['reason'],'sqlite_busy');self.assertFalse(result['complete'])

    def test_authentication_and_valid_absence_are_not_retried(self):
        for reasons in [('browser_auth_required','network_error'),('protein_not_returned_by_gene_search','mapping_unverified')]:
            calls=[]
            def adapter(proteins,*args):
                calls.append(proteins);return {p:m.outcome(reason=reason,complete=False) for p,reason in zip(proteins,reasons)}
            sleep=self.call(adapter);self.assertEqual(len(calls),1);sleep.assert_not_called()

    def test_nontransient_sqlite_error_is_not_retried(self):
        error=sqlite3.OperationalError('no such table: fixture');error.sqlite_errorcode=sqlite3.SQLITE_ERROR;error.sqlite_errorname='SQLITE_ERROR'
        with patch.dict(m.ADAPTERS,jgi=lambda *args:(_ for _ in ()).throw(error)),patch.object(m.time,'sleep') as sleep:
            m.retry_adapter_batch('jgi',['A'],{},None,{}, {},self.store,'scope',[0,0])
        sleep.assert_not_called();self.assertEqual(self.store.get('scope','jgi','A')['reason'],'sqlite_operational_error:SQLITE_ERROR')

    def test_result_store_lock_retries_write_without_repeating_adapter(self):
        calls=[];saved={}
        class DB:
            attempts=0
            def __enter__(self):
                self.attempts+=1
                if self.attempts==1:raise sqlite3.OperationalError('database is locked')
                return self
            def __exit__(self,*args):return False
        class Store:
            db=DB()
            def put(self,scope,provider,p,value,commit):saved[p]=value
        def adapter(proteins,*args):calls.append(proteins);return {p:m.outcome([m.record('S',10,'genomic_scaffold',{})]) for p in proteins}
        with patch.dict(m.ADAPTERS,jgi=adapter),patch.object(m.time,'sleep') as sleep:
            m.retry_adapter_batch('jgi',['A'],{},None,{}, {},Store(),'scope',[0])
        self.assertEqual(len(calls),1);self.assertIn('A',saved);sleep.assert_called_once_with(0)


if __name__=='__main__':unittest.main()
