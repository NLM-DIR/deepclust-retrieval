"""Concurrent retrieval preserves links and builds shared assembly indexes once."""
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import sqlite3
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch, MagicMock

import scripts.deepclust.common.nucleotide_common as common
class MgnifyParallelTests(unittest.TestCase):
    def test_separate_jobs_reuse_one_explicit_http_cache(self):
        with tempfile.TemporaryDirectory() as temporary:
            base=Path(temporary); shared=base/'shared'; url='https://fixture/source'
            body=MagicMock(headers={'Content-Length':'4'},url=url)
            body.iter_content.return_value=iter([b'ACGT'])
            first=common.Runner(SimpleNamespace(root=base/'one',mapping=None,http_cache=shared),'topaz')
            second=common.Runner(SimpleNamespace(root=base/'two',mapping=None,http_cache=shared),'topaz')
            try:
                with patch.object(first.client,'request',return_value=body) as request:
                    path=first.client.download(url)
                with patch.object(second.client,'request',side_effect=AssertionError('Must reuse shared object')):
                    self.assertEqual(second.client.download(url),path)
                self.assertEqual(path.read_bytes(),b'ACGT')
                self.assertEqual(request.call_count,1)
                self.assertFalse((base/'one/cache').exists())
                self.assertFalse((base/'two/cache').exists())
            finally:
                for runner in (first,second):runner.db.close();runner.client.session.close()

    def test_missing_or_job_local_http_cache_fails_before_creating_files(self):
        with tempfile.TemporaryDirectory() as temporary:
            base=Path(temporary); output=base/'run'
            for cache in (None,output,output/'cache'):
                with self.subTest(cache=cache):
                    with self.assertRaisesRegex(ValueError,'http-cache'):
                        common.Runner(SimpleNamespace(root=output,mapping=None,http_cache=cache),'topaz')
                    self.assertFalse(output.exists())

    def test_two_workers_share_one_decompression_and_validated_fasta_index(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);compressed=root/'assembly.gz'
            with gzip.open(compressed,'wt') as handle:
                handle.write('>first\nACGT\n>second\nAAAA\n')
            client=SimpleNamespace(download=lambda url:compressed)
            opener=gzip.open
            def retrieve(identifier):
                fasta,index=common.make_catalogue_index(client,'fixture',True)
                try:return common.catalogue_record(fasta,index,identifier)
                finally:index.close()
            with patch('scripts.deepclust.common.nucleotide_common.gzip.open',wraps=opener) as opened:
                with ThreadPoolExecutor(max_workers=2) as pool:
                    results=list(pool.map(retrieve,['first','second']))
            self.assertEqual(results,[('first','ACGT'),('second','AAAA')])
            self.assertEqual(opened.call_count,1)

    def test_parallel_results_commit_links_on_main_thread_and_keep_failures(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)/'run';folder=root/'mgnify';folder.mkdir(parents=True)
            (folder/'proteins.tsv').write_text('protein_id\tsequence\tpriority\n'
                +'\n'.join(f'Mgnify_MGYP{i:012d}\tMPEP\t{i}' for i in range(4))+'\n')
            args=SimpleNamespace(root=root,http_cache=root.parent/'shared',mapping=None,gff=None,fasta=None,mgnify_cache=root/'assemblies',
                                 retry_unresolved=False,limit=0,mgnify_workers=2)
            counters=dict(active=0,peak=0);lock=threading.Lock()
            def resolve(client,protein,expected,cache):
                with lock:
                    counters['active']+=1;counters['peak']=max(counters['peak'],counters['active'])
                try:
                    time.sleep(.03)
                    number=int(protein[-1])
                    if number==2:raise common.Unresolved('fixture_missing','exact source unavailable')
                    identifier='shared' if number<2 else 'other'
                    return [dict(nucleotide_id=identifier,header=identifier,sequence='ACGT',
                                 source_url='fixture',evidence='official fixture mapping')]
                finally:
                    with lock:counters['active']-=1
            runner=common.Runner(args,'mgnify')
            with patch('scripts.deepclust.common.nucleotide_common.resolve_mgnify',side_effect=resolve):runner.run()
            self.assertEqual(counters['peak'],2)
            self.assertEqual(dict(runner.db.execute('select status,count(*) from tasks group by status')),
                             {'downloaded':3,'fixture_missing':1})
            self.assertEqual(runner.db.execute('select count(*) from contigs').fetchone()[0],2)
            lines=(folder/'protein_to_contig.tsv').read_text().splitlines()
            self.assertEqual(len(lines),4)
            self.assertIn('fixture_missing',(folder/'unresolved.tsv').read_text())
            runner.db.close()

    def test_partial_occurrences_are_exported_and_remain_unresolved(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'run';folder=root/'mgnify';folder.mkdir(parents=True)
            (folder/'proteins.tsv').write_text('protein_id\tsequence\tpriority\np\tM\t1\n')
            args=SimpleNamespace(root=root,http_cache=root.parent/'shared',mapping=None,gff=None,fasta=None,mgnify_cache=root/'assemblies',retry_unresolved=False,limit=0,mgnify_workers=1)
            runner=common.Runner(args,'mgnify')
            records=common.MgnifyResults([dict(nucleotide_id='contig',header='contig',sequence='ACGT',source_url='fixture',evidence='official')],[dict(reason='request_error',location={'contig_name':'other'})])
            with patch.object(runner,'resolve',return_value=records):runner.run()
            self.assertEqual(runner.db.execute('SELECT status FROM tasks').fetchone()[0],'partially_downloaded')
            self.assertIn('contig',(folder/'protein_to_contig.tsv').read_text())
            self.assertIn('partially_downloaded',(folder/'unresolved.tsv').read_text())
            runner.db.close();runner.client.session.close()

    def test_main_worker_retry_keeps_prior_links_when_every_new_request_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'run';folder=root/'mgnify';folder.mkdir(parents=True)
            (folder/'proteins.tsv').write_text('protein_id\tsequence\tpriority\np\tM\t1\n')
            args=SimpleNamespace(root=root,http_cache=root.parent/'shared',mapping=None,gff=None,fasta=None,mgnify_cache=root/'assemblies',retry_unresolved=False,limit=0,mgnify_workers=1)
            runner=common.Runner(args,'mgnify');runner.seed()
            stored=runner.store(dict(nucleotide_id='saved',header='saved',sequence='ACGT',source_url='fixture',evidence='official'))
            import json
            runner.db.execute("UPDATE tasks SET status='partially_downloaded',records=?",(json.dumps([stored]),));runner.db.commit()
            args.retry_unresolved=True
            with patch.object(runner,'resolve',side_effect=TimeoutError('fixture interrupted transfer')):runner.run()
            status,records=runner.db.execute('SELECT status,records FROM tasks').fetchone()
            self.assertEqual(status,'partially_downloaded');self.assertEqual(json.loads(records),[stored])
            self.assertIn('saved',(folder/'protein_to_contig.tsv').read_text())
            runner.db.close();runner.client.session.close()


if __name__=='__main__':unittest.main()
