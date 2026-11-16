"""Historical assembly tables preserve IDs and never masquerade as contigs."""
import gzip
import hashlib
import json
import os
import sys
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from scripts.deepclust.providers.mgnify.mgnify_assembly_index import build,AssemblyIndex
from scripts.deepclust.providers.mgnify.probe_mgnify_legacy import indexed_assemblies,main as probe_main
from scripts.deepclust.retrieval.metadata_mapping import mgnify_assembly_fallback,outcome,Store,record


class AssemblyIndexTests(unittest.TestCase):
    def setUp(self):
        parent=Path(os.environ.get('DEEPCLUST_TEST_TMP_ROOT',str(Path.cwd()/'.test-work')))
        parent.mkdir(parents=True,exist_ok=True)
        self.tmp=tempfile.TemporaryDirectory(dir=parent);self.root=Path(self.tmp.name)
        self.source=self.root/'source.gz'
        with gzip.open(self.source,'wt') as out:
            out.write('MGYP000000000001\tERZ1;ERZ2;ERZ1\nMGYP000000000002\tNA;ERZ3\nMGYP000000000003\tNA\n')
        url='https://fixture/source.gz';md5=hashlib.md5(self.source.read_bytes()).hexdigest()
        receipt=self.root/'download.json';receipt.write_text(json.dumps(dict(path=str(self.source),bytes=self.source.stat().st_size,source=dict(md5=md5,source=dict(url=url)),sha256=hashlib.sha256(self.source.read_bytes()).hexdigest())))
        self.cfg=dict(output_directory=str(self.root/'index'),source=dict(path=str(self.source),download_receipt=str(receipt),url=url,bytes=self.source.stat().st_size,md5=md5),release='fixture',native_source=str(Path('src/deepclust/index_mgnify_assemblies.cpp').resolve()),compiler='g++',expected_rows=3,cache_kib=4096,commit_rows=2,benchmark_proteins=2,delete_source_after_validation=True)

    def tearDown(self):self.tmp.cleanup()

    def test_lossless_table_batch_fallback_and_no_archive_required(self):
        result=build(self.cfg);self.assertFalse(self.source.exists());self.assertEqual(result['validation']['rows'],3)
        index=AssemblyIndex(self.root/'index',4096)
        try:
            values,stats=index.lookup(['Mgnify_MGYP000000000001','MGYP000000000002','MGYP000000000003','MGYP000000000099'])
            self.assertEqual(values['Mgnify_MGYP000000000001']['raw_assembly_accessions'],'ERZ1;ERZ2;ERZ1')
            self.assertEqual(values['Mgnify_MGYP000000000001']['assembly_accessions'],['ERZ1','ERZ2'])
            self.assertEqual(values['MGYP000000000002']['missing_assembly_tokens'],1)
            self.assertTrue(values['MGYP000000000003']['found']);self.assertFalse(values['MGYP000000000099']['found'])
            with self.assertRaises(ValueError):index.lookup(['HostAssociated_JGI_loc_123'])
            client=SimpleNamespace(_mgnify_assemblies=index)
            prior={'Mgnify_MGYP000000000001':outcome(reason='not_present_in_pinned_release'),'MGYP000000000099':outcome(reason='not_present_in_pinned_release')}
            mapped=mgnify_assembly_fallback(prior,dict(legacy_assembly_index=str(self.root/'index')),client)
            value=mapped['Mgnify_MGYP000000000001'];self.assertEqual(value['status'],'assembly_only');self.assertFalse(value['complete'])
            self.assertEqual([r['assembly'] for r in value['records']],['ERZ1','ERZ2'])
            self.assertTrue(all(r['nucleotide_id']=='' and r['nucleotide_length'] is None for r in value['records']))
        finally:index.close()
        ids=self.root/'ids';ids.write_text('1\n2\n99\n1\n');out=self.root/'matches'
        with patch('requests.get',side_effect=AssertionError('No HTTP expected')):
            stats=indexed_assemblies(self.root/'index',ids,out,self.root/'lookup.json',2,4096,'fixture',self.cfg['source'])
        self.assertEqual(stats['matched_rows'],2)
        self.assertEqual(out.read_text(),'MGYP000000000001\tERZ1;ERZ2;ERZ1\nMGYP000000000002\tNA;ERZ3\n')
        config=self.root/'probe.json'
        config.write_text(json.dumps(dict(release='fixture',range_download={},mapping_batch_size=2,sqlite_cache_kib=4096,
            files=[dict(self.cfg['source'],name='mgy_assemblies.tsv.gz',assembly_index=str(self.root/'index'))])))
        argv=['probe','--config',str(config),'--cache',str(self.root/'cache'),'--ids',str(ids),
              '--output',str(self.root/'probe'),'--scanner',str(self.root/'absent-scanner')]
        with patch.object(sys,'argv',argv),patch('scripts.deepclust.providers.mgnify.probe_mgnify_legacy.cache_ranges',side_effect=AssertionError('No redownload')):
            probe_main()
        self.assertEqual((self.root/'probe/mgy_assemblies.tsv.gz.matches.tsv').read_text(),out.read_text())
        self.assertEqual(build(self.cfg)['status'],'complete')

    def test_wrong_expected_count_retains_archive_and_withholds_completion(self):
        self.cfg['expected_rows']=4
        with self.assertRaises(Exception):build(self.cfg)
        self.assertTrue(self.source.exists());self.assertFalse((self.root/'index/complete.json').exists())

    def test_verified_contig_supersedes_provisional_assembly_without_false_length_gap(self):
        store=Store(self.root/'results.sqlite',1)
        try:
            store.put('scope','mgnify','MGYP000000000001',outcome([dict(nucleotide_id='',nucleotide_length=None,
                assembly='ERZ1',sequence_kind='assembly_only')],'assembly_found_contig_unresolved',False))
            value=store.put('scope','mgnify','MGYP000000000001',outcome([record('contig1',400,'processed_assembly_contig',{},assembly='ERZ1')]))
            self.assertEqual(value['status'],'mapped');self.assertTrue(value['complete']);self.assertEqual(len(value['records']),1)
        finally:store.close()

    def test_gzip_corruption_retains_archive_and_withholds_completion(self):
        raw=bytearray(self.source.read_bytes());raw[-8]^=1;self.source.write_bytes(raw)
        with self.assertRaises(Exception):build(self.cfg)
        self.assertTrue(self.source.exists());self.assertFalse((self.root/'index/complete.json').exists())


if __name__=='__main__':unittest.main()
