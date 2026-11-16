import contextlib
import csv
import io
import json
from pathlib import Path
import sqlite3
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch, Mock

from scripts.deepclust.retrieval import metadata_mapping as m


class MetadataMappingTests(unittest.TestCase):
    def test_img_entry_point_uses_configured_parallel_batches_and_discovers_taxa(self):
        for workers in (1, 5, 10):
            with self.subTest(workers=workers), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                options = dict(mapping_cache=str(root/'img.sqlite'), cache_timeout_seconds=30,
                    project_cache=str(root/'projects'), catalogue=str(root/'catalogue.sqlite'),
                    mapping=dict(mapping_workers=workers, mapping_batch_size=50,
                        source_settings=str(Path(m.__file__).parents[1]/'source_releases.json')))
                path=root/'img.json';path.write_text(json.dumps(options))
                cfg=self.config();cfg['providers']['jgi']=dict(config=str(path))
                sizes=[]; state=dict(active=0, peak=0); lock=threading.Lock()
                class FakeBatch:
                    def __init__(self, *args): pass
                    def map_rows(self, rows):
                        with lock:
                            sizes.append(len(rows));state['active']+=1
                            state['peak']=max(state['peak'],state['active'])
                        time.sleep(0.03)
                        with lock: state['active']-=1
                        return [dict(row=r, links=[dict(scaffold='S'+r['native'],length=100,url='https://example.org/')]) for r in rows]
                    def close(self): pass
                def taxa(proteins, *args):
                    return {p:dict(protein=p,native=p,taxon='' if p=='P0' else '1',reason='unknown') for p in proteins}
                with patch('scripts.deepclust.providers.img.img_project_cache.ProjectCache'), \
                     patch('scripts.deepclust.providers.img.retrieve_img_batch.resolve_taxa',side_effect=taxa), \
                     patch('scripts.deepclust.providers.img.img_batch_mapping.discover_taxa',return_value={'P0':{'1'}}) as discover, \
                     patch('scripts.deepclust.providers.img.img_batch_mapping.BatchMapper',FakeBatch):
                    status,report=self.execute(root,[('P'+str(i),'jgi') for i in range(511)],cfg)
                self.assertEqual(status,0)
                self.assertEqual(report['providers']['jgi']['mapped_with_length'],511)
                self.assertEqual(sum(sizes),511)
                self.assertEqual(max(sizes),50)
                self.assertGreater(state['peak'],1 if workers>1 else 0)
                self.assertLessEqual(state['peak'],workers)
                discover.assert_called_once()

    def config(self):
        return dict(contact_email='fixture@example.org', max_parallel_providers=2, progress_seconds=1,
            sources_file=None, defaults_file=None, mapping_only=dict(batch_size=50,cache_timeout_seconds=30),
            providers={'agnostos':{},'nr':dict(mapping_mode='public_only'),'mgnify':{}})

    def execute(self, root, rows, cfg=None, output='out', plan=False):
        cfg = cfg or self.config()
        inp=root/'ids.txt'; inp.write_text('\n'.join(p for p,_ in rows)+'\n')
        config=root/'config.json'; config.write_text(json.dumps(cfg))
        args=SimpleNamespace(input=inp,config=config,cache=root/'cache',output=root/output,provider=None,plan=plan)
        with contextlib.redirect_stdout(io.StringIO()):
            status=m.run(args,cfg,rows)
        return status, json.loads((args.output/'report.json').read_text()) if not plan else None

    def test_thousands_batch_restart_duplicates_and_bounded_file_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); rows=[('protein_'+str(i),'agnostos') for i in range(5001)]
            rows += [rows[0],('unknown','unknown')]
            batches=[]
            def adapter(proteins,*args):
                batches.append(len(proteins))
                return {p:m.outcome([m.record('contig_'+p,100,'genomic_scaffold',{}),
                    m.record('other_'+p,200,'genomic_scaffold',{})]) for p in proteins}
            with patch.dict(m.ADAPTERS,agnostos=adapter):
                status,report=self.execute(root,rows)
                self.assertEqual(status,1) # unsupported ID retained with a reason
                self.assertEqual(report['input_rows'],5003)
                self.assertEqual(report['unique_proteins'],5002)
                self.assertEqual(report['mapping_rows'],10004)
                self.assertEqual(max(batches),50)
                self.assertEqual(sum(batches),5001)
                self.assertLess(len([p for p in root.rglob('*') if p.is_file()]),20)
                self.assertFalse(list(root.rglob('*.fna')))
                batches.clear()
                self.execute(root,rows,output='second')
                self.assertEqual(batches,[]) # common cache reused across jobs
            with (root/'out/protein_to_nucleotide.tsv').open() as f:
                records=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(records),10005)
            self.assertEqual(records[-1]['protein_id'],'unknown')
            self.assertTrue(records[-1]['reason'])

    def test_transient_batch_failure_retries_only_incomplete_on_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);rows=[(str(i),'agnostos') for i in range(101)];calls=[]
            def adapter(proteins,*args):
                calls.extend(proteins)
                if proteins[0]=='50':raise TimeoutError()
                return {p:m.outcome([m.record('c'+p,30,'genomic_scaffold',{})]) for p in proteins}
            with patch.dict(m.ADAPTERS,agnostos=adapter):self.execute(root,rows)
            self.assertEqual(len(calls),101) # continues to third batch after error
            calls.clear()
            def repaired(proteins,*args):
                calls.extend(proteins)
                return {p:m.outcome([m.record('c'+p,30,'genomic_scaffold',{})]) for p in proteins}
            with patch.dict(m.ADAPTERS,agnostos=repaired):status,report=self.execute(root,rows)
            self.assertEqual(status,0);self.assertEqual(len(calls),50)
            self.assertEqual(report['providers']['agnostos']['mapped_with_length'],101)

    def test_partial_metadata_survives_failure_and_conflicting_lengths_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            store=m.Store(Path(tmp)/'m.sqlite',30)
            try:
                r=m.record('c',123,'genomic_scaffold',{})
                store.put('v','p','id',m.outcome([r],complete=False))
                value=store.put('v','p','id',m.outcome(reason='timeout',complete=False))
                self.assertEqual(value['records'][0]['nucleotide_length'],123)
                with self.assertRaises(ValueError):
                    store.put('v','p','id',m.outcome([dict(r,nucleotide_length=122)]))
            finally:store.close()

    def test_plan_no_files_and_changed_request_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);rows=[('id','unknown')]
            self.execute(root,rows,plan=True)
            self.assertFalse((root/'cache').exists());self.assertFalse((root/'out').exists())
            self.execute(root,rows)
            with self.assertRaisesRegex(ValueError,'different input'):
                self.execute(root,[('other','unknown')])

    def test_missing_provider_configuration_file_does_not_abort_other_providers(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.config();cfg['providers']['jgi']=dict(config=str(root/'absent.json'))
            def good(proteins,*args):
                return {p:m.outcome([m.record('c',100,'genomic_scaffold',{})]) for p in proteins}
            with patch.dict(m.ADAPTERS,agnostos=good):
                status,report=self.execute(root,[('a','agnostos'),('b','jgi')],cfg)
            self.assertEqual(status,1)
            self.assertEqual(report['providers']['agnostos']['mapped_with_length'],1)
            self.assertEqual(report['providers']['jgi']['unresolved'],1)

    def test_invalid_lengths_rejected_without_rounding(self):
        for value in (True,0,-1,1.5,'unknown'):
            with self.subTest(value=value), self.assertRaises(ValueError):
                m.record('c',value,'genomic_scaffold',{})

    def test_metadata_client_prohibits_download_and_dna_efetch(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=m.MetadataClient(tmp,m._load('runtime_defaults.json'),m._load('source_releases.json'),'fixture@example.org')
            try:
                with self.assertRaises(RuntimeError):client.download('https://example.org/a.fna')
                with self.assertRaises(RuntimeError):client.text('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=X')
            finally:client.session.close()

    def test_exact_ncbi_version_and_full_summary_length_only(self):
        client=Mock();client.json.return_value={'result':{'uids':['1','2'],
            '1':{'accessionversion':'AB123456.2','slen':100},
            '2':{'accessionversion':'CD123456.1','slen':200}}}
        sources=m._load('source_releases.json')
        rows=m.ncbi_summaries(client,['AB123456.1','CD123456.1'],sources,'fixture@example.org',50)
        self.assertNotIn('AB123456.1',rows);self.assertEqual(rows['CD123456.1']['length'],200)

    def test_mgnify_does_not_use_cds_span_as_length(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=Mock();client.json.return_value=dict(mgyp='MGYP000000000123',study_assembly_contigs=[
                dict(assembly_accession='ERZ1',contig_name='c',start=1,end=900)])
            value=m.mgnify(['Mgnify_MGYP000000000123'],dict(cache=tmp),client,self.config(),m._load('source_releases.json'))
            row=value['Mgnify_MGYP000000000123']
            self.assertIsNone(row['records'][0]['nucleotide_length'])
            self.assertEqual(row['status'],'length_unresolved');self.assertFalse(row['complete'])

    def test_mgnify_complete_index_multiple_occurrences_no_http(self):
        with tempfile.TemporaryDirectory() as tmp:
            sources=m._load('source_releases.json');release=sources['mgnify_bulk_mapping.py']['RELEASE']
            db=sqlite3.connect(Path(tmp)/('occurrences.'+release+'.sqlite'))
            db.executescript('CREATE TABLE searched(protein_id INTEGER);CREATE TABLE occurrences(occurrence_id INTEGER,protein_id INTEGER,payload TEXT);')
            db.execute('INSERT INTO searched VALUES(123)')
            for i in range(2):db.execute('INSERT INTO occurrences VALUES(?,?,?)',(i,123,json.dumps(dict(assembly_accession='ERZ'+str(i),contig_name='c',contig_length=1000+i))))
            db.commit();db.close();client=Mock()
            value=m.mgnify(['Mgnify_MGYP000000000123'],dict(cache=tmp),client,self.config(),sources)
            self.assertEqual(len(value['Mgnify_MGYP000000000123']['records']),2)
            self.assertTrue(value['Mgnify_MGYP000000000123']['complete']);client.json.assert_not_called()

    def test_nr_public_precedes_internal_and_preserves_union(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg=self.config();settings=dict(mapping_mode='public_then_internal',internal_config=str(Path(tmp)/'i.json'))
            Path(settings['internal_config']).write_text(json.dumps(dict(connection_script='/unused',sql_client='/unused')))
            events=[];client=Mock(root=Path(tmp))
            def public(*args):events.append('public');return [dict(nucleotide_accession='AA123456.1',public_mapping_complete=True)]
            def internal(*args,**kwargs):
                events.append('internal');self.assertFalse(kwargs['retain_query_files'])
                return {'WP_123456.1':[dict(nucleotide_accession='BB123456.1',nucleotide_length=200)]},{},[]
            with patch.object(m.common,'map_nr_public',side_effect=public), patch('scripts.deepclust.providers.ncbi.nr_internal_id.internal_links',side_effect=internal), patch.object(m,'ncbi_summaries',return_value={'AA123456.1':dict(length=100,metadata={'biomol':'genomic'})}):
                result=m.nr(['NR_WP_123456.1'],settings,client,cfg,m._load('source_releases.json'))
            self.assertEqual(events,['public','internal'])
            self.assertEqual({r['nucleotide_id'] for r in result['NR_WP_123456.1']['records']},{'AA123456.1','BB123456.1'})

    def test_auth_failure_stops_further_live_batches(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg=self.config();cfg['providers']['jgi']={};calls=[]
            def blocked(proteins,*args):
                calls.append(1)
                return {p:m.outcome(reason='browser_auth_required',complete=False) for p in proteins}
            with patch.dict(m.ADAPTERS,jgi=blocked):
                self.execute(root,[(str(i),'jgi') for i in range(101)],cfg)
            self.assertEqual(len(calls),1)

if __name__=='__main__': unittest.main()
