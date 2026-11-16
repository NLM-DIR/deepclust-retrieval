import csv
import json
from pathlib import Path
import sqlite3
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.img.img_batch_mapping import discover_taxa
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.providers.img.img_contig_cache import ContigCache
from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.retrieve_img_batch import run, resolve_taxa
from scripts.deepclust.common.nucleotide_common import Unresolved

REPO = Path(__file__).resolve().parents[1]
SETTINGS = json.loads((REPO/'scripts/deepclust/source_releases.json').read_text())['img_scaffold_retrieval.py']['queries']
BASE = 'https://example.org/cgi-bin/mer/main.cgi'
NATIVE = 'legacy_sample_1002'
PROTEIN = 'Environmental_JGI_Aquatic_' + NATIVE
ROW = dict(protein=PROTEIN, native=NATIVE, taxon='')


def record(native=NATIVE, taxon='12'):
    return dict(GeneID=f'{taxon} assembled {native}',
        GeneIDDisp=f'<a href="?section=MetaGeneDetail&page=metaGeneDetail&taxon_oid={taxon}&data_type=assembled&gene_oid={native}">{native}</a>',
        Genome='Fixture genome', GeneProductName='Fixture recombinase')


class TaxonDiscoveryTests(unittest.TestCase):
    def test_unreadable_batch_retried_then_success_is_returned(self):
        failures={};cfg=dict(self.cfg,retry_delays_seconds=[3])
        with patch('scripts.deepclust.providers.img.img_batch_mapping._discover_taxa_request',
                   side_effect=[Unresolved('html_table_unrecognized','fixture'), {PROTEIN:{'12'}}]) as request, \
             patch('scripts.deepclust.providers.img.img_batch_mapping.time.sleep') as sleep:
            self.assertEqual(discover_taxa(cfg,SETTINGS,[ROW],self.cache,failures=failures),{PROTEIN:{'12'}})
        self.assertEqual(request.call_count,2);sleep.assert_called_once_with(3)
        self.assertEqual(failures,{})

    def candidate_row(self):
        return dict(protein='X_JGI_Ga123J456_789',native='Ga123J456_789',taxon='',
                    catalogue_candidates=[dict(taxon='12',gold_id='Ga123',project_name='fixture',project_type='Metatranscriptome Analysis')])

    def candidate_lookup(self, rows, *, gene='Ga123J456_789', taxon='12', authenticated=True):
        calls=[]
        class Web:
            def __init__(self,*args):
                self.base_url=BASE;self.session=SimpleNamespace(close=lambda:None)
            def request(self,method,url,fields=()):
                calls.append(url)
                if url==BASE:return ('<a href="?logout=1">Logout</a>' if authenticated else 'Login',url)
                return (f'<table><tr><th>Gene ID</th><td>{gene}</td></tr><tr><th>Taxon ID</th><td>{taxon}</td></tr></table>',url)
        failures={}
        with patch('scripts.deepclust.providers.img.img_batch_mapping.ImgWeb',Web), \
             patch('scripts.deepclust.providers.img.img_batch_mapping._discover_taxa_request',
                   side_effect=lambda c,s,rs,ca:{r['protein']:set() for r in rs}) as search:
            result=discover_taxa(dict(self.cfg,mapping_workers=3),SETTINGS,rows,self.cache,failures=failures)
        return result,failures,calls,search.call_count

    def test_catalogue_candidate_verified_without_changing_native_or_global_search(self):
        row=self.candidate_row();result,failures,calls,searches=self.candidate_lookup([row])
        self.assertEqual(result,{row['protein']:{'12'}});self.assertEqual(failures,{})
        self.assertEqual(searches,0);self.assertIn('gene_oid=Ga123J456_789',calls[1])
        saved=json.loads(self.cache.db.execute('select evidence_json from protein_taxa').fetchone()[0])
        self.assertEqual(saved['project_type'],'Metatranscriptome Analysis')
        self.assertEqual(row['project_metadata']['gold_id'],'Ga123')
        self.assertEqual(self.cache.db.execute('select count(*) from relationships').fetchone()[0],0)

    def test_catalogue_candidate_wrong_gene_or_taxon_never_cached(self):
        for options in [dict(gene='Ga123_789'),dict(taxon='99')]:
            with self.subTest(options=options):
                row=self.candidate_row();result,errors,_,searches=self.candidate_lookup([row],**options)
                self.assertFalse(result[row['protein']]);self.assertEqual(searches,1)
                self.assertTrue(errors);self.assertFalse(self.cache.taxa(row['protein'],row['native']))

    def test_catalogue_auth_failure_does_not_try_global_search(self):
        row=self.candidate_row();result,errors,calls,searches=self.candidate_lookup([row],authenticated=False)
        self.assertFalse(result[row['protein']]);self.assertEqual(errors[row['protein']],'browser_auth_required')
        self.assertEqual(len(calls),1);self.assertEqual(searches,0)

    def test_catalogue_multiple_candidates_with_unreadable_one_not_promoted(self):
        row=self.candidate_row();row['catalogue_candidates'].append(dict(row['catalogue_candidates'][0],taxon='13'))
        result,errors,_,_=self.candidate_lookup([row])
        self.assertFalse(result[row['protein']]);self.assertTrue(errors)
        self.assertFalse(self.cache.taxa(row['protein'],row['native']))

    def test_catalogue_thousand_inputs_use_shared_cache_and_exact_observations(self):
        rows=[dict(self.candidate_row(),protein='P'+str(i)) for i in range(1000)]
        result,errors,_,searches=self.candidate_lookup(rows)
        self.assertEqual(len(result),1000);self.assertTrue(all(v=={'12'} for v in result.values()))
        self.assertFalse(errors);self.assertEqual(searches,0)
        self.assertEqual(self.cache.db.execute('select count(*) from protein_taxa').fetchone()[0],1000)

    def test_composite_project_is_candidate_until_exact_taxon_verified(self):
        gold=self.root/'gold.sqlite'
        with sqlite3.connect(gold) as con:
            con.execute('create table analysis_projects(gold_id text primary key,name text,type text,img_taxon_ids text)')
            con.execute('insert into analysis_projects values (?,?,?,?)',('Ga123','fixture','Metatranscriptome Analysis','12'))
        con.close()
        projects=ProjectCache(self.root/'projects');self.addCleanup(projects.db.close)
        row=self.candidate_row();protein=row['protein']
        first=resolve_taxa([protein],self.cache,projects,gold)[protein]
        self.assertEqual(first['taxon'],'');self.assertEqual(first['native'],row['native'])
        self.assertEqual(first['catalogue_candidates'],row['catalogue_candidates'])
        self.candidate_lookup([first])
        second=resolve_taxa([protein],self.cache,projects,gold)[protein]
        self.assertEqual(second['taxon'],'12');self.assertNotIn('catalogue_candidates',second)
        self.assertEqual(second['project_metadata']['project_type'],'Metatranscriptome Analysis')

    def test_exhausted_batch_does_not_hide_successes_or_skip_later_batches(self):
        rows=[dict(ROW,protein='P'+str(i),native='G'+str(i)) for i in range(6)]
        cfg=dict(self.cfg,mapping_batch_size=2,retry_delays_seconds=[0,0]);calls=[];failures={}
        def request(config,settings,group,cache):
            calls.append([r['protein'] for r in group])
            if group[0]['protein']=='P2':raise Unresolved('html_table_unrecognized','fixture')
            return {r['protein']:{'12'} for r in group}
        with patch('scripts.deepclust.providers.img.img_batch_mapping._discover_taxa_request',side_effect=request):
            result=discover_taxa(cfg,SETTINGS,rows,self.cache,failures=failures)
        self.assertEqual(calls,[['P0','P1'],['P2','P3'],['P2','P3'],['P2','P3'],['P4','P5']])
        self.assertEqual(failures,{'P2':'html_table_unrecognized','P3':'html_table_unrecognized'})
        self.assertEqual([p for p,taxa in result.items() if taxa],['P0','P1','P4','P5'])

    def test_auth_failure_stops_remaining_discovery_batches_without_retry(self):
        rows=[dict(ROW,protein='P'+str(i),native='G'+str(i)) for i in range(3)];failures={}
        with patch('scripts.deepclust.providers.img.img_batch_mapping._discover_taxa_request',
                   side_effect=Unresolved('browser_auth_required','fixture')) as request:
            result=discover_taxa(dict(self.cfg,retry_delays_seconds=[0]),SETTINGS,rows,self.cache,failures=failures)
        self.assertEqual(request.call_count,1)
        self.assertEqual(failures,{r['protein']:'browser_auth_required' for r in rows})
        self.assertTrue(all(not x for x in result.values()))

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.cache = MappingCache(self.root/'mappings.sqlite', 10)
        self.addCleanup(self.cache.close)
        self.cfg = dict(base_url=BASE,cookie_file=str(self.root/'private.cookies'),timeout=[1,1],
            max_hops=2,request_interval=0,retry_delays_seconds=[],mapping_batch_size=1)

    def fake(self, records, auth=True, no_results=False):
        calls = []
        class Web:
            def __init__(self, *args):
                self.base_url = BASE
                self.session = SimpleNamespace(close=lambda: None)
            def request(self, method, url, fields=()):
                calls.append((method,url,fields))
                if method == 'get' and url == BASE:
                    return ('<a href="?logout=1">Logout</a>' if auth else '<h1>Login</h1>', url)
                if method == 'post':
                    return ('No results returned.' if no_results else 'search table', url)
                raise AssertionError('Unexpected request')
        return Web, calls

    def lookup(self, records, **options):
        web,calls = self.fake(records, **options)
        with patch('scripts.deepclust.providers.img.img_batch_mapping.ImgWeb',web), \
             patch('scripts.deepclust.providers.img.img_batch_mapping.table_records',return_value=records):
            value = discover_taxa(self.cfg,SETTINGS,[ROW],self.cache)
        return value,calls

    def test_exact_search_persists_taxon_name_and_genome_before_scaffold_mapping(self):
        result,calls = self.lookup([record()])
        self.assertEqual(result,{PROTEIN:{'12'}})
        self.assertEqual([c[0] for c in calls],['get','post'])
        fields = dict(calls[1][2])
        self.assertEqual(fields['constructedQuickQuery'],f'(g.gene_oid_list [ {NATIVE} ])')
        self.assertEqual(self.cache.taxa(PROTEIN,NATIVE),{'12'})
        saved = json.loads(self.cache.db.execute('select evidence_json from protein_taxa').fetchone()[0])
        self.assertEqual(saved['genome'],'Fixture genome')
        self.assertEqual(self.cache.annotation('12',NATIVE)['gene_name'],'Fixture recombinase')
        self.assertEqual(self.cache.db.execute('select count(*) from relationships').fetchone()[0],0)

    def test_auth_failure_prevents_search_and_negative_cache(self):
        web,calls = self.fake([],auth=False)
        with patch('scripts.deepclust.providers.img.img_batch_mapping.ImgWeb',web):
            with self.assertRaises(Unresolved) as error:
                discover_taxa(self.cfg,SETTINGS,[ROW],self.cache)
        self.assertEqual(error.exception.reason,'browser_auth_required')
        self.assertEqual(len(calls),1)
        self.assertEqual(calls[0][:2],('get',BASE))
        self.assertEqual(self.cache.taxa(PROTEIN,NATIVE),set())

    def test_missing_and_ambiguous_are_distinct(self):
        empty,_ = self.lookup([],no_results=True)
        self.assertEqual(empty,{PROTEIN:set()})
        ambiguous,_ = self.lookup([record(taxon='12'),record(taxon='13')])
        self.assertEqual(ambiguous,{PROTEIN:{'12','13'}})

    def test_wrong_identity_or_link_never_enters_cache(self):
        for bad in [record(native='OTHER'),dict(record(),GeneIDDisp=record(taxon='99')['GeneIDDisp']),
                    dict(record(),GeneIDDisp=record()['GeneIDDisp'].replace('?section','https://other.invalid/?section'))]:
            with self.subTest(bad=bad),self.assertRaises(Unresolved):
                self.lookup([record(),bad])
            self.assertEqual(self.cache.taxa(PROTEIN,NATIVE),set())

    def test_numeric_gene_uses_only_its_official_same_origin_genome_link(self):
        row=dict(protein='Environmental_JGI_12345',native='12345',taxon='')
        rec=dict(GeneID='12345',GeneIDDisp='<a href="?section=GeneDetail&gene_oid=12345">12345</a>',
                 GenomeDisp='<a href="?taxon_oid=12">Fixture genome</a>',Genome='Fixture genome')
        web,_=self.fake([rec])
        with patch('scripts.deepclust.providers.img.img_batch_mapping.ImgWeb',web), \
             patch('scripts.deepclust.providers.img.img_batch_mapping.table_records',return_value=[rec]):
            self.assertEqual(discover_taxa(self.cfg,SETTINGS,[row],self.cache),{row['protein']:{'12'}})
        rec['GenomeDisp']='<a href="https://other.invalid/?taxon_oid=99">Wrong genome</a>'
        with patch('scripts.deepclust.providers.img.img_batch_mapping.ImgWeb',web), \
             patch('scripts.deepclust.providers.img.img_batch_mapping.table_records',return_value=[rec]):
            with self.assertRaises(Unresolved):discover_taxa(self.cfg,SETTINGS,[row],self.cache)
        self.assertEqual(self.cache.taxa(row['protein'],row['native']),{'12'})

    def test_batch_driver_discovers_maps_exports_and_reuses_without_http(self):
        projects = ProjectCache(self.root/'projects')
        projects.db.close()
        gold = sqlite3.connect(self.root/'gold.sqlite')
        gold.execute('create table analysis_projects(gold_id text,img_taxon_ids text)')
        gold.close()
        inp = self.root/'input.tsv'
        inp.write_text('protein\tnote\n'+PROTEIN+'\tkeep me\n')
        cfg = json.loads((REPO/'config/img-retrieval-batch.example.json').read_text())
        cfg.update(input=str(inp),output=str(self.root/'output'),protein_column='protein',
            mapping_cache=str(self.cache.path),sequence_database=str(self.root/'sequences.sqlite'),
            sequence_objects=str(self.root/'objects'),project_cache=str(self.root/'projects'),
            catalogue=str(self.root/'gold.sqlite'),metadata_directory=str(self.root/'metadata'),prior_exports=[])
        cfg['mapping'].update(self.cfg,mapping_cache=str(self.cache.path),mapping_cache_timeout_seconds=10,
            source_settings=str(REPO/'scripts/deepclust/source_releases.json'),request_log=str(self.root/'requests.jsonl'))
        # A prior failed run must not prevent mapping after taxon discovery succeeds.
        out = Path(cfg['output']);out.mkdir()
        state = sqlite3.connect(out/'state.sqlite')
        state.execute('create table failures(key text primary key,reason text,checked text)')
        state.execute('insert into failures values (?,?,?)',(PROTEIN,'taxon_not_in_official_catalogues','fixture'))
        state.commit();state.close()
        web,calls = self.fake([record()])
        def mapping(args):
            config,settings,rows = args
            self.assertEqual(rows,[dict(ROW,taxon='12')])
            self.cache.remember(rows[0],[dict(scaffold='S',length=4,url=BASE)],BASE,verified_now=False)
            return [dict(row=rows[0],links=[dict(scaffold='S',length=4)],status='mapped')]
        dna = ContigCache(cfg['sequence_database'],cfg['sequence_objects'],10)
        dna.put('12','S',4,'ACGT','fixture');dna.close()
        with patch('scripts.deepclust.providers.img.img_batch_mapping.ImgWeb',web), \
             patch('scripts.deepclust.providers.img.img_batch_mapping.table_records',return_value=[record()]), \
             patch('scripts.deepclust.providers.img.retrieve_img_batch.map_batch',side_effect=mapping):
            run(cfg)
        self.assertEqual((out/'full_contigs.fna').read_text(),'>12|S\nACGT\n')
        summary=json.loads((out/'completion.json').read_text())
        self.assertEqual(summary['recovered_proteins'],1)
        # In this temporary fixture only, drop the parent mapping to verify
        # that discovery metadata alone avoids another remote gene search.
        with self.cache.db:
            self.cache.db.execute('delete from relationships')
        with patch('scripts.deepclust.providers.img.retrieve_img_batch.discover_taxa',side_effect=AssertionError('Unexpected search')), \
             patch('scripts.deepclust.providers.img.retrieve_img_batch.map_batch',side_effect=mapping):
            run(cfg)
        with patch('scripts.deepclust.providers.img.retrieve_img_batch.discover_taxa',side_effect=AssertionError('Unexpected search')), \
             patch('scripts.deepclust.providers.img.retrieve_img_batch.map_batch',side_effect=AssertionError('Unexpected mapping')):
            run(cfg)
        self.assertEqual(len(calls),2)


if __name__ == '__main__':
    unittest.main()
