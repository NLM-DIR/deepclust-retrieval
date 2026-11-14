"""Full scaffold retrieval, official export ingestion and persistent cache safety."""

import csv
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from urllib.parse import parse_qs, urlencode, urlsplit

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.img_scaffold_cache import ScaffoldCache
from scripts.deepclust.providers.img.img_scaffold_retrieval import run
from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb, Page, export_control, selected_fasta
from scripts.deepclust.common.nucleotide_common import Unresolved
from scripts.deepclust.common.script_config import source_setting

BASE = 'https://img.jgi.doe.gov/cgi-bin/m/main.cgi'
GENE = 'Ga0000001_gene1'
TAXON = '3300000001'
DNA = 'ACGTACGTACGT'


class WebFixture:
    def __init__(self, challenge=False, short=False, multiple=False):
        self.calls = []
        self.selected = []
        self.challenge, self.short, self.multiple = challenge, short, multiple

    def request(self, method, url, params=None, data=None, **kwargs):
        self.calls.append((method, url, params, data))
        query = parse_qs(urlsplit(url).query)
        for k, v in params or data or []:
            query.setdefault(k, []).append(v)
        status = 200
        section = query.get('section', [''])[0]
        if self.challenge:
            status, text = 403, '<title>Just a moment...</title><script>cf-chl-test</script>'
        elif section in ('MetaGeneDetail', 'GeneDetail'):
            links = '<a href="?section=ScaffoldDetail&amp;scaffold_oid=contig1&amp;taxon_oid=' + TAXON + '">contig1</a>'
            if self.multiple:
                links += '<a href="?section=ScaffoldDetail&amp;scaffold_oid=contig2&amp;taxon_oid=' + TAXON + '">contig2</a>'
            text = '<table><tr><td>Gene ID</td><td>' + query['gene_oid'][0] + '</td></tr><tr><td>Genome ID</td><td>' + TAXON + '</td></tr><tr><td>Scaffold ID</td><td>' + links + '</td></tr></table>'
        elif section == 'ScaffoldDetail':
            scaffold = query['scaffold_oid'][0]
            text = ('<table><tr><td>Sequence Length</td><td>12 bp</td></tr></table>'
                    '<form method="post" action="main.cgi"><input type="hidden" name="section" value="fixtureDNA">'
                    '<input type="hidden" name="scaffold_oid" value="' + scaffold + '">'
                    '<input name="start_coord" value="1"><input name="end_coord" value="12">'
                    '<input type="submit" name="export" value="Fasta Nucleic Acid File"></form>')
        elif section == 'fixtureDNA':
            text = '>' + query['scaffold_oid'][0] + '\n' + (DNA[:6] if self.short else DNA) + '\n'
        else:
            raise AssertionError('Unexpected fixture request ' + url)
        return SimpleNamespace(status_code=status, text=text, content=text.encode(), headers={}, url=url, close=lambda: None)


class ImgScaffoldTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.input = self.root / 'hits.tsv'
        self.input.write_text('qseqid\tsseqid\tbitscore\tsequence\nq1\t' + GENE + '\t42\tMTEST\nq2\t' + GENE + '\t51\tMTEST\n')

    def tearDown(self):
        self.temp.cleanup()

    def args(self, name='out', **changes):
        values = dict(mode='retrieve', accessions=None, blast=self.input, protein_column='sseqid',
            headerless=False, fields=None, project=None, project_column=None, taxon_id=TAXON,
            taxon_column=None, taxon_map=None, catalogue=None, cache=self.root / 'cache',
            output=self.root / name, release='fixture_release', nucleotide_version=None,
            cookie_file=None, base_url=BASE, timeout=1, max_hops=3, batch_size=2,
            progress_seconds=60, request_interval=0, offline=False, resume=False, mapping=None, gff=None,
            fasta=None, fasta_url=None, source_url=None)
        values.update(changes)
        return SimpleNamespace(**values)

    def rows(self, name='out'):
        with (self.root / name / 'protein_to_contig.tsv').open() as handle:
            return list(csv.DictReader(handle, delimiter='\t'))

    def test_http_to_full_contig_cache_preserves_duplicates_and_sequence_then_offline_reuse(self):
        session = WebFixture()
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session', return_value=session):
            status = run(self.args())
        self.assertEqual((status['found_proteins'], status['full_contigs'], status['http_retrieved_scaffolds']), (1, 1, 1))
        self.assertEqual(len(session.calls), 3)
        self.assertEqual(session.calls[-1][0], 'post')
        self.assertEqual([(r['qseqid'], r['bitscore'], r['sequence']) for r in self.rows()], [('q1', '42', 'MTEST'), ('q2', '51', 'MTEST')])
        self.assertEqual(self.rows()[0]['img_contig_length'], '12')
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session') as factory:
            status = run(self.args('offline', offline=True))
        factory.return_value.request.assert_not_called()
        self.assertEqual(status['found_proteins'], 1)
        self.assertTrue((self.root / 'offline/full_contigs.fna').read_text().endswith(DNA + '\n'))

    def test_all_one_to_many_scaffolds_preserved(self):
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session', return_value=WebFixture(multiple=True)):
            status = run(self.args())
        self.assertEqual((status['found_proteins'], status['full_contigs'], status['mapping_rows']), (1, 2, 4))
        self.assertEqual({r['img_contig_id'] for r in self.rows()}, {'contig1', 'contig2'})

    def test_short_cds_is_rejected_and_not_cached_as_full_scaffold(self):
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session', return_value=WebFixture(short=True)):
            status = run(self.args())
        self.assertEqual(status['found_proteins'], 0)
        self.assertEqual(self.rows()[0]['img_status'], 'partial_scaffold_export')
        self.assertEqual(list((self.root / 'cache/scaffolds/objects').iterdir()), [])

    def test_authentication_failure_stops_network_batch_and_prepares_workspace_file(self):
        self.input.write_text('qseqid\tsseqid\nq1\t' + GENE + '\nq2\tGa0000001_gene2\n')
        session = WebFixture(challenge=True)
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session', return_value=session):
            status = run(self.args())
        self.assertEqual(len(session.calls), 1)
        self.assertEqual(status['counts'], {'browser_auth_required': 2})
        batch = self.root / 'out/workspace_gene_sets/batch_000001.tsv'
        self.assertIn(TAXON + ' assembled ' + GENE, batch.read_text())
        self.assertEqual(status['genes_ready_for_workspace_export'], 2)

    def test_official_gff_and_full_fasta_export_imports_without_network(self):
        gff = self.root / 'export.gff'
        gff.write_text('##gff-version 3\n##sequence-region contig1 1 12\ncontig1\tIMG\tCDS\t4\t9\t.\t+\t0\tID=' + GENE + '\n')
        fasta = self.root / 'export.fna'
        fasta.write_text('>contig1\n' + DNA + '\n')
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session') as factory:
            status = run(self.args(mode='ingest', gff=gff, fasta=fasta, source_url=BASE, offline=True))
        factory.return_value.request.assert_not_called()
        self.assertEqual(status['found_proteins'], 1)
        self.assertTrue((self.root / 'out/import_receipt.json').is_file())

    def test_gff_cds_end_is_not_assumed_to_be_full_scaffold_length(self):
        gff = self.root / 'export.gff'
        gff.write_text('contig1\tIMG\tCDS\t1\t12\t.\t+\t0\tID=' + GENE + '\n')
        fasta = self.root / 'export.fna'; fasta.write_text('>contig1\n' + DNA + '\n')
        with self.assertRaisesRegex(ValueError, 'explicit full length'):
            run(self.args(mode='ingest', gff=gff, fasta=fasta, source_url=BASE))
        self.assertEqual(json.loads((self.root / 'out/status.json').read_text())['status'], 'failed')

    def test_normalized_mapping_requires_all_scaffolds_before_cache_publication(self):
        mapping = self.root / 'official.tsv'
        mapping.write_text('taxon_oid\tgene_id\tscaffold_id\tlength\n' + TAXON + '\t' + GENE + '\tcontig1\t12\n' + TAXON + '\tgene2\tcontig2\t12\n')
        fasta = self.root / 'export.fna'; fasta.write_text('>contig1\n' + DNA + '\n')
        with self.assertRaisesRegex(ValueError, 'missing scaffolds'):
            run(self.args(mode='ingest', mapping=mapping, fasta=fasta, source_url=BASE))
        self.assertEqual(list((self.root / 'cache/scaffolds/objects').iterdir()), [])

    def test_gold_and_cached_alias_conflict_does_not_select_a_new_assembly(self):
        bulk = ProjectCache(self.root / 'cache'); bulk.project('Ga0000001', TAXON); bulk.db.close()
        gold = self.root / 'gold.sqlite'; db = sqlite3.connect(gold)
        db.execute('CREATE TABLE analysis_projects(gold_id TEXT PRIMARY KEY,img_taxon_ids TEXT)')
        db.execute('INSERT INTO analysis_projects VALUES (?,?)', ('Ga0000001', '3300000002')); db.commit(); db.close()
        status = run(self.args(mode='prepare', taxon_id=None, catalogue=gold))
        self.assertEqual(status['counts']['taxon_ambiguous'], 1)
        self.assertEqual(status['workspace_batches'], 0)

    def test_existing_project_cache_reused_without_new_download(self):
        bulk = ProjectCache(self.root / 'cache'); project = bulk.project('Ga0000001', TAXON)
        gff = self.root / 'genes.gff'; gff.write_text('contig1\tIMG\tCDS\t4\t9\t.\t+\t0\tID=' + GENE + '\n')
        fasta = self.root / 'assembly.fna'; fasta.write_text('>contig1\n' + DNA + '\n')
        gv, _, _ = bulk.fetch(project, 'gff', gff.as_uri(), 'genes.gff', 'gff', gff.stat().st_size)
        nv, _, _ = bulk.fetch(project, 'fna', fasta.as_uri(), 'assembly.fna', 'nucleotide', fasta.stat().st_size)
        bulk.index_project(project, gv, nv); bulk.db.close()
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session') as factory:
            status = run(self.args())
        factory.return_value.request.assert_not_called()
        self.assertEqual((status['found_proteins'], status['http_retrieved_scaffolds']), (1, 0))

    def test_cache_integrity_and_release_isolation(self):
        cache = ScaffoldCache(self.root / 'cache')
        cache.put('r1', TAXON, 'contig1', DNA, 12, [GENE], BASE, {'fixture': True})
        self.assertEqual(cache.get('r2', TAXON, GENE), [])
        with self.assertRaisesRegex(ValueError, 'Conflicting sequence'):
            cache.put('r1', TAXON, 'contig1', 'T' * 12, 12, [GENE], BASE, {})
        record = cache.get('r1', TAXON, GENE)[0]
        Path(record['cache_object']).write_text('>contig1\n' + 'T' * 12 + '\n')
        with self.assertRaisesRegex(ValueError, 'checksum mismatch'):
            cache.get('r1', TAXON, GENE)
        cache.db.close()

    def test_globally_unique_numeric_gene_resolves_taxon_and_reuses_cache(self):
        self.input.write_text('qseqid\tsseqid\nq1\t1234567890\n')
        session = WebFixture()
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session', return_value=session):
            status = run(self.args(taxon_id=None))
        self.assertEqual(status['found_proteins'], 1)
        self.assertIn('section=GeneDetail', session.calls[0][1])
        with patch('scripts.deepclust.providers.img.img_scaffold_web.requests.Session') as factory:
            status = run(self.args('numeric_offline', taxon_id=None, offline=True))
        factory.return_value.request.assert_not_called()
        self.assertEqual(status['found_proteins'], 1)

    def test_resume_rejects_changed_release_or_input(self):
        run(self.args(mode='prepare'))
        with self.assertRaisesRegex(ValueError, 'identical input'):
            run(self.args(mode='prepare', resume=True, release='changed_release'))

    def test_login_http_200_foreign_redirect_and_partial_window_are_rejected(self):
        session = WebFixture()
        web = ImgWeb(BASE, None, 1, 3, source_setting('img_scaffold_retrieval.py', 'queries'), 0, session)
        response = SimpleNamespace(status_code=200, text='<input name="jgi_sso">JGI ORCID Sign In', headers={}, url=BASE, close=lambda: None)
        with patch.object(session, 'request', return_value=response):
            with self.assertRaises(Unresolved) as error:
                web.request('get', BASE)
        self.assertEqual(error.exception.reason, 'browser_auth_required')
        with self.assertRaises(Unresolved) as error:
            web.request('get', 'https://elsewhere.invalid/download')
        self.assertEqual(error.exception.reason, 'external_redirect')
        page = Page('<form method="post"><input name="start_coord" value="4"><input name="end_coord" value="9"><input type="submit" name="x" value="Fasta Nucleic Acid File"></form>')
        with self.assertRaises(Unresolved) as error:
            export_control(page, BASE, 12)
        self.assertEqual(error.exception.reason, 'partial_scaffold_export')

    def test_javascript_openid_redirect_requires_browser_authentication(self):
        session = WebFixture()
        web = ImgWeb(BASE, None, 1, 3, source_setting('img_scaffold_retrieval.py', 'queries'), 0, session)
        text = "<script>window.open('https://auth.jgi.doe.gov/auth/realms/jgi-web/protocol/openid-connect/auth/?client_id=jgi-img&state=private-example', '_self');</script>"
        response = SimpleNamespace(status_code=200, text=text, headers={}, url=BASE, close=lambda: None)
        with patch.object(session, 'request', return_value=response):
            with self.assertRaises(Unresolved) as error: web.request('get', BASE)
        self.assertEqual(error.exception.reason, 'browser_auth_required')
        self.assertNotIn('private-example', error.exception.detail)

    def test_cookie_file_is_private_and_invalid_contents_are_not_in_error(self):
        cookies = self.root / 'cookies.txt'
        cookies.write_text('secret-token-should-not-be-logged\n')
        cookies.chmod(0o644)
        settings = source_setting('img_scaffold_retrieval.py', 'queries')
        with self.assertRaisesRegex(ValueError, 'private'):
            ImgWeb(BASE, cookies, 1, 3, settings, 0)
        cookies.chmod(0o600)
        with self.assertRaises(ValueError) as error:
            ImgWeb(BASE, cookies, 1, 3, settings, 0)
        self.assertNotIn('secret-token-should-not-be-logged', str(error.exception))

    def test_metagenome_detail_without_taxon_is_rejected_before_request(self):
        session = WebFixture()
        web = ImgWeb(BASE, None, 1, 3, source_setting('img_scaffold_retrieval.py', 'queries'), 0, session)
        for taxon in ('', 'None', 'unknown'):
            query = urlencode(dict(section='MetaGeneDetail', page='metaGeneDetail',
                                  gene_oid='SL_5KL_010_BRINEDRAFT_100359702', taxon_oid=taxon))
            with self.assertRaises(Unresolved) as error:
                web.request('get', BASE + '?' + query)
            self.assertEqual(error.exception.reason, 'taxon_required')
        self.assertEqual(session.calls, [])

    def test_http_200_embedded_server_failure_is_not_a_missing_gene(self):
        session = WebFixture()
        web = ImgWeb(BASE, None, 1, 3, source_setting('img_scaffold_retrieval.py', 'queries'), 0, session)
        text = ('<html>Status: 500\nContent-type: text/html\n<h1>Software error:</h1>'
                '<pre>DBD::Pg::st execute failed: private-backend-detail</pre></html>')
        response = SimpleNamespace(status_code=200, text=text, headers={}, url=BASE, close=lambda: None)
        with patch.object(session, 'request', return_value=response):
            with self.assertRaises(Unresolved) as error:
                web.request('get', BASE)
        self.assertEqual(error.exception.reason, 'server_application_error')
        self.assertNotIn('private-backend-detail', error.exception.detail)


if __name__ == '__main__':
    unittest.main()
