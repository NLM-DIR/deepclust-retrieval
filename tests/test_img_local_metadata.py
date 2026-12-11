import unittest
import json
import os
import tempfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pyarrow as pa
import pyarrow.dataset as ds

from scripts.deepclust.providers.img.img_local_metadata import cache_export_mappings
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.retrieval import metadata_mapping
from scripts.deepclust.providers.img import map_img_requested_proteins


class LocalIMGMetadataTests(unittest.TestCase):
    def setUp(self):
        self.cache = MappingCache(':memory:', 2)
        self.config = dict(protein_directory=str(Path(__file__).parent),
                           samples_parquet=__file__,
                           release='test-export', batch_rows=2, use_threads=False)
        rows = [
            dict(protein_id='Ga12_33', taxon_id=100, scaffold_id='scafA', scaffold_length=500,
                 start_coord=2, end_coord=40, strand='+'),
            dict(protein_id='amb', taxon_id=200, scaffold_id='scafB', scaffold_length=700,
                 start_coord=1, end_coord=20, strand='-'),
            dict(protein_id='amb', taxon_id=300, scaffold_id='scafC', scaffold_length=800,
                 start_coord=1, end_coord=20, strand='+'),
            dict(protein_id='unknown', taxon_id=400, scaffold_id='legacy', scaffold_length=None,
                 start_coord=1, end_coord=20, strand='+'),
            dict(protein_id='conflict', taxon_id=500, scaffold_id='scafD', scaffold_length=900,
                 start_coord=1, end_coord=20, strand='+'),
            dict(protein_id='conflict', taxon_id=500, scaffold_id='scafD', scaffold_length=901,
                 start_coord=1, end_coord=20, strand='+'),
        ]
        self.dataset = ds.dataset(pa.Table.from_pylist(rows))
        self.samples = pa.table(dict(taxon_id=[100,200,300,400,500],
            analysis_type=['Metagenome Analysis']*5))

    def tearDown(self):
        self.cache.close()

    def lookup(self, proteins, resolved):
        with patch('pyarrow.dataset.dataset', return_value=self.dataset), \
                patch('pyarrow.parquet.read_table', return_value=self.samples):
            return cache_export_mappings(proteins, resolved, self.cache, self.config)

    def test_exact_id_preserved_and_unmatched_id_not_inferred(self):
        original = 'Environmental_JGI_Ga12_33'
        result = self.lookup([original, 'Ga12_330'], {
            original: dict(taxon='', reason=''), 'Ga12_330': dict(taxon='', reason='')})
        self.assertEqual(result['stored'], 1)
        self.assertEqual(self.cache.lookup('100', 'Ga12_33')['links'][0]['scaffold'], 'scafA')
        row = self.cache.db.execute('select protein,native from relationships').fetchone()
        self.assertEqual((row['protein'], row['native']), (original, 'Ga12_33'))
        self.assertNotIn('Ga12_330', result['matches'])

    def test_ambiguous_taxa_missing_length_and_conflicting_lengths_are_not_cached(self):
        names = ['amb', 'unknown', 'conflict']
        result = self.lookup(names, {x: dict(taxon='', reason='') for x in names})
        self.assertEqual(result['ambiguous'], 1)
        self.assertEqual(result['stored'], 0)
        self.assertIn('unknown', result['matches'])
        self.assertEqual(self.cache.db.execute('select count(*) from relationships').fetchone()[0], 0)

    def test_known_taxon_disambiguates_exact_identifier(self):
        result = self.lookup(['amb'], {'amb': dict(taxon='300', reason='')})
        self.assertEqual(result['stored'], 1)
        self.assertEqual(self.cache.lookup('300', 'amb')['links'][0]['scaffold'], 'scafC')

    def test_explicit_native_field_keeps_original_input_id(self):
        result = self.lookup(['input-id'], {'input-id': dict(native='Ga12_33', taxon='100', reason='')})
        self.assertEqual(result['stored'], 1)
        row = self.cache.db.execute('select protein,native from relationships').fetchone()
        self.assertEqual((row['protein'], row['native']), ('input-id', 'Ga12_33'))

    def test_metadata_adapter_returns_local_mapping_without_online_lookup(self):
        protein = 'Environmental_JGI_Ga12_33'
        option = dict(mapping_cache=':memory:', cache_timeout_seconds=2,
            project_cache='fixture', catalogue='fixture', local_metadata_export=self.config,
            mapping=dict(source_settings='source-settings.json', mapping_batch_size=10,
                         mapping_workers=1))
        row = dict(protein=protein, native='Ga12_33', taxon='100', reason='', project_metadata={})
        cfgtext = { 'img-config.json': json.dumps(option),
            'source-settings.json': json.dumps({'img_scaffold_retrieval.py': {'queries': {}}}) }
        project = Mock()
        mapper = Mock()
        def read_text(path, *args, **kwargs):
            return cfgtext[path.name]
        with patch.object(Path, 'read_text', read_text), \
             patch('pyarrow.dataset.dataset', return_value=self.dataset), \
             patch('pyarrow.parquet.read_table', return_value=self.samples), \
             patch('scripts.deepclust.providers.img.img_project_cache.ProjectCache', return_value=project), \
             patch('scripts.deepclust.providers.img.retrieve_img_batch.resolve_taxa', return_value={protein: row}), \
             patch('scripts.deepclust.providers.img.img_batch_mapping.ParallelBatchMapper', return_value=mapper):
            result = metadata_mapping.img([protein], {'config':'img-config.json'}, None, {}, {})
        self.assertEqual(result[protein]['records'][0]['nucleotide_id'], 'scafA')
        self.assertEqual(result[protein]['records'][0]['sequence_kind'], 'genomic_scaffold')
        self.assertTrue(result[protein]['complete'])
        self.assertEqual(metadata_mapping.img_export_sequence_kind({'analysis_type':'Metatranscriptome Analysis'}), 'transcript_contig')
        self.assertEqual(metadata_mapping.img_export_sequence_kind({'analysis_type':'Combined Assembly'}), 'original_scaffold')
        mapper.map_rows.assert_not_called()

    def test_direct_mapper_uses_export_without_constructing_remote_mapper(self):
        scratch = os.environ.get('DEEPCLUST_TEST_TMP_ROOT')
        if not scratch:
            self.skipTest('DEEPCLUST_TEST_TMP_ROOT must name an explicit VAST fixture directory')
        with tempfile.TemporaryDirectory(dir=scratch) as tmp:
            root=Path(tmp); inp=root/'input.tsv'
            inp.write_text('protein\tnative\ttaxon\ninput-id\tGa12_33\t100\n')
            source=root/'sources.json'
            source.write_text(json.dumps({'img_scaffold_retrieval.py': {'queries': {}}}))
            cfg=dict(input=str(inp), output=str(root/'output'),
                unmapped_output=str(root/'output'/'unmapped.tsv'), source_settings=str(source),
                mapping_cache=str(root/'mapping.sqlite'), mapping_cache_timeout_seconds=2,
                mapping_workers=1, mapping_method='expanded_table', mapping_batch_size=10,
                local_metadata_export=self.config)
            fake_hash=SimpleNamespace(sha256=lambda data:SimpleNamespace(hexdigest=lambda:'fixture'))
            with patch.object(map_img_requested_proteins, 'hashlib', fake_hash), \
                 patch('pyarrow.dataset.dataset', return_value=self.dataset), \
                 patch('pyarrow.parquet.read_table', return_value=self.samples), \
                 patch.object(map_img_requested_proteins, 'BatchMapper') as remote:
                map_img_requested_proteins.run(cfg)
            remote.assert_not_called()
            status=json.loads((root/'output'/'status.json').read_text())
            self.assertEqual(status['mapped_proteins'],1)
            self.assertEqual(status['local_export_mapped'],1)

    def test_direct_mapper_falls_back_when_export_lacks_length(self):
        scratch = os.environ.get('DEEPCLUST_TEST_TMP_ROOT')
        if not scratch:
            self.skipTest('DEEPCLUST_TEST_TMP_ROOT must name an explicit VAST fixture directory')
        with tempfile.TemporaryDirectory(dir=scratch) as tmp:
            root=Path(tmp); inp=root/'input.tsv'
            inp.write_text('protein\tnative\ttaxon\ninput-id\tunknown\t400\n')
            source=root/'sources.json'
            source.write_text(json.dumps({'img_scaffold_retrieval.py': {'queries': {}}}))
            cfg=dict(input=str(inp), output=str(root/'output'),
                unmapped_output=str(root/'output'/'unmapped.tsv'), source_settings=str(source),
                mapping_cache=str(root/'mapping.sqlite'), mapping_cache_timeout_seconds=2,
                mapping_workers=1, mapping_method='expanded_table', mapping_batch_size=10,
                local_metadata_export=self.config)
            fake_hash=SimpleNamespace(sha256=lambda data:SimpleNamespace(hexdigest=lambda:'fixture'))
            remote_mapper=Mock()
            remote_mapper.map_rows.return_value=[dict(row=dict(protein='input-id',native='unknown',taxon='400'),
                links=[dict(scaffold='legacy',length=100,url='fixture')],source='fixture',mapping_cache_hit=False)]
            with patch.object(map_img_requested_proteins, 'hashlib', fake_hash), \
                 patch('pyarrow.dataset.dataset', return_value=self.dataset), \
                 patch('pyarrow.parquet.read_table', return_value=self.samples), \
                 patch.object(map_img_requested_proteins, 'BatchMapper', return_value=remote_mapper):
                map_img_requested_proteins.run(cfg)
            remote_mapper.map_rows.assert_called_once()
            self.assertEqual(remote_mapper.map_rows.call_args.args[0][0]['native'], 'unknown')
            self.assertEqual(json.loads((root/'output'/'status.json').read_text())['mapped_proteins'],1)


if __name__ == '__main__':
    unittest.main()
