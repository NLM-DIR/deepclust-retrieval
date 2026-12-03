"""Small in-memory checks for generic COG tree preparation."""
import importlib.util
import io
import contextlib
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PLOTS = ROOT / 'scripts' / 'deepclust' / 'plots'


def load(name):
    spec = importlib.util.spec_from_file_location(name, PLOTS / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class CogTreeWorkflowTests(unittest.TestCase):
    def test_score_and_significance_matrices_preserve_both_directions(self):
        module = load('prepare_cog_matrices')
        nodes = [{'id':'a'}, {'id':'b'}]
        records = [SimpleNamespace(id='a'), SimpleNamespace(id='b')]
        hits = 'a\ta\t0\t20\na\tb\t0.01\t8\nb\ta\t0.1\t6\nb\tb\t0\t20\n'
        with patch.object(module.SeqIO, 'parse', return_value=records), patch('builtins.open', return_value=io.StringIO(hits)):
            scores, significance = module.create_matrices(nodes, 'input.faa', 'hits.tsv')
        np.testing.assert_array_equal(scores, [[20,8],[6,20]])
        np.testing.assert_allclose(significance, [1])

    def test_incomplete_search_is_reported(self):
        module = load('prepare_cog_matrices')
        records = [SimpleNamespace(id='a'), SimpleNamespace(id='b')]
        with patch.object(module.SeqIO, 'parse', return_value=records), patch('builtins.open', return_value=io.StringIO('a\ta\t0\t20\n')):
            with self.assertRaisesRegex(ValueError, 'Missing 3 directional pairs'):
                module.create_matrices([{'id':'a'},{'id':'b'}], 'input.faa', 'hits.tsv')

    def test_retained_direct_and_inferred_distances(self):
        module = load('prepare_cog_fastme_matrix')
        scores = np.array([[20,8,0],[8,20,8],[0,8,20]],dtype=np.uint16)
        d = module.score_distances(scores,5,10)
        expected = 1-np.log1p(3)/np.log1p(5)
        self.assertAlmostEqual(d[0,1],expected)
        self.assertAlmostEqual(d[0,2],2*expected)
        np.testing.assert_allclose(d,d.T)

    def test_zero_length_links_and_disconnected_graph(self):
        module = load('prepare_cog_fastme_matrix')
        scores = np.array([[20,10,0],[10,20,10],[0,10,20]],dtype=np.uint16)
        np.testing.assert_allclose(module.score_distances(scores,5,10),0)
        with self.assertRaisesRegex(ValueError, 'disconnected'):
            module.score_distances(scores,11,20)

    def test_cog_labels_are_parameterized(self):
        template=(PLOTS/'cog_fastme_template.html').read_text()
        self.assertEqual(template.count('__COG_ID__'),2)
        self.assertEqual(template.count('__SEQUENCE_KIND__'),2)
        self.assertIn("offset===0?data.cog_id",template)
        script=(PLOTS/'cog_besthit_neighborhoods.js').read_text()
        self.assertIn("offset===0?neighborhoodData.cog_id",script)

    def test_neighborhood_direction_and_protein_level_assignment_union(self):
        module = load('cog_neighborhoods')
        genes=('left\t1..9\t+\tG1\tN1\tL.1\n'
               'center1\t10..20\t-\tG1\tN1\tP.1\n'
               'right\t21..30\t+\tG1\tN1\tR.1\n'
               'center2\t1..10\t+\tG2\tN2\tP.1\n')
        assignments=('center1,G1,P.1,10,1-10,10,COG0001\n'
                     'other,G3,P.1,10,1-10,10,COG0002\n')
        class Output(io.StringIO):
            def close(self):pass
        output=Output()
        def fake_open(path, mode='r', *args, **kwargs):
            if str(path)=='nodes':return io.StringIO('[{"source_protein_id":"P.1"}]')
            if str(path)=='assignments':return io.StringIO(assignments)
            if str(path)=='result' and mode=='x':return output
            raise AssertionError((path,mode))
        args=['cog_neighborhoods','--proteins','nodes','--genes','genes','--assignments','assignments',
              '--definitions-url','https://example.test/cogs','--output','result']
        with patch.object(sys,'argv',args),patch.object(module.Path,'exists',return_value=False), \
             patch('builtins.open',side_effect=fake_open),patch.object(module.gzip,'open',side_effect=lambda *a,**k:io.StringIO(genes)), \
             patch.object(module.urllib.request,'urlopen',return_value=io.BytesIO(b'COG0001\tK\tExample 1\nCOG0002\tL\tExample 2\n')), \
             contextlib.redirect_stdout(io.StringIO()):
            module.main()
        result=__import__('json').loads(output.getvalue())['neighborhoods']['P.1']
        first=next(x for x in result if x['assembly']=='G1')
        self.assertEqual([(g['offset'],g['protein']) for g in first['genes']],[(-1,'R.1'),(0,'P.1'),(1,'L.1')])
        for record in result:
            center=next(g for g in record['genes'] if g['offset']==0)
            self.assertEqual(center['cogs'],['COG0001','COG0002'])

    def test_sequence_workflow_plans_without_writes_and_passes_parameters(self):
        module = load('build_cog_trees_from_sequences')
        args=['workflow','--cog-id','COG0001','--sequence-kind','protein','--trees','both',
              '--fasta','/data/seq.faa','--nodes','/data/nodes.json','--neighborhoods','/data/neighbors.json',
              '--output-dir','/data/results','--mmseqs-work','/data/mmseqs',
              '--mmseqs','/tools/mmseqs','--fastme','/tools/fastme','--graphviz','/tools/neato',
              '--threads','4','--max-seqs','3','--prefilter-mode','2','--evalue','10',
              '--score-min','5','--score-max','20','--layout-seed','7']
        with patch.object(sys,'argv',args+['--plan']), patch.object(module,'validate_args',return_value=3), \
             patch.object(module,'run_command') as execute, patch.object(Path,'mkdir') as mkdir, contextlib.redirect_stdout(io.StringIO()):
            module.main()
        execute.assert_not_called();mkdir.assert_not_called()
        commands=[]
        with patch.object(sys,'argv',args+['--run']), patch.object(module,'validate_args',return_value=3), \
             patch.object(Path,'exists',return_value=False), patch.object(Path,'mkdir'), \
             patch.object(Path,'open',return_value=io.StringIO()), \
             patch.object(module,'run_command',side_effect=lambda cmd,stdout=None:commands.append([str(x) for x in cmd])), \
             contextlib.redirect_stdout(io.StringIO()):
            module.main()
        self.assertEqual(len(commands),7)
        self.assertEqual(commands[0][0],'/tools/mmseqs')
        self.assertIn('--prefilter-mode',commands[0])
        self.assertEqual(commands[5][0],'/tools/fastme')
        for command in (commands[3],commands[6]):
            self.assertIn('COG0001',command)
            self.assertIn('protein',command)


if __name__ == '__main__':
    unittest.main()
