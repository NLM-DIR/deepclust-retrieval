"""Regression checks for color/legend agreement in exact-pair graphs."""
from html.parser import HTMLParser
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import matplotlib
from matplotlib.colors import to_hex
from matplotlib.figure import Figure
import numpy as np

from scripts.deepclust.plots.plot_hmm_exact_pair_graph import draw, region_heatmap_data


class Edges(HTMLParser):
    def __init__(self):
        super().__init__()
        self.edges = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == 'path' and attrs.get('class') == 'edge':
            self.edges.append(attrs)


class ExactPairGraphColors(unittest.TestCase):
    def test_clustered_heatmap_excludes_missing_from_denominator(self):
        names = ['A', 'B', 'C', 'D']
        pairs = [dict(model_a='A', model_b='B', eligible=2, overlapping_regions=1),
                 dict(model_a='A', model_b='C', eligible=3, overlapping_regions=0),
                 dict(model_a='B', model_b='C', eligible=0, overlapping_regions=0)]
        fractions, counts, eligible, present, tree, order = region_heatmap_data(names, pairs, 'average', 'euclidean')
        self.assertEqual(fractions[0, 1], .5)
        self.assertEqual(fractions[1, 0], .5)
        self.assertEqual(fractions[0, 2], 0)
        self.assertTrue(np.isnan(fractions[1, 2]))
        self.assertTrue(present[1, 2])
        self.assertFalse(present[0, 3])
        self.assertTrue(np.isnan(fractions[0, 3]))
        self.assertTrue(np.all(np.isnan(fractions.diagonal())))
        self.assertEqual(set(order), set(range(4)))
        repeat = region_heatmap_data(names, pairs, 'average', 'euclidean')
        np.testing.assert_array_equal(order, repeat[-1])
        with self.assertRaises(ValueError):
            region_heatmap_data(names, [dict(model_a='A', model_b='B', eligible=0, overlapping_regions=1)], 'average', 'euclidean')

    def test_edge_colors_match_opaque_legend_in_png_and_html(self):
        nodes = [dict(model='A', partners=2, proteins=101),
                 dict(model='B', partners=2, proteins=10001),
                 dict(model='C', partners=2, proteins=10100),
                 dict(model='Isolated', partners=0, proteins=0)]
        pairs = [dict(model_a='A', model_b='B', unique_proteins=1),
                 dict(model_a='A', model_b='C', unique_proteins=100),
                 dict(model_a='B', model_b='C', unique_proteins=10000)]
        figures, pages = [], []
        # Inspect actual drawing artists without creating any files.
        with patch.object(Figure, 'savefig', lambda fig, *a, **kw: figures.append(fig)):
            draw(nodes, pairs, 10101, 'unused.png', SimpleNamespace(write_text=pages.append))
        fig = figures[0]
        patches = fig.axes[0].patches
        self.assertEqual(len(patches), 3)
        colors = matplotlib.colormaps['viridis']
        # 1, 100 and 10,000 are the endpoints and midpoint on a log scale.
        for artist, v in zip(patches, [0.0, 0.5, 1.0]):
            self.assertEqual(artist.get_alpha(), 1)
            np.testing.assert_allclose(artist.get_edgecolor(), colors(v))
        self.assertLess(patches[0].get_linewidth(), patches[1].get_linewidth())
        self.assertLess(patches[1].get_linewidth(), patches[2].get_linewidth())
        self.assertIn(10000, fig.axes[1].get_xticks())
        parser = Edges(); parser.feed(pages[0])
        self.assertEqual(len(parser.edges), 3)
        for edge, v, count in zip(parser.edges, [0.0, 0.5, 1.0], [1, 100, 10000]):
            self.assertEqual(float(edge['opacity']), 1)
            self.assertEqual(edge['stroke'], to_hex(colors(v)))
            self.assertEqual(int(edge['data-count']), count)
        self.assertIn('Isolated (0)', pages[0])
        self.assertNotIn('style.opacity', pages[0])
        self.assertIn("e.style.display=hit?'':'none'", pages[0])


if __name__ == '__main__':
    unittest.main()
