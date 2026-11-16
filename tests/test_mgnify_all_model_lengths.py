import sqlite3
import unittest
from scripts.deepclust.plots.fit_mgnify_scaffold_length_tail import fit_histogram
from scripts.deepclust.plots.plot_mgnify_all_model_lengths import bulk_lengths, summarize


class AllModelLengthTests(unittest.TestCase):
    def connection(self):
        con=sqlite3.connect(':memory:')
        con.execute('PRAGMA temp_store=MEMORY')
        con.executescript('CREATE TABLE links(protein_id INTEGER,contig_id INTEGER,PRIMARY KEY(protein_id,contig_id)) WITHOUT ROWID;'
                          'CREATE TABLE scaffolds(contig_id INTEGER PRIMARY KEY,contig_length INTEGER);')
        self.addCleanup(con.close)
        return con

    def test_shared_models_contigs_multiple_parents_and_invalid_lengths(self):
        con=self.connection()
        con.executemany('INSERT INTO links VALUES (?,?)',[(1,10),(1,11),(2,10),(3,12),(4,13)])
        con.executemany('INSERT INTO scaffolds VALUES (?,?)',[(10,100),(11,0),(12,300)])
        result,details=bulk_lengths(con,{1:1,2:3,3:2,4:2,5:1,6:4},3,1000,lambda *a,**k:None)
        self.assertEqual(details,{'distinct_contigs':4,'distinct_protein_contig_links':5})
        self.assertEqual([d['selected_proteins'] for d in result],[3,3,1])
        self.assertEqual([d['proteins_with_links'] for d in result],[2,3,0])
        self.assertEqual([d['proteins_with_valid_lengths'] for d in result],[2,2,0])
        self.assertEqual([d['invalid_length_links'] for d in result],[1,1,0])
        self.assertEqual([dict(d['lengths']) for d in result],[{100:2},{100:1,300:1},{}])
        self.assertEqual(con.execute('PRAGMA temp_store').fetchone()[0],2)

    def test_membership_above_64_bits(self):
        con=self.connection()
        con.execute('INSERT INTO links VALUES(1,10)');con.execute('INSERT INTO scaffolds VALUES(10,777)')
        result,_=bulk_lengths(con,{1:(1<<69)|1},70,1000,lambda *a,**k:None)
        self.assertEqual(result[69]['proteins_with_valid_lengths'],1)
        self.assertEqual(dict(result[69]['lengths']),{777:1})
        self.assertEqual(result[0]['plotted_links'],1)
        self.assertEqual(result[68]['plotted_links'],0)

    def test_empty_and_single_length_histograms(self):
        self.assertEqual(summarize({},60,[50,99])['histogram_counts'],[])
        d=summarize({100:6},60,[50,99])
        self.assertEqual(sum(d['histogram_counts']),6)
        self.assertEqual(d['stats']['percentiles_bp'],{'50':100.,'99':100.})
        self.assertEqual(d['stats']['minimum_bp'],d['stats']['maximum_bp'])

    def test_tail_fit_and_insufficient_data(self):
        fit=fit_histogram([1000,100,10,1],[1,10,100,1000,10000])
        self.assertEqual(fit['status'],'fitted')
        self.assertAlmostEqual(fit['slope'],-1)
        self.assertAlmostEqual(fit['r_squared'],1)
        self.assertEqual(fit_histogram([],[])['status'],'no_valid_lengths')
        self.assertEqual(fit_histogram([6],[100,101])['status'],'insufficient_populated_tail_bins')
        self.assertEqual(fit_histogram([1,1,1],[1,2,3,4])['status'],'constant_tail_bin_counts')


if __name__=='__main__':unittest.main()
