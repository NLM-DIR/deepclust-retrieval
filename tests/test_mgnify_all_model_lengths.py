import sqlite3
import unittest
import json
from pathlib import Path
import tempfile
from scripts.deepclust.plots.fit_mgnify_scaffold_length_tail import fit_histogram, run as plot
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

    def test_combined_plot_preserves_scopes_and_writes_only_one_image(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);receipts=[]
            for name,model,selected,lengths in [('small','A',2,{}),('large','B',100,{100:80,1000:10,10000:1}),('repr','B',4,{100:3})]:
                data=dict(stage='complete',config=dict(model=model,color='#4477AA',output_png=str(root/(name+'.png'))),
                          selected_proteins=selected,proteins_with_valid_lengths=sum(lengths.values()),
                          plotted_links=sum(lengths.values()),**summarize(lengths,4,[50,99]))
                p=root/(name+'.json');p.write_text(json.dumps(data));receipts.append(str(p))
            cfg=dict(receipts=receipts[:2],additional_receipts=[dict(receipt=receipts[2],scope='representatives only')],
                     line_color='#ce561c',line_width=1,output_receipt=str(root/'result.json'),
                     combined_figure=dict(output_png=str(root/'combined.png'),columns=2,panel_inches=[4,4],header_inches=1,
                         dpi=60,font_size=7,title_fontsize=12,primary_scope='full members',title='Fixture',subtitle='Saved metadata'))
            result=plot(cfg)
            self.assertEqual(result['database_queries'],0)
            self.assertEqual([(x['model'],x['selection_scope']) for x in result['regressions']],
                             [('B','full members'),('A','full members'),('B','representatives only')])
            self.assertEqual(result['regressions'][1]['status'],'no_valid_lengths')
            self.assertEqual([p.name for p in root.glob('*.png')],['combined.png'])
            before=(root/'combined.png').read_bytes()
            data=json.loads(Path(receipts[0]).read_text());data['plotted_links']=10;Path(receipts[0]).write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError,'reconcile'):plot(cfg)
            self.assertEqual((root/'combined.png').read_bytes(),before)


if __name__=='__main__':unittest.main()
