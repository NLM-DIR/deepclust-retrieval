import unittest
from scripts.deepclust.plots.plot_hmm_model_trees import count_sets, trees


class ModelTrees(unittest.TestCase):
    def fixture(self):
        rows=[dict(model_count=len(m.split(';')),proteins=n,models=m)
              for m,n in [('A',2),('B',1),('A;B;C',3),('A;B',1),('D',1)]]
        return count_sets(rows,['A','B','C','D'])

    def test_all_memberships_and_singletons_define_jaccard(self):
        totals,pairs,counts=self.fixture()
        self.assertEqual(dict(totals),dict(A=6,B=5,C=3,D=1))
        self.assertEqual(counts['unique_proteins'],8)
        ab=next(p for p in pairs if (p['model_a'],p['model_b'])==('A','B'))
        self.assertEqual(ab['shared_proteins'],4)
        self.assertAlmostEqual(ab['jaccard'],4/7)
        self.assertEqual(counts['pair_membership_sum'],10)

    def test_actual_model_nodes_and_containment_parent_choice(self):
        totals,pairs,_=self.fixture();chosen,mst,forest=trees(totals,pairs,.9)
        self.assertEqual([(e['parent'],e['child']) for e in chosen],[('B','C')])
        self.assertEqual(set(forest),set(totals));self.assertEqual(set(mst),set(totals))
        self.assertEqual(mst.number_of_edges(),3)
        self.assertEqual(sum(d['shared']==0 for _,_,d in mst.edges(data=True)),1)
        self.assertAlmostEqual(mst.size(weight='weight'),.6+4/7)

    def test_equal_size_sets_do_not_invent_parenthood(self):
        totals,pairs,_=count_sets([dict(model_count=2,proteins=5,models='A;B')],['A','B'])
        chosen,mst,_=trees(totals,pairs,.9)
        self.assertEqual(chosen,[])
        self.assertEqual(mst['A']['B']['weight'],1)


if __name__=='__main__':unittest.main()
