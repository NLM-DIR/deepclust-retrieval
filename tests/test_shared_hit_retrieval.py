import sys
import unittest
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from audit_shared_hit_retrieval import summarize


class SharedRetrievalTests(unittest.TestCase):
    def test_shared_scaffold_is_counted_once_but_both_proteins_are_recovered(self):
        record=dict(id='contig',sha256='checksum',kind='full')
        observations={p:dict(status='downloaded',reason='',records=[record]) for p in ['p1','p2']}
        result=summarize(set(observations),observations,{'full'},{'read'})
        self.assertEqual(result['proteins_with_full_record'],2)
        self.assertEqual(result['unique_full_records'],1)
        self.assertEqual(result['max_proteins_per_record'],2)

    def test_reads_do_not_satisfy_full_contig_retrieval_and_outside_scope_is_excluded(self):
        observations={'read':dict(status='downloaded',reason='',records=[dict(id='r',sha256='x',kind='read')]),
                      'missing':dict(status='unresolved',reason='metadata absent',records=[]),
                      'outside':dict(status='downloaded',reason='',records=[dict(id='c',sha256='y',kind='full')])}
        result=summarize({'read','missing'},observations,{'full'},{'read'})
        self.assertEqual(result['selected_proteins'],2)
        self.assertEqual(result['proteins_with_any_nucleotide'],1)
        self.assertEqual(result['proteins_with_full_record'],0)
        self.assertEqual(result['proteins_without_full_record'],2)
        self.assertEqual(result['unique_reads'],1)
        self.assertEqual(result['unresolved_reasons'],{'metadata absent':1})


if __name__=='__main__':unittest.main()
