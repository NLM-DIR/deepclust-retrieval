import importlib.util
from pathlib import Path
import unittest

p=Path(__file__).resolve().parents[1]/'scripts/deepclust/audit/audit_report_evidence.py'
s=importlib.util.spec_from_file_location('report_audit',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)

class MultiplicityAuditTests(unittest.TestCase):
    def test_three_category_hash_contributes_two_excess_memberships(self):
        h=[0]*256;h[0]=5;h[1]=10;h[3]=4;h[7]=2
        actual=m.multiplicities(h)
        self.assertEqual(actual,{'0':5,'1':10,'2':4,'3':2,'4':0,'5':0,'6':0,'7':0,'8':0})
        self.assertEqual(sum(int(k)*v for k,v in actual.items()),24)
        self.assertEqual(sum((int(k)-1)*v for k,v in actual.items() if int(k)>1),8)
    def test_wrong_mask_width_is_rejected(self):
        with self.assertRaises(ValueError):m.multiplicities([1]*128)

if __name__=='__main__':unittest.main()
