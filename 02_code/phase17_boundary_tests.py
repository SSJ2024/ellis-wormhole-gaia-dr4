import unittest,pandas as pd
from phase17_boundary_development import decision
class TestBoundary(unittest.TestCase):
 def test_no_promote(self): self.assertEqual(decision(False,None),(False,'inherited_rejection'))
 def test_all_boundary(self): self.assertEqual(decision(True,pd.DataFrame({'fold':range(5),'point_at_bound':[True]*5})),(False,'ambiguous_competitor_boundary'))
 def test_interior(self): self.assertEqual(decision(True,pd.DataFrame({'fold':range(5),'point_at_bound':[True]*4+[False]})),(True,'retained'))
 def test_missing(self): self.assertEqual(decision(True,None),(False,'error'))
 def test_incomplete(self): self.assertEqual(decision(True,pd.DataFrame({'fold':range(4),'point_at_bound':[True]*4})),(False,'error'))
 def test_bad_flag(self): self.assertEqual(decision(True,pd.DataFrame({'fold':range(5),'point_at_bound':['false']*4+['invalid']})),(False,'error'))
if __name__=='__main__':unittest.main()
