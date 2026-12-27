"""Small deterministic regression tests for the Phase 10 visit-contribution math."""
import unittest
import pandas as pd
import numpy as np
from phase10_influence import gain_metrics
class VisitMath(unittest.TestCase):
    def make(self,visits,gains):
        t=pd.DataFrame({'transit_id':[str(i) for i in range(len(visits))],'visit':visits,'fold':1-np.asarray(visits)%2})
        g=np.asarray(gains,float)
        t['null_sq_pull']=np.maximum(g,0)+2
        t['ellis_sq_pull']=np.maximum(-g,0)+2
        t['point_sq_pull']=t['null_sq_pull']
        return t
    def test_signed_concentration(self):
        m=gain_metrics(self.make([0,0,1,2],[12,7,-5,3]))
        self.assertEqual(m['influence_top_visit'],0)
        self.assertEqual(m['influence_total_gain'],17)
        self.assertEqual(m['influence_gain_without_top'],-2)
        self.assertAlmostEqual(m['influence_positive_share'],19/22)
    def test_tie_earliest(self):
        m=gain_metrics(self.make([2,1,0],[8,8,2]))
        self.assertEqual(m['influence_top_visit'],1)
        self.assertEqual(m['influence_gain_without_top'],10)
    def test_all_negative(self):
        m=gain_metrics(self.make([0,1,2],[-3,-1,-4]))
        self.assertEqual(m['influence_top_visit'],1)
        self.assertEqual(m['influence_gain_without_top'],-7)
        self.assertTrue(np.isnan(m['influence_positive_share']))
    def test_duplicate_identifier_fails(self):
        t=self.make([0,1],[1,2]);t.loc[1,'transit_id']=t.loc[0,'transit_id']
        with self.assertRaises(AssertionError):gain_metrics(t)
    def test_nonfinite_fails(self):
        t=self.make([0,1],[1,2]);t.loc[1,'null_sq_pull']=np.inf
        with self.assertRaises(AssertionError):gain_metrics(t)
if __name__=='__main__':unittest.main()
