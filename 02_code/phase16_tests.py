"""Deterministic regression checks: no label use, no held-out AL leakage."""
import tempfile,unittest
from pathlib import Path
import numpy as np,pandas as pd
import phase16_identifiability as C
import phase8_detector as P8
import dev_fit as F
class Tests(unittest.TestCase):
 def test_visit_weights(self):
  np.testing.assert_allclose(C.visit_weights([0,0,1,2,2,2]),np.sqrt([2,2,1,3,3,3]))
 def test_ambiguous_single_visit(self):
  t=pd.DataFrame(dict(visit=[0,1,2],ellis_sq_pull=[1.,1.,1.],point_sq_pull=[5.,0.,1.],tied_sq_pull=[4.,4.,4.]))
  self.assertFalse(C.score_tab(t)['identified'])
  t['point_sq_pull']=[3.,3.,3.];self.assertTrue(C.score_tab(t)['identified'])
 def test_grid_tie_not_positive(self):
  t=pd.DataFrame(dict(visit=[0,1,2],ellis_sq_pull=[1.,1.,1.],point_sq_pull=[1.,1.,1.],tied_sq_pull=[4.,4.,4.]))
  self.assertFalse(C.score_tab(t)['identified'])
 def test_bounded_vector(self):
  z=C.bounded_vector(np.eye(2),np.array([100.,100.]));self.assertAlmostEqual(np.linalg.norm(z),C.MAX_AL,places=6)
  np.testing.assert_allclose(C.bounded_vector(np.eye(2),[1.,2.]),[1.,2.])
 def test_baseline_rejection(self):
  self.assertFalse(C.veto(None,None,None,None,None,None,{'p15r_strict_screened':False})['p16_screened'])
 def test_real_witness_fold_leakage(self):
  root=F.ROOT;dat=root/'01_data/phase13_hunt';sid='6870643897628482560';F.D=dat
  s=F.Search(sid,1.,1.);c=P8.ccd_data(s,dat,sid)
  with np.load(root/'03_validation/phase15/injections/6870643897628482560_multivisit_replica.npz') as x:
   f=x['G_flux'];shift=x['ccd_shift']
  p,a=P8.quality_tables(s,c)
  with tempfile.TemporaryDirectory() as tmp:
   q=P8.create_subset(tmp,'agis',sid,p,a,25)
   fq=P8.match(f,s.p.transit_id,q.p.transit_id);w=q.wa+P8.convert_shift(c,shift,q.a.transit_id,agis=True)
   g=P8.visits(q.a);mask=g%5!=0;q.sw=q.sw*C.visit_weights(g)
   # Geometry may contain observed background; mutate held-out AL there as well.
   pred,info=C.fold_predictions(q,c,fq,w[mask].copy(),mask)
   ww=w.copy();ww[~mask]+=1000
   q.wa[~mask]+=1000;q.a.loc[~mask,'w']+=1000
   pred2,info2=C.fold_predictions(q,c,fq,ww[mask].copy(),mask)
   for k in pred:np.testing.assert_array_equal(pred[k],pred2[k])
   self.assertEqual(info,info2)
  F.D=dat
 def test_projection_exact(self):
  root=F.ROOT;dat=root/'01_data/phase13_hunt';sid='6870643897628482560';F.D=dat
  s=F.Search(sid,1.,1.);c=P8.ccd_data(s,dat,sid);p,a=P8.quality_tables(s,c)
  with tempfile.TemporaryDirectory() as tmp:
   q=P8.create_subset(tmp,'agis',sid,p,a,25);t0=float(q.ta.mean());w=70.
   H=C._ccd_projection(q,c)(t0,w)
   shift=np.exp(-.5*((c.t.to_numpy()-t0)/w)**2)*(3*c.sin.to_numpy()+4*c.cos.to_numpy())
   np.testing.assert_allclose(H@np.array([3.,4.]),P8.convert_shift(c,shift,q.a.transit_id,agis=True),rtol=1e-12,atol=1e-12)
  F.D=dat
if __name__=='__main__':unittest.main(verbosity=2)
