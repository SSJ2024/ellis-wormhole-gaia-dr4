"""Data-free checks for the new veto. Real archived witness is in dev_witness.csv."""
import unittest
from unittest.mock import patch
import numpy as np
from types import SimpleNamespace
import phase15_detector as D
import phase15_competitor as C
class VetoTests(unittest.TestCase):
    def test_never_promotes_baseline_rejection(self):
        with patch.object(C,'joint_point_scan',side_effect=AssertionError('must not fit')):
            z=D.veto(None,None,None,None,dict(p13b_screened=False,p13b_status='failed_cv'))
        self.assertFalse(z['p15r_screened'])
        self.assertEqual(z['p15r_status'],'failed_cv')
    def test_locked_boundary_and_strict(self):
        def result(x):return dict(bic_minus_ellis=x)
        for v,expect in [(0,False),(-1,False),(1e-8,True),(1,True)]:
            with patch.object(C,'joint_point_scan',side_effect=[result(10),result(v)]),patch.object(C,'smooth_asymmetric',return_value=result(5)):
                z=D.veto(None,None,None,None,dict(p13b_screened=True,p13b_strict_screened=False,p13b_status='evaluated'))
                self.assertEqual(z['p15r_screened'],expect)
                self.assertFalse(z['p15r_strict_screened'])
                self.assertEqual(z['p15r_joint_evaluated'],True)
    def test_error_not_silent_pass(self):
        with patch.object(C,'joint_point_scan',side_effect=ValueError('test')):
            z=D.veto(None,None,None,None,dict(p13b_screened=True,p13b_status='evaluated'))
        self.assertEqual(z['p15r_status'],'error')
        self.assertFalse(z['p15r_screened'])
    def test_parameter_counts(self):
        self.assertEqual(C.K_ELLIS,13)
        self.assertEqual(C.K_JOINT,19)
        self.assertEqual(C.K_SMOOTH,15)
        self.assertEqual(D.BIC_MIN,0.)
        self.assertEqual(C.HARMONICS,(2,3))
    def test_bounded_projection(self):
        rng=np.random.default_rng(455);n=32;U,_=np.linalg.qr(rng.normal(size=(n,5)))
        project=lambda x:x-U@(U.T@x)
        s=SimpleNamespace(sw=np.ones(n),pro=project,U=U)
        lens=rng.normal(size=n);A=rng.normal(size=(n,2))
        for t in [-10.,25.,150.]:
            residual,coef=C._bounded_al(s,t*lens+A@np.array([3,2]),lens,A)
            self.assertAlmostEqual(coef[0],np.clip(t,0,100),places=8)
            self.assertTrue(np.isfinite(residual).all())
            if t==25.:np.testing.assert_allclose(residual,0,atol=1e-10)
if __name__=='__main__':unittest.main(verbosity=2)
