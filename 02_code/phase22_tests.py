"""Phase 22 frozen-decision tests (no blind or real discovery input)."""
import unittest
import numpy as np
import phase22_detector as V
import phase21_detector as P
import phase20_tests as T
import phase21_models as M

class Tests(unittest.TestCase):
    def test_joint_pooling_and_floors(self):
        c=V.DEFAULT_CONFIG_V4
        self.assertTrue(V.joint_gate(c,58,0,1,.03,4))
        self.assertFalse(V.joint_gate(c,57,0,1,.03,4))
        self.assertFalse(V.joint_gate(c,100,-5,9,.03,4))
        self.assertFalse(V.joint_gate(c,100,10,10,0.009,4))
        self.assertFalse(V.joint_gate(c,10,100,10,.03,4))
        self.assertFalse(V.joint_gate(c,100,10,10,.03,0))
        self.assertFalse(V.joint_gate(c,100,np.nan,10,.03,4))
        self.assertEqual({k:v for k,v in c.items() if k in P.DEFAULT_CONFIG_V3},P.DEFAULT_CONFIG_V3)
    def test_ellis_dimming_and_point(self):
        jd=T._make_syn_jd(np.random.default_rng(2201),'ellis',thetaE=12,tE=150,u0=1.55,piE=.08,frac_I=.95,frac_G=.95,frac_K=.95,with_kmt=True)
        s=V.screen_joint_v4(jd)
        self.assertEqual(s['status'],'evaluated')
        self.assertLess(s['wing_min_ratio_ground'],.98)
        self.assertTrue(s['joint_evidence_pass'])
        jd2=T._make_syn_jd(np.random.default_rng(2202),'point',thetaE=6,tE=110,u0=.45,quad_drift=-.04,with_kmt=True)
        n=V.screen_joint_v4(jd2)
        self.assertEqual(n['status'],'evaluated')
        self.assertFalse(n['candidate'])
    def test_nonfinite_and_pure_null(self):
        jd=T._make_syn_jd(np.random.default_rng(2203),None)
        self.assertFalse(V.screen_joint_v4(jd)['candidate'])
        jd.wa[0]=np.nan
        r=V.screen_joint_v4(jd)
        self.assertEqual(r['status'],'error');self.assertFalse(r['candidate'])

if __name__=="__main__":unittest.main(verbosity=2)
