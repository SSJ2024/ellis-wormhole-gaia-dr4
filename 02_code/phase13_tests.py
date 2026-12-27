"""Deterministic unit tests for Phase 13 detector gates, UltraWide bounds, and sky separation."""
import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase13_detector as P13D
import phase13_fitter as UW


class Phase13GateTests(unittest.TestCase):
    def _ok_inputs(self):
        return dict(
            uw_after_orbit=True,
            conv_pass=True,
            q_initial=True,
            q_abs_pass=True,
            g_ch_pass=True,
            visit_pass=True,
            cv_res=dict(null_gap=20.0, point_gap=-2.0),
            scan_results=[dict(bic_minus_ellis=10.0), dict(bic_minus_ellis=15.0)],
            smooth_res=dict(bic_minus_ellis=5.0),
            lovo_res=dict(lovo_status='evaluated', lovo_pass=True),
            l2vo_res=dict(l2vo_status='evaluated', l2vo_pass=True),
        )

    def test_pass_all_gates(self):
        res = P13D.evaluate_p13_flags(**self._ok_inputs())
        self.assertTrue(res['p13_screened'])
        self.assertEqual(res['p13_status'], 'evaluated')

    def test_each_gate_blocks_individually(self):
        for key in ['uw_after_orbit', 'conv_pass', 'q_initial', 'q_abs_pass', 'g_ch_pass', 'visit_pass']:
            kw = self._ok_inputs()
            kw[key] = False
            self.assertFalse(P13D.evaluate_p13_flags(**kw)['p13_screened'], key)

        kw = self._ok_inputs(); kw['cv_res'] = dict(null_gap=8.9, point_gap=0.0)
        self.assertFalse(P13D.evaluate_p13_flags(**kw)['p13_screened'])
        kw = self._ok_inputs(); kw['cv_res'] = dict(null_gap=20.0, point_gap=-9.1)
        self.assertFalse(P13D.evaluate_p13_flags(**kw)['p13_screened'])
        kw = self._ok_inputs(); kw['scan_results'] = [dict(bic_minus_ellis=-0.1), dict(bic_minus_ellis=5.0)]
        self.assertFalse(P13D.evaluate_p13_flags(**kw)['p13_screened'])
        kw = self._ok_inputs(); kw['smooth_res'] = dict(bic_minus_ellis=-0.01)
        self.assertFalse(P13D.evaluate_p13_flags(**kw)['p13_screened'])
        kw = self._ok_inputs(); kw['lovo_res'] = dict(lovo_status='evaluated', lovo_pass=False)
        self.assertFalse(P13D.evaluate_p13_flags(**kw)['p13_screened'])
        kw = self._ok_inputs(); kw['l2vo_res'] = dict(l2vo_status='evaluated', l2vo_pass=False)
        self.assertFalse(P13D.evaluate_p13_flags(**kw)['p13_screened'])

    def test_unevaluable_tracked_distinct_from_negative(self):
        kw = self._ok_inputs(); kw['cv_res'] = None
        res = P13D.evaluate_p13_flags(**kw)
        self.assertFalse(res['p13_screened'])
        self.assertEqual(res['p13_status'], 'unevaluable')

        kw = self._ok_inputs(); kw['l2vo_res'] = dict(l2vo_status='unevaluable', l2vo_pass=False)
        res = P13D.evaluate_p13_flags(**kw)
        self.assertFalse(res['p13_screened'])
        self.assertEqual(res['p13_status'], 'unevaluable')

    def test_ultrawide_constants_match_protocol(self):
        self.assertEqual(UW.TE_MIN_UW, 5.0)
        self.assertEqual(UW.TE_MAX_UW, 3000.0)
        self.assertEqual(UW.THMAX_UW, 100.0)
        self.assertEqual(UW.PIE_MAX_UW, 3.0)
        self.assertEqual(P13D.CV_FOLDS, 5)
        self.assertEqual(P13D.SCAN_MAX_WIDTH, 600.0)
        self.assertEqual(P13D.SMOOTH_MAX_WIDTH, 250.0)
        self.assertEqual(P13D.SCAN_BIC_MIN, 0.0)
        self.assertEqual(P13D.SMOOTH_BIC_MIN, 0.0)
        self.assertEqual(P13D.G_IMPROVEMENT_MIN, 9.0)


if __name__ == '__main__':
    unittest.main()
