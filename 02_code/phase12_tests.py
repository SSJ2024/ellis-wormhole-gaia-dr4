"""Deterministic unit tests for Phase 12 nomination and competitor helpers."""
import sys
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from phase12_competitors import _bic, nominate_leverage_visits, nominate_l2vo_pairs
from phase12_detector import evaluate_p12_flags


class Phase12NominationTests(unittest.TestCase):
    def _make_cp(self, visits, null_pulls, ellis_pulls):
        return pd.DataFrame({
            'transit_id': [str(i) for i in range(len(visits))],
            'visit': visits,
            'null_sq_pull': np.asarray(null_pulls, float),
            'ellis_sq_pull': np.asarray(ellis_pulls, float),
            'point_sq_pull': np.asarray(null_pulls, float),
        })

    def test_catches_high_leverage_non_top_gain_visit(self):
        # Visit 1 has max cross-fit gain (+10), while visit 3 has huge Ellis pull
        # and negative gain (corrupted visit hurting the fit rather than boosting gain).
        cp = self._make_cp([0, 1, 2, 3], [5, 12, 4, 2], [4, 2, 3, 25])
        ev = pd.DataFrame({
            'visit': [0, 1, 2, 3],
            'gap': [1.0, 2.0, 10.0, 1.5],
            'g_e': [0.5, 0.5, 0.5, 4.0],
            'al_e': [0.5, 0.5, 0.5, 30.0],
        })
        visits, reasons = nominate_leverage_visits(cp, agis_ev=ev, max_candidates=6)
        self.assertIn(1, visits)
        self.assertIn('cf_top_gain', reasons[1])
        self.assertIn(2, visits)
        self.assertIn('is_top_gap', reasons[2])
        self.assertIn(3, visits)
        self.assertIn('cf_abs_gain', reasons[3])
        self.assertIn('cf_top_ellis_pull', reasons[3])
        self.assertIn('is_top_al_resid', reasons[3])
        self.assertEqual(len(visits), len(set(visits)))

    def test_l2vo_pairs_unique_sorted_and_bounded(self):
        cp = self._make_cp([0, 1, 2, 3, 4], [1, 20, 2, 3, 4], [1, 2, 30, 1, 1])
        ev = pd.DataFrame({
            'visit': [0, 1, 2, 3, 4],
            'gap': [1.0, 2.0, 3.0, 15.0, 0.5],
            'g_e': [1.0, 1.0, 1.0, 1.0, 12.0],
            'al_e': [1.0, 1.0, 1.0, 1.0, 12.0],
        })
        pairs, reasons = nominate_l2vo_pairs(cp, agis_ev=ev, max_visits=4)
        self.assertEqual(len(pairs), 6)  # C(4, 2)
        self.assertEqual(len(pairs), len(set(pairs)))
        for v1, v2 in pairs:
            self.assertLess(v1, v2)
            self.assertIn(v1, reasons)
            self.assertIn(v2, reasons)
        # Double-corrupted visits (1=cf_top_gain, 2=cf_top_ellis_pull) must be paired
        self.assertIn((1, 2), pairs)

    def test_l2vo_unanimous_single_visit_uses_runnerup_fallback(self):
        cp = self._make_cp([0, 1, 30], [50.0, 1.0, 1.0], [12.7, 7.7, 7.2])
        ev = pd.DataFrame({
            'visit': [0, 1, 30],
            'gap': [40.0, 1.0, 1.0],
            'g_e': [20.0, 1.0, 1.0],
            'al_e': [20.0, 1.0, 1.0],
        })
        pairs, reasons = nominate_l2vo_pairs(cp, agis_ev=ev, max_visits=4)
        self.assertEqual(pairs, [(0, 1)])
        self.assertIn('cf_runnerup_ellis_pull', reasons[1])

    def test_l2vo_fewer_than_two_visits(self):
        cp = self._make_cp([7], [5.0], [1.0])
        pairs, _ = nominate_l2vo_pairs(cp, agis_ev=None, max_visits=4)
        self.assertEqual(pairs, [])

    def test_max_candidates_cap_and_no_agis_ev(self):
        cp = self._make_cp([0, 1, 2], [10, 1, 1], [1, 20, 1])
        visits, reasons = nominate_leverage_visits(cp, agis_ev=None, max_candidates=2)
        self.assertEqual(len(visits), 2)
        self.assertEqual(set(visits), {0, 1})
        self.assertIn('cf_top_gain', reasons[0])
        self.assertIn('cf_top_ellis_pull', reasons[1])

    def test_bic_ordering(self):
        self.assertLess(_bic(100.0, 12, 100), _bic(100.0, 13, 100))
        self.assertAlmostEqual(_bic(50.0, 10, 100), 50.0 + 10.0 * np.log(100.0))

    def test_rejects_nonfinite_and_duplicate_ids(self):
        cp = self._make_cp([0, 1], [np.nan, 2.0], [1.0, 1.0])
        with self.assertRaises(AssertionError):
            nominate_leverage_visits(cp)
        cp2 = self._make_cp([0, 1], [2.0, 2.0], [1.0, 1.0])
        cp2.loc[1, 'transit_id'] = cp2.loc[0, 'transit_id']
        with self.assertRaises(AssertionError):
            nominate_leverage_visits(cp2)


class Phase12DetectorGateTests(unittest.TestCase):
    def test_pass_and_each_failure_mode(self):
        ok_lovo = dict(lovo_status='evaluated', lovo_pass=True)
        ok_l2vo = dict(l2vo_status='evaluated', l2vo_pass=True)
        ok_scan = [
            dict(bic_minus_ellis=10.0, scan_minus_ellis=15.0),
            dict(bic_minus_ellis=20.0, scan_minus_ellis=25.0),
        ]
        ok_smooth = dict(bic_minus_ellis=5.0, smooth_minus_ellis=5.0)
        res = evaluate_p12_flags(ok_lovo, ok_l2vo, ok_scan, ok_smooth)
        self.assertTrue(res['p12_screened'])
        self.assertEqual(res['p12_status'], 'evaluated')

        self.assertFalse(evaluate_p12_flags(dict(lovo_status='evaluated', lovo_pass=False), ok_l2vo, ok_scan, ok_smooth)['p12_screened'])
        self.assertFalse(evaluate_p12_flags(ok_lovo, dict(l2vo_status='evaluated', l2vo_pass=False), ok_scan, ok_smooth)['p12_screened'])
        bad_scan = [dict(bic_minus_ellis=-0.1, scan_minus_ellis=5.0), dict(bic_minus_ellis=20.0, scan_minus_ellis=25.0)]
        self.assertFalse(evaluate_p12_flags(ok_lovo, ok_l2vo, bad_scan, ok_smooth)['p12_screened'])
        bad_smooth = dict(bic_minus_ellis=-0.01, smooth_minus_ellis=-0.01)
        self.assertFalse(evaluate_p12_flags(ok_lovo, ok_l2vo, ok_scan, bad_smooth)['p12_screened'])

        uneval = evaluate_p12_flags(ok_lovo, dict(l2vo_status='unevaluable', l2vo_pass=False), ok_scan, ok_smooth)
        self.assertFalse(uneval['p12_screened'])
        self.assertEqual(uneval['p12_status'], 'unevaluable')


if __name__ == '__main__':
    unittest.main()
