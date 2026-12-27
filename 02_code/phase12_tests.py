"""Deterministic unit tests for Phase 12 nomination and competitor helpers."""
import sys
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from phase12_competitors import _bic, nominate_leverage_visits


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


if __name__ == '__main__':
    unittest.main()
