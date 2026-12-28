"""Deterministic regression checks for Phase 17 trend-baseline identifiability.

Verifies:
  1. Never promotes a Phase 16 rejection.
  2. Missing/invalid/error fold evidence never passes silently.
  3. Exact semantic separation of rectilinear `piE == 0` from artificial caps.
  4. Equal-visit deletion stability and zero-tie abstention.
  5. Strict held-out AL non-leakage on real archived Gaia DR4 witness cadence.
  6. `point_trend` (point + quadratic G baseline) accurately recovers a point
     lens superposed on a strong quadratic dimming drift.
"""
import tempfile
import unittest
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase13b_detector as P13B
import phase16_identifiability as P16
import phase17_identifiability as P17
import lens


class Phase17Tests(unittest.TestCase):
    def test_never_promotes_p16_rejection(self):
        out = P17.veto(None, None, None, None, None, None, {'p16_screened': False, 'p16_status': 'ambiguous'})
        self.assertFalse(out['p17_screened'])
        self.assertEqual(out['p17_status'], 'not_p16_screened')

    def test_error_never_silent_pass(self):
        out = P17.veto(None, None, None, None, None, None, {'p16_screened': False, 'p16_status': 'error'})
        self.assertFalse(out['p17_screened'])
        self.assertEqual(out['p17_status'], 'error')
        out2 = P17.veto(None, None, None, None, None, None, {'p16_screened': True})
        self.assertFalse(out2['p17_screened'])
        self.assertEqual(out2['p17_status'], 'unevaluable')

    def test_boundary_semantics_separates_pie_zero(self):
        # Rectilinear motion (piE = 0) in interior of all other params is NOT an artificial cap.
        c = P17.classify_point_bound(dict(t0=2500.0, tE=120.0, u0=0.4, piE=0.0, thetaE=5.0), 1700.0, 3600.0)
        self.assertTrue(c['pie_zero_limit'])
        self.assertFalse(c['artificial_cap'])
        self.assertFalse(c['t0_edge'])
        # Upper piE cap IS flagged.
        c2 = P17.classify_point_bound(dict(t0=2500.0, tE=120.0, u0=0.4, piE=3.0, thetaE=5.0), 1700.0, 3600.0)
        self.assertTrue(c2['pie_hi_cap'])
        self.assertTrue(c2['artificial_cap'])
        # thetaE cap IS flagged.
        c3 = P17.classify_point_bound(dict(t0=2500.0, tE=120.0, u0=0.4, piE=0.5, thetaE=100.0), 1700.0, 3600.0)
        self.assertTrue(c3['theta_hi_cap'])
        self.assertTrue(c3['artificial_cap'])
        # Edge t0 flagged separately.
        c4 = P17.classify_point_bound(dict(t0=1700.0, tE=120.0, u0=0.4, piE=0.5, thetaE=5.0), 1700.0, 3600.0)
        self.assertTrue(c4['t0_edge'])
        self.assertFalse(c4['artificial_cap'])

    def test_score_trend_tab_single_visit_and_tie(self):
        t = pd.DataFrame(dict(visit=[0, 1, 2], ellis_sq_pull=[1.0, 1.0, 1.0], point_trend_sq_pull=[5.0, 0.5, 1.0]))
        self.assertFalse(P17.score_trend_tab(t)['identified'])
        t['point_trend_sq_pull'] = [1.0, 1.0, 1.0]
        self.assertFalse(P17.score_trend_tab(t)['identified'])
        t['point_trend_sq_pull'] = [3.0, 3.0, 3.0]
        self.assertTrue(P17.score_trend_tab(t)['identified'])
        with self.assertRaises(ValueError):
            P17.score_trend_tab(pd.DataFrame(dict(visit=[0, 1], ellis_sq_pull=[1.0, 1.0], point_trend_sq_pull=[3.0, 3.0])))

    def test_synthetic_point_with_quad_drift(self):
        # Verify point_trend absorbs a 2% quadratic dimming drift and recovers AL point lens accurately.
        rng = np.random.default_rng(20261228)
        root = F.ROOT
        dat = root / '01_data/phase13_hunt'
        sid = '6870643897628482560'
        F.D = dat
        s = F.Search(sid, 1.0, 1.0)
        c = P8.ccd_data(s, dat, sid)
        p, a = P8.quality_tables(s, c)
        with tempfile.TemporaryDirectory() as tmp:
            q = P8.create_subset(tmp, 'agis', sid, p, a, 25)
            tn = (q.tp - q.tp.mean()) / (0.5 * (q.tp.max() - q.tp.min()))
            t0 = float(np.median(q.tp))
            par = np.array([t0, np.log(40.0), np.log(0.6), 0.7, 0.4])
            _, _, u_p = F.track(q.tp, q.e, q.n, par, 1.0)
            mag_p, _ = lens.point(u_p)
            f0 = float(q.fbase)
            f_syn = f0 * (1.0 + 0.8 * (mag_p - 1.0) - 0.05 * tn ** 2 - 0.02 * tn)
            ue, un, u_a = F.track(q.ta, q.ae, q.an, par, 1.0)
            ma, sc = lens.point(u_a)
            wt = 0.8 * ma / (0.2 + 0.8 * ma)
            al_sig = 8.0 * sc * (ue * q.s + un * q.c) * wt
            w_syn = al_sig + rng.normal(0.0, 0.02, len(q.ta))
            g = P8.visits(q.a)
            mask = g % 5 != 0
            tr = P13B.training_geometry(q, mask)
            pred, info = P17.trend_fold_prediction(q, tr, f_syn, w_syn[mask].copy(), mask, warm=None)
            rms = float(np.sqrt(np.mean((pred - w_syn[~mask]) ** 2)))
            self.assertLess(rms, 0.25, f'Expected accurate held-out AL recovery, got rms={rms:.3f} mas')
            self.assertLess(info['g_trend2'], -0.01 * f0)
        F.D = dat

    def test_real_witness_fold_leakage(self):
        root = F.ROOT
        dat = root / '01_data/phase13_hunt'
        sid = '6870643897628482560'
        F.D = dat
        s = F.Search(sid, 1.0, 1.0)
        c = P8.ccd_data(s, dat, sid)
        with np.load(root / '03_validation/phase15/injections/6870643897628482560_multivisit_replica.npz') as x:
            f = x['G_flux']
            shift = x['ccd_shift']
        p, a = P8.quality_tables(s, c)
        with tempfile.TemporaryDirectory() as tmp:
            q = P8.create_subset(tmp, 'agis', sid, p, a, 25)
            fq = P8.match(f, s.p.transit_id, q.p.transit_id)
            w = q.wa + P8.convert_shift(c, shift, q.a.transit_id, agis=True)
            g = P8.visits(q.a)
            mask = g % 5 != 0
            q.sw = q.sw * P16.visit_weights(g)
            tr1 = P13B.training_geometry(q, mask)
            pred1, info1 = P17.trend_fold_prediction(q, tr1, fq, w[mask].copy(), mask, warm=None)
            ww = w.copy()
            ww[~mask] += 1000.0
            q.wa[~mask] += 1000.0
            q.a.loc[~mask, 'w'] += 1000.0
            tr2 = P13B.training_geometry(q, mask)
            pred2, info2 = P17.trend_fold_prediction(q, tr2, fq, ww[mask].copy(), mask, warm=None)
            np.testing.assert_array_equal(pred1, pred2)
            self.assertEqual(info1, info2)
        F.D = dat


if __name__ == '__main__':
    unittest.main(verbosity=2)
