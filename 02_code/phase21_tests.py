"""Deterministic unit and regression tests for Phase 21 Detector v3."""
import math
import unittest
import numpy as np
import pandas as pd

import dev_fit as F
import phase19_ephem as E19
import phase19_models as M19
import phase20_tests as T20
import phase21_models as M21
import phase21_detector as D21


class Phase21Tests(unittest.TestCase):
    def test_best_al_phi_breaks_relu_dead_zone(self):
        # Construct an Ellis signal and deliberately feed the opposite phi (+pi)
        jd = T20._make_syn_jd(np.random.default_rng(2101), 'ellis', thetaE=10.0, tE=120.0, u0=0.35, piE=0.12, with_kmt=True)
        jc = M21.calibrate_joint_noise_v3(jd)
        ws_bad = dict(t0=2400.0, tE=120.0, u0=0.35, phi=0.7 + math.pi, piE=0.12, frac_G=0.80)
        e_rec, _ = M21.fit_physical_v3(jc, 'ellis', warm_starts=[ws_bad], n_grid_seeds=0, max_nfev=120)
        self.assertGreater(e_rec['thetaE'], 5.0, f"Expected dead-zone escape, got thetaE={e_rec['thetaE']}")
        # Also verify opposite-chirality recovery when initial warm start has wrong u0 sign & bad phi
        ws_flip = dict(t0=2400.0, tE=120.0, u0=-0.35, phi=0.7 + math.pi, piE=0.25, frac_G=0.80)
        e_flip, _ = M21.fit_physical_v3(jc, 'ellis', warm_starts=[ws_flip], n_grid_seeds=0, max_nfev=120, enable_zero_th_recovery=True)
        self.assertGreater(e_flip['thetaE'], 2.0)

    def test_dimming_dominated_wide_u0_ellis_recovered(self):
        # Wide impact parameter u0=1.55 sits right near Ellis dimming minimum u=1.671 (4.22% dimming, peak ~1.00!)
        jd = T20._make_syn_jd(np.random.default_rng(2102), 'ellis', thetaE=12.0, tE=150.0, u0=1.55,
                              piE=0.08, frac_I=0.95, frac_K=0.95, frac_G=0.95, with_kmt=True)
        # Verify synthetic curve genuinely is dimming-dominated (peak < 1.010)
        res = D21.screen_joint_v3(jd, delta_chi2_min=25.0)
        self.assertEqual(res['status'], 'evaluated')
        self.assertGreater(res['wing_abs_excursion_ground'], 0.02)
        self.assertLess(res['wing_min_ratio_ground'], 0.98)
        self.assertTrue(res['gate1_ground_brightening'], f"Dimming-dominated Ellis failed G1: {res['reject_stage']}")
        self.assertTrue(res['gate2_gaia_brightening'], f"Dimming-dominated Ellis failed G2: {res['reject_stage']}")
        self.assertTrue(res['candidate'], f"Expected wide-u0 dimming Ellis recovery, got {res['reject_stage']}")

    def test_drift_point_lens_still_rejected(self):
        jd_d = T20._make_syn_jd(np.random.default_rng(2103), 'point', thetaE=6.0, tE=110.0, u0=0.45,
                                quad_drift=-0.04, with_kmt=True)
        res_d = D21.screen_joint_v3(jd_d, delta_chi2_min=25.0)
        self.assertEqual(res_d['status'], 'evaluated')
        self.assertFalse(res_d['candidate'])

    def test_zero_leakage_cv_v3_invariance(self):
        jd = T20._make_syn_jd(np.random.default_rng(2104), 'ellis', thetaE=6.0, extra_al_scatter=0.30, agis_excess_noise=0.25)
        jc = M21.calibrate_joint_noise_v3(jd)
        mask = (jc.visit % 5) != 0
        tw = jc.wa[mask].copy()
        e1, pos1 = M21.fit_physical_v3(jc, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=60, n_grid_seeds=4)
        p1 = M21.predict_al_heldout(jc, e1, pos1, 'ellis', ~mask)
        jc_pert = M21.calibrate_joint_noise_v3(jd)
        jc_pert.wa[~mask] += 5000.0
        e2, pos2 = M21.fit_physical_v3(jc_pert, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=60, n_grid_seeds=4)
        p2 = M21.predict_al_heldout(jc_pert, e2, pos2, 'ellis', ~mask)
        np.testing.assert_array_equal(p1, p2)
        self.assertEqual(e1['chi2'], e2['chi2'])

    def test_pure_null_and_nan_never_pass(self):
        jd_null = T20._make_syn_jd(np.random.default_rng(2105), None)
        res_null = D21.screen_joint_v3(jd_null, delta_chi2_min=25.0)
        self.assertEqual(res_null['status'], 'evaluated')
        self.assertFalse(res_null['candidate'])

        jd_nan = T20._make_syn_jd(np.random.default_rng(2106), None)
        jd_nan.streams[0].f[0] = np.nan
        jd_nan.streams[0].xf[0] = np.nan
        res_nan = D21.screen_joint_v3(jd_nan, delta_chi2_min=25.0)
        self.assertEqual(res_nan['status'], 'error')
        self.assertFalse(res_nan['candidate'])

    def test_excursion_mode_parity_with_brightening_only(self):
        jd = T20._make_syn_jd(np.random.default_rng(2107), 'ellis', thetaE=12.0, tE=150.0, u0=1.55,
                              piE=0.08, frac_I=0.95, frac_K=0.95, frac_G=0.95, with_kmt=True)
        res_bo = D21.screen_joint_v3(jd, delta_chi2_min=25.0, cfg={'excursion_mode': 'brightening_only', 'wing_core_mode': 'fixed'})
        self.assertFalse(res_bo['gate1_ground_brightening'])
        self.assertEqual(res_bo['reject_stage'], 'failed_ground_excursion')


if __name__ == '__main__':
    unittest.main(verbosity=2)
