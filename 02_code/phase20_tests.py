"""Deterministic unit and regression tests for Phase 20 Detector v2."""
import math
import unittest
import numpy as np
import pandas as pd

import dev_fit as F
import phase19_ephem as E19
import phase19_models as M19
import phase20_models as M20
import phase20_detector as D20


def _make_syn_jd(rng, model_name=None, thetaE=6.0, tE=110.0, u0=0.45,
                 piE=0.20, frac_I=0.85, frac_K=0.70, frac_G=0.80,
                 quad_drift=0.0, extra_g_scatter=0.0, extra_al_scatter=0.0,
                 agis_excess_noise=0.0, with_kmt=True, drop_agis_transit=False):
    ti = np.sort(np.r_[np.linspace(1600.0, 2900.0, 320), np.linspace(2200.0, 2600.0, 180)])
    tk = np.sort(np.linspace(2260.0, 2540.0, 220))
    v_centers = np.linspace(1720.0, 3550.0, 11)
    ta = np.sort(np.concatenate([vc + np.linspace(-0.2, 0.2, 5) for vc in v_centers]))
    ra_deg, dec_deg = 268.0, -29.0
    ie, in_ = E19.earth_parallax_en(ti, ra_deg, dec_deg, observer_au_scale=1.0)
    ke, kn = E19.earth_parallax_en(tk, ra_deg, dec_deg, observer_au_scale=1.0)
    ae, an = E19.earth_parallax_en(ta, ra_deg, dec_deg, observer_au_scale=1.010)
    psi = rng.uniform(0.0, 2.0 * np.pi, len(ta))
    sin_a, cos_a = np.sin(psi), np.cos(psi)
    t0, phi = 2400.0, 0.7
    fi, fk, fg, wa = np.ones_like(ti), np.ones_like(tk), np.ones_like(ta), np.zeros_like(ta)
    if model_name is not None:
        fn = F.MODELS[model_name]
        par5 = np.array([t0, math.log(tE), math.log(abs(u0)), phi, piE], dtype=float)
        sgn = float(np.sign(u0) or 1.0)
        _, _, ui = F.track(ti, ie, in_, par5, sgn)
        mi, _ = fn(ui)
        fi = 1.0 + frac_I * (mi - 1.0)
        _, _, uk = F.track(tk, ke, kn, par5, sgn)
        mk, _ = fn(uk)
        fk = 1.0 + frac_K * (mk - 1.0)
        _, _, ug = F.track(ta, ae, an, par5, sgn)
        mg, _ = fn(ug)
        fg = 1.0 + frac_G * (mg - 1.0)
        ue, un, ua = F.track(ta, ae, an, par5, sgn)
        ma, sc = fn(ua)
        wt = frac_G * ma / (1.0 - frac_G + frac_G * ma)
        wa = thetaE * sc * (ue * sin_a + un * cos_a) * wt
    if quad_drift != 0.0:
        tni = (ti - ti.mean()) / (0.5 * (ti.max() - ti.min()))
        tng = (ta - ta.mean()) / (0.5 * (ta.max() - ta.min()))
        fi = np.maximum(fi + quad_drift * tni ** 2 - 0.5 * quad_drift * tni, 0.1)
        fg = np.maximum(fg + quad_drift * tng ** 2 - 0.5 * quad_drift * tng, 0.1)
    err_i = np.full_like(ti, 0.008)
    err_k = np.full_like(tk, 0.008)
    err_g = np.full_like(ta, 0.008)
    err_a = np.full_like(ta, 0.18)
    odf = pd.DataFrame(dict(hjd=ti + E19.JD_GAIA_EPOCH, t=ti, flux=fi + rng.normal(0.0, err_i), flux_err=err_i, p_e=ie, p_n=in_))
    kdf = pd.DataFrame(dict(hjd=tk + E19.JD_GAIA_EPOCH, t=tk, flux=2.0 * (fk + rng.normal(0.0, err_k)), flux_err=2.0 * err_k, p_e=ke, p_n=kn))
    tids = [str(i) for i in range(len(ta))]
    g_noise = rng.normal(0.0, np.hypot(err_g, extra_g_scatter))
    al_noise = rng.normal(0.0, np.hypot(err_a, extra_al_scatter))
    gp = pd.DataFrame(dict(transit_id=tids, g_obs_time=ta, g_flux=(fg + g_noise) * 1000.0, g_flux_error=err_g * 1000.0, p_e=ae, p_n=an))
    ga = pd.DataFrame(dict(
        transit_id=tids, t=ta, t_native=ta, w=wa + al_noise, sigma=err_a,
        sin=sin_a, cos=cos_a, parallax_factor_al=ae * sin_a + an * cos_a,
        parallax_factor_ac=-ae * cos_a + an * sin_a, p_e=ae, p_n=an,
    ))
    ccd_rows = []
    for i, tid in enumerate(tids):
        is_agis = not (drop_agis_transit and i in (0, 1))
        for c_off in (-0.0001, 0.0001):
            ccd_rows.append(dict(
                transit_id=tid, t=ta[i] + c_off, sin=sin_a[i], cos=cos_a[i],
                sigma=err_a[i] * math.sqrt(2.0), agis=is_agis, selected=True,
                excess_noise=float(agis_excess_noise),
            ))
    ccd = pd.DataFrame(ccd_rows)
    kmt = [('KMTC_I', kdf)] if with_kmt else None
    return M19.build_joint_data('syn_v2', 'syn_ev', odf, gp, ga, kmt_streams=kmt, ccd_df=ccd)


class Phase20Tests(unittest.TestCase):
    def test_calibrate_joint_noise_uses_agis_excess_and_mad(self):
        jd = _make_syn_jd(np.random.default_rng(2001), 'ellis', extra_g_scatter=0.025, extra_al_scatter=0.60, agis_excess_noise=0.60)
        jc = M20.calibrate_joint_noise(jd, use_agis_excess=True, use_gaia_g_mad=True, use_gaia_al_mad=True)
        nc = jc.meta['noise_cal']
        self.assertAlmostEqual(nc['e_agis_mas'], 0.60, places=5)
        self.assertGreater(nc['k_g'], 1.5)
        self.assertTrue(np.all(jc.swa > jd.swa))
        # Ground stream untouched
        np.testing.assert_array_equal(jc.streams[0].sf, jd.streams[0].sf)
        # Verify excess-noise-only calibration does not explode on clean stars
        jd_clean = _make_syn_jd(np.random.default_rng(2002), None, agis_excess_noise=0.0)
        jc_clean = M20.calibrate_joint_noise(jd_clean)
        self.assertEqual(jc_clean.meta['noise_cal']['e_agis_mas'], 0.0)
        self.assertLess(jc_clean.meta['noise_cal']['k_g'], 1.6)
        self.assertLess(jc_clean.meta['noise_cal']['k_al'], 1.6)

    def test_matched_filter_recovers_moderate_u0_ellis_with_excess_noise(self):
        # Moderate-u0 (0.95) dimming-dominated Ellis + realistic Gaia excess noise (0.35 mas)
        jd = _make_syn_jd(np.random.default_rng(2003), 'ellis', thetaE=8.0, tE=120.0, u0=0.95,
                          extra_g_scatter=0.015, extra_al_scatter=0.35, agis_excess_noise=0.35,
                          with_kmt=True, drop_agis_transit=True)
        res = D20.screen_joint_v2(jd, delta_chi2_min=25.0)
        self.assertEqual(res['status'], 'evaluated')
        self.assertTrue(res['candidate'], f"Expected v2 recovery with excess noise, got {res['reject_stage']}")
        self.assertLess(abs(res['ellis_t0'] - 2400.0), 15.0)
        self.assertLess(res['red_chi2_AL'], 2.0)
        self.assertLess(res['red_chi2_G'], 2.0)

    def test_drift_point_lens_still_rejected(self):
        jd_d = _make_syn_jd(np.random.default_rng(2004), 'point', thetaE=6.0, tE=110.0, u0=0.45,
                            quad_drift=-0.04, with_kmt=True)
        res_d = D20.screen_joint_v2(jd_d, delta_chi2_min=25.0)
        self.assertEqual(res_d['status'], 'evaluated')
        self.assertFalse(res_d['candidate'])

    def test_zero_leakage_cv_v2_including_fold_noise_scale(self):
        jd = _make_syn_jd(np.random.default_rng(2005), 'ellis', thetaE=6.0, extra_al_scatter=0.35, agis_excess_noise=0.30)
        jc = M20.calibrate_joint_noise(jd)
        mask = (jc.visit % 5) != 0
        # Test fit_physical_v2 invariance to held-out AL perturbation
        tw = jc.wa[mask].copy()
        e1, pos1 = M20.fit_physical_v2(jc, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=60, n_grid_seeds=3)
        p1 = M20.predict_al_heldout(jc, e1, pos1, 'ellis', ~mask)
        jc_pert = M20.calibrate_joint_noise(jd)
        jc_pert.wa[~mask] += 5000.0
        # Also verify training-fold k_al is invariant (use pre-mad swa on training fold)
        e2, pos2 = M20.fit_physical_v2(jc_pert, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=60, n_grid_seeds=3)
        p2 = M20.predict_al_heldout(jc_pert, e2, pos2, 'ellis', ~mask)
        np.testing.assert_array_equal(p1, p2)
        self.assertEqual(e1['chi2'], e2['chi2'])

    def test_nan_and_in_event_failure_never_pass(self):
        jd_nan = _make_syn_jd(np.random.default_rng(2006), None)
        jd_nan.streams[0].f[0] = np.nan
        jd_nan.streams[0].xf[0] = np.nan
        res_nan = D20.screen_joint_v2(jd_nan, delta_chi2_min=25.0)
        self.assertEqual(res_nan['status'], 'error')
        self.assertFalse(res_nan['candidate'])

        # p-value sanity
        self.assertEqual(D20.dchi2_to_pvalue_onesided(-5.0), 1.0)
        self.assertLess(D20.dchi2_to_pvalue_onesided(25.0), 1e-6)
        self.assertEqual(D20.compute_fwer_threshold(884, 0.01, 25.0), 25.0)

    def test_ellis_fast_accuracy(self):
        import lens
        u = np.geomspace(1e-3, 5e3, 20000)
        m0, s0 = lens.ellis(u)
        m1, s1 = M20.ellis_fast(u)
        np.testing.assert_allclose(m1, m0, rtol=1e-8, atol=1e-8)
        np.testing.assert_allclose(s1, s0, rtol=1e-8, atol=1e-8)
        # Edge fallback outside LUT
        ue = np.array([1e-5, 2e4])
        me0, se0 = lens.ellis(ue)
        me1, se1 = M20.ellis_fast(ue)
        np.testing.assert_array_equal(me1, me0)
        np.testing.assert_array_equal(se1, se0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
