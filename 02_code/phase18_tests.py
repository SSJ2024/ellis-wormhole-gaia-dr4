"""Deterministic unit and non-leakage regression tests for Phase 18 OGLE+Gaia detector."""
import io
import math
from pathlib import Path
import unittest
import zipfile
import numpy as np
import pandas as pd

import dev_fit as F
import lens
import phase18_ephem as E
import phase18_models as M
import phase18_detector as D

ROOT = Path(__file__).resolve().parents[1]


def _make_synthetic_joint(rng, model_name=None, thetaE=6.0, tE=90.0, u0=0.45,
                          piE=0.3, frac_I=0.85, frac_G=0.80, quad_drift=0.0):
    ti = np.sort(np.r_[
        np.linspace(1600.0, 2900.0, 320),
        np.linspace(2200.0, 2600.0, 180),
    ])
    # 55 Gaia transits grouped into 11 distinct visits (5 transits per visit)
    v_centers = np.linspace(1720.0, 3550.0, 11)
    ta = np.concatenate([vc + np.linspace(-0.2, 0.2, 5) for vc in v_centers])
    ta = np.sort(ta)
    ra_deg, dec_deg = 268.0, -29.0
    ie, in_ = E.earth_parallax_en(ti, ra_deg, dec_deg, observer_au_scale=1.0)
    ae, an = E.earth_parallax_en(ta, ra_deg, dec_deg, observer_au_scale=1.010)
    psi = rng.uniform(0.0, 2.0 * np.pi, len(ta))
    sin_a, cos_a = np.sin(psi), np.cos(psi)
    t0 = 2400.0
    phi = 0.7
    fi = np.ones_like(ti)
    fg = np.ones_like(ta)
    wa = np.zeros_like(ta)

    if model_name is not None:
        fn = F.MODELS[model_name]
        par5 = np.array([t0, math.log(tE), math.log(abs(u0)), phi, piE], dtype=float)
        sgn = float(np.sign(u0) or 1.0)
        _, _, ui = F.track(ti, ie, in_, par5, sgn)
        mi, _ = fn(ui)
        fi = 1.0 + frac_I * (mi - 1.0)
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
    err_g = np.full_like(ta, 0.008)
    err_a = np.full_like(ta, 0.18)
    fi_n = fi + rng.normal(0.0, err_i)
    fg_n = fg + rng.normal(0.0, err_g)
    wa_n = wa + rng.normal(0.0, err_a)

    odf = pd.DataFrame(dict(
        hjd=ti + E.JD_GAIA_EPOCH, t=ti, flux=fi_n, flux_err=err_i, p_e=ie, p_n=in_,
    ))
    gp = pd.DataFrame(dict(
        transit_id=[str(i) for i in range(len(ta))],
        g_obs_time=ta, g_flux=fg_n * 1000.0, g_flux_error=err_g * 1000.0, p_e=ae, p_n=an,
    ))
    ga = pd.DataFrame(dict(
        transit_id=[str(i) for i in range(len(ta))],
        t=ta, t_native=ta, w=wa_n, sigma=err_a, sin=sin_a, cos=cos_a,
        parallax_factor_al=ae * sin_a + an * cos_a,
        parallax_factor_ac=-ae * cos_a + an * sin_a,
        p_e=ae, p_n=an,
    ))
    return M.build_joint_data('syn_sid', 'syn_ev', odf, gp, ga)


class Phase18Tests(unittest.TestCase):
    def test_hjd_utc_to_gaia_tcb_leap_seconds(self):
        # 2014-06-01 (TAI-UTC=35), 2016-01-01 (36), 2018-01-01 (37)
        hjds = np.array([2456809.5, 2457388.5, 2458119.5])
        t = E.hjd_utc_to_gaia_tcb(hjds)
        offsets_s = (t - (hjds - E.JD_GAIA_EPOCH)) * 86400.0
        self.assertGreater(offsets_s[0], 84.0)
        self.assertLess(offsets_s[0], 90.0)
        # Leap second (+1 s) plus exact TT->TCB relativistic drift over each span
        drift_01 = 1.550505e-8 * (hjds[1] - hjds[0]) * 86400.0
        drift_12 = 1.550505e-8 * (hjds[2] - hjds[1]) * 86400.0
        self.assertAlmostEqual(offsets_s[1] - offsets_s[0], 1.0 + drift_01, delta=1e-4)
        self.assertAlmostEqual(offsets_s[2] - offsets_s[1], 1.0 + drift_12, delta=1e-4)

    def test_error_never_silent_pass(self):
        jd = _make_synthetic_joint(np.random.default_rng(77), None)
        jd.fi[0] = np.nan
        jd.xfi[0] = np.nan
        res = D.screen_joint(jd, delta_chi2_min=25.0)
        self.assertFalse(res['candidate'])
        self.assertEqual(res['status'], 'error')

    def test_earth_parallax_sign_matches_real_gaia_dr4(self):
        zpath = ROOT / 'archives/v0.17.0/Phase17_Gaia_DR4_Q01_Q06_Raw_And_Derived.zip'
        if not zpath.exists():
            self.skipTest('v0.17.0 archive absent')
        with zipfile.ZipFile(zpath) as z:
            cat = pd.read_csv(io.BytesIO(z.read('01_data/phase17_fresh/sample.csv')), dtype={'source_id': str})
            checked = 0
            for _, row in cat.iterrows():
                fn = f'01_data/phase17_fresh/derived/{row.source_id}/astrometry_transit.csv'
                if fn not in z.namelist():
                    continue
                adf = pd.read_csv(io.BytesIO(z.read(fn)))
                pe, pn = E.earth_parallax_en(adf.t.to_numpy(), row.ra, row.dec, observer_au_scale=1.010)
                self.assertLess(float(np.max(np.abs(pe - adf.p_e.to_numpy()))), 0.015)
                self.assertLess(float(np.max(np.abs(pn - adf.p_n.to_numpy()))), 0.015)
                checked += 1
                if checked >= 3:
                    break
            self.assertEqual(checked, 3)

    def test_skowron_errcorr_both_branches(self):
        coeff = dict(gamma=1.65, epsilon=0.003, unit=28.2, backg=16.3, mag_01=13.2)
        mags = np.array([17.0, 14.0])
        errs = np.array([0.020, 0.002])
        out = E.apply_skowron_errcorr(mags, errs, coeff)
        self.assertAlmostEqual(out[0], math.hypot(1.65 * 0.020, 0.003), places=8)
        self.assertGreater(out[1], errs[1])
        np.testing.assert_allclose(E.apply_skowron_errcorr(mags, errs, None), errs)

    def test_pm_propagation_and_separation(self):
        # 100 mas/yr north over -17.5 yr moves dec by -1.75 arcsec
        ra_o, dec_o = E.propagate_gaia_to_epoch(np.array([268.0]), np.array([-29.0]), np.array([0.0]), np.array([100.0]), 2000.0, 2017.5)
        sep = E.ang_sep_arcsec(268.0, -29.0, ra_o, dec_o)
        self.assertAlmostEqual(float(sep[0]), 1.75, places=4)

    def test_fwer_threshold(self):
        self.assertEqual(D.compute_fwer_threshold(100, alpha=0.01), 25.0)
        self.assertAlmostEqual(D.compute_fwer_threshold(5000, alpha=0.01), 2.0 * math.log(500000.0), places=8)

    def test_score_cv_tab_single_visit_and_tie(self):
        base = dict(visit=[0, 1, 2], ellis_sq_pull=[1.0, 1.0, 1.0])
        t_one = pd.DataFrame({**base, **{f'{c}_sq_pull': [10.0, 0.5, 1.0] for c in ('null', 'point', 'point_trend', 'smooth')}})
        self.assertFalse(D.score_cv_tab(t_one)['cv_all_pass'])
        t_tie = pd.DataFrame({**base, **{f'{c}_sq_pull': [1.0, 1.0, 1.0] for c in ('null', 'point', 'point_trend', 'smooth')}})
        self.assertFalse(D.score_cv_tab(t_tie)['cv_all_pass'])
        t_ok = pd.DataFrame({**base, **{f'{c}_sq_pull': [3.0, 3.0, 3.0] for c in ('null', 'point', 'point_trend', 'smooth')}})
        self.assertTrue(D.score_cv_tab(t_ok)['cv_all_pass'])

    def test_zero_leakage_heldout_al_cv(self):
        rng = np.random.default_rng(1801)
        jd = _make_synthetic_joint(rng, 'ellis', thetaE=5.0)
        mask = (jd.visit % 5) != 0
        tw = jd.wa[mask].copy()
        e1, pos1 = M.fit_physical(jd, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=60, n_grid_seeds=2)
        p1 = M.predict_al_heldout(jd, e1, pos1, 'ellis', ~mask)
        s1, sp1 = M.fit_smooth_bump_dip_tied(jd, train_al_mask=mask, train_al_override=tw)

        # Corrupt held-out AL wildly!
        jd.wa[~mask] += 1000.0
        e2, pos2 = M.fit_physical(jd, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=60, n_grid_seeds=2)
        p2 = M.predict_al_heldout(jd, e2, pos2, 'ellis', ~mask)
        s2, sp2 = M.fit_smooth_bump_dip_tied(jd, train_al_mask=mask, train_al_override=tw)

        np.testing.assert_array_equal(p1, p2)
        self.assertEqual(e1['chi2'], e2['chi2'])
        np.testing.assert_array_equal(sp1[~mask], sp2[~mask])
        self.assertEqual(s1['chi2'], s2['chi2'])

    def test_joint_signature_gates_and_point_drift_rejection(self):
        # 1. Strong joint Ellis signal should be recovered as candidate
        jd_e = _make_synthetic_joint(np.random.default_rng(42), 'ellis', thetaE=6.0, tE=90.0, u0=0.45, piE=0.3)
        res_e = D.screen_joint(jd_e, delta_chi2_min=25.0)
        self.assertEqual(res_e['status'], 'evaluated')
        self.assertTrue(res_e['gate1_ogle_brightening'])
        self.assertTrue(res_e['gate2_gaia_brightening'])
        self.assertTrue(res_e['gate3_gaia_wobble'])
        self.assertGreater(res_e['dchi2_joint_point'], 50.0)
        self.assertTrue(res_e['candidate'], f'Expected Ellis recovery, got reject_stage={res_e["reject_stage"]}')

        # 2. Point lens + strong quadratic dimming drift MUST be rejected
        jd_p = _make_synthetic_joint(np.random.default_rng(43), 'point', thetaE=6.0, tE=90.0, u0=0.45, piE=0.3, quad_drift=-0.04)
        res_p = D.screen_joint(jd_p, delta_chi2_min=25.0)
        self.assertFalse(res_p['candidate'])

        # 3. Ellis with ZERO astrometric wobble MUST fail Gate 3
        jd_nowob = _make_synthetic_joint(np.random.default_rng(44), 'ellis', thetaE=0.0, tE=90.0, u0=0.45, piE=0.3)
        res_nw = D.screen_joint(jd_nowob, delta_chi2_min=25.0)
        self.assertFalse(res_nw['candidate'])
        self.assertEqual(res_nw['reject_stage'], 'failed_al_wobble')

        # 4. Flat null star MUST fail Gate 1
        jd_null = _make_synthetic_joint(np.random.default_rng(45), None)
        res_n = D.screen_joint(jd_null, delta_chi2_min=25.0)
        self.assertFalse(res_n['candidate'])
        self.assertEqual(res_n['reject_stage'], 'failed_ogle_brightening')


if __name__ == '__main__':
    unittest.main(verbosity=2)
