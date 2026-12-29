"""Deterministic unit and regression tests for Phase 19 fixes and multi-survey pipeline."""
import math
from pathlib import Path
import tempfile
import unittest
import numpy as np
import pandas as pd

import dev_fit as F
import phase19_ephem as E
import phase19_models as M
import phase19_detector as D


def _make_syn_multisurvey(rng, model_name=None, thetaE=6.0, tE=110.0, u0=0.45,
                          piE=0.25, frac_I=0.85, frac_K=0.70, frac_G=0.80,
                          quad_drift=0.0, with_kmt=True, drop_agis_transit=False):
    ti = np.sort(np.r_[np.linspace(1600.0, 2900.0, 320), np.linspace(2200.0, 2600.0, 180)])
    tk = np.sort(np.linspace(2260.0, 2540.0, 220))
    v_centers = np.linspace(1720.0, 3550.0, 11)
    ta = np.sort(np.concatenate([vc + np.linspace(-0.2, 0.2, 5) for vc in v_centers]))
    ra_deg, dec_deg = 268.0, -29.0
    ie, in_ = E.earth_parallax_en(ti, ra_deg, dec_deg, observer_au_scale=1.0)
    ke, kn = E.earth_parallax_en(tk, ra_deg, dec_deg, observer_au_scale=1.0)
    ae, an = E.earth_parallax_en(ta, ra_deg, dec_deg, observer_au_scale=1.010)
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
    odf = pd.DataFrame(dict(hjd=ti + E.JD_GAIA_EPOCH, t=ti, flux=fi + rng.normal(0.0, err_i), flux_err=err_i, p_e=ie, p_n=in_))
    # KMTNet with distinct zero-point flux scale (2.5x) to verify cross-survey scaling!
    kdf = pd.DataFrame(dict(hjd=tk + E.JD_GAIA_EPOCH, t=tk, flux=2.5 * (fk + rng.normal(0.0, err_k)), flux_err=2.5 * err_k, p_e=ke, p_n=kn))
    tids = [str(i) for i in range(len(ta))]
    gp = pd.DataFrame(dict(transit_id=tids, g_obs_time=ta, g_flux=(fg + rng.normal(0.0, err_g)) * 1000.0, g_flux_error=err_g * 1000.0, p_e=ae, p_n=an))
    ga = pd.DataFrame(dict(
        transit_id=tids, t=ta, t_native=ta, w=wa + rng.normal(0.0, err_a), sigma=err_a,
        sin=sin_a, cos=cos_a, parallax_factor_al=ae * sin_a + an * cos_a,
        parallax_factor_ac=-ae * cos_a + an * sin_a, p_e=ae, p_n=an,
    ))
    ccd_rows = []
    for i, tid in enumerate(tids):
        # Drop AGIS flag on transit 0 & 1 to reproduce Phase 18's fatal crash bug!
        is_agis = not (drop_agis_transit and i in (0, 1))
        for c_off in (-0.0001, 0.0001):
            ccd_rows.append(dict(
                transit_id=tid, t=ta[i] + c_off, sin=sin_a[i], cos=cos_a[i],
                sigma=err_a[i] * math.sqrt(2.0), agis=is_agis, selected=True,
            ))
    ccd = pd.DataFrame(ccd_rows)
    kmt = [('KMTC_I', kdf)] if with_kmt else None
    return M.build_joint_data('syn_sid', 'syn_ev', odf, gp, ga, kmt_streams=kmt, ccd_df=ccd)


class Phase19Tests(unittest.TestCase):
    def test_ccd_projection_handles_missing_agis_transits(self):
        jd = _make_syn_multisurvey(np.random.default_rng(19), 'ellis', drop_agis_transit=True)
        proj = M._ccd_projection_joint(jd)
        H = proj(2400.0, 50.0)
        self.assertEqual(H.shape, (len(jd.ta), 2))
        self.assertTrue(np.isfinite(H).all())
        # Should NOT crash smooth_bump_dip_tied (Phase 18 crashed here!)
        sm, pred = M.fit_smooth_bump_dip_tied(jd)
        self.assertTrue(np.isfinite(sm['chi2']))
        self.assertTrue(np.isfinite(pred).all())

    def test_solve_fs_fb_bounded_matches_grid_optimum(self):
        rng = np.random.default_rng(1902)
        mag = np.linspace(1.0, 4.0, 100)
        sf = np.full(100, 0.02)
        for frac in (0.02, 0.05, 0.4, 0.99, 1.3):
            f_true = 10.0 * (1.0 + frac * (mag - 1.0)) + rng.normal(0.0, sf)
            r, fs, fb = M.solve_fs_fb_bounded(mag, f_true / sf, sf)
            self.assertGreaterEqual(fs, 0.0)
            self.assertGreaterEqual(fb, 0.0)
            self.assertLessEqual(fb, M.FB_OVER_FS_MAX * fs + 1e-9)
            # Compare against dense grid over frac in [FRAC_MIN, 1.0]
            best_c = np.inf
            for fr in np.linspace(M.FRAC_MIN, 1.0, 200):
                bm = (1.0 + fr * (mag - 1.0)) / sf
                b0 = float((bm @ (f_true / sf)) / (bm @ bm))
                c = float(np.sum((f_true / sf - b0 * bm) ** 2))
                best_c = min(best_c, c)
            self.assertLessEqual(float(r @ r), best_c + 1e-4)

    def test_p2p_mad_avoids_peak_inflation_on_uncatalogued_curve(self):
        rng = np.random.default_rng(1903)
        hjd = 2457000.0 + np.linspace(0.0, 600.0, 200)
        # Strong microlensing peak on unit-calibrated white noise (err=0.01)
        u = np.hypot((hjd - 2457300.0) / 40.0, 0.15)
        mag = 16.0 - 2.5 * np.log10((u * u + 2) / (u * np.sqrt(u * u + 4))) + rng.normal(0.0, 0.01, len(hjd))
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / 'test.dat'
            p.write_text('\n'.join(f'{h:.5f} {m:.5f} 0.0100 1.2 100' for h, m in zip(hjd, mag)))
            _, meta = E.read_ogle_phot_p19(p, 268.0, -29.0, errcorr_coeff=None, t0_hjd=None, tau=None)
            self.assertEqual(meta['scale_method'], 'p2p_mad')
            self.assertLess(meta['mad_scale'], 1.45)
            self.assertLess(meta['mad_scale'], 0.6 * meta['mad_norm_raw'])
            # Realistic 1-day cadence bulge sampling: p2p_mad stays ~1.0 despite strong peak
            hjd2 = 2457000.0 + np.arange(0.0, 600.0, 1.0)
            u2 = np.hypot((hjd2 - 2457300.0) / 40.0, 0.15)
            mag2 = 16.0 - 2.5 * np.log10((u2 * u2 + 2) / (u2 * np.sqrt(u2 * u2 + 4))) + rng.normal(0.0, 0.01, len(hjd2))
            p2 = Path(td) / 'test_daily.dat'
            p2.write_text('\n'.join(f'{h:.5f} {m:.5f} 0.0100 1.2 100' for h, m in zip(hjd2, mag2)))
            _, meta2 = E.read_ogle_phot_p19(p2, 268.0, -29.0, errcorr_coeff=None, t0_hjd=None, tau=None)
            self.assertLess(meta2['mad_scale'], 1.15)

    def test_kmtnet_pysis_sign_and_binning(self):
        # F = 10^(-0.4*(mag-28.0)) = F_ref - Delta_flux
        f_ref = 10.0 ** (-0.4 * (17.0 - 28.0))
        lines = ['# HJD  Delta_flux flux_err mag mag_err fwhm sky secz']
        for i, d in enumerate(np.linspace(7500.0, 7600.0, 80)):
            mag = 17.0 - (0.5 if abs(d - 7550.0) < 3.0 else 0.0)
            fl = 10.0 ** (-0.4 * (mag - 28.0))
            dfl = f_ref - fl
            lines.append(f'{d:.5f} {dfl:.4f} 100.0 {mag:.4f} 0.015 4.0 1000 1.3')
        # Add one bad FWHM outlier frame
        lines.append('7551.00000 0.0 100.0 17.0 0.015 25.0 1000 1.3')
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / 'KMTC01_I.pysis'
            p.write_text('\n'.join(lines))
            df, meta = E.read_kmtnet_pysis(p, 268.0, -29.0, bin_d=0.5)
            self.assertEqual(meta['status'], 'ok')
            self.assertEqual(meta['n_drop_qual'], 1)
            self.assertGreater(df['flux'].max(), 1.5)
            self.assertAlmostEqual(float(df['flux'].min()), 1.0, delta=0.01)
            self.assertGreater(float(df['hjd'].min()), 2457000.0)

    def test_zero_leakage_cv_multisurvey(self):
        jd = _make_syn_multisurvey(np.random.default_rng(1905), 'ellis', thetaE=5.5, with_kmt=True, drop_agis_transit=True)
        mask = (jd.visit % 5) != 0
        tw = jd.wa[mask].copy()
        e1, pos1 = M.fit_physical(jd, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=60, n_grid_seeds=2)
        p1 = M.predict_al_heldout(jd, e1, pos1, 'ellis', ~mask)
        s1, sp1 = M.fit_smooth_bump_dip_tied(jd, train_al_mask=mask, train_al_override=tw)

        jd.wa[~mask] += 1000.0
        e2, pos2 = M.fit_physical(jd, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=60, n_grid_seeds=2)
        p2 = M.predict_al_heldout(jd, e2, pos2, 'ellis', ~mask)
        s2, sp2 = M.fit_smooth_bump_dip_tied(jd, train_al_mask=mask, train_al_override=tw)

        np.testing.assert_array_equal(p1, p2)
        self.assertEqual(e1['chi2'], e2['chi2'])
        np.testing.assert_array_equal(sp1[~mask], sp2[~mask])
        self.assertEqual(s1['chi2'], s2['chi2'])

    def test_multisurvey_recovery_drift_rejection_and_missing_agis(self):
        # 1. Ellis signal across OGLE + KMTNet (scaled 2.5x!) + Gaia G + Gaia AL (with missing AGIS CCD transits!)
        jd_e = _make_syn_multisurvey(np.random.default_rng(1910), 'ellis', thetaE=6.0, tE=110.0, u0=0.45, piE=0.25, with_kmt=True, drop_agis_transit=True)
        res_e = D.screen_joint(jd_e, delta_chi2_min=25.0)
        self.assertEqual(res_e['status'], 'evaluated')
        self.assertTrue(res_e['candidate'], f"Expected multi-survey Ellis recovery, got {res_e['reject_stage']}")
        self.assertGreater(res_e['n_kmt'], 100)

        # 2. Point lens + strong quadratic dimming drift MUST be rejected!
        jd_d = _make_syn_multisurvey(np.random.default_rng(1911), 'point', thetaE=6.0, tE=110.0, u0=0.45, piE=0.25, quad_drift=-0.04, with_kmt=True)
        res_d = D.screen_joint(jd_d, delta_chi2_min=25.0)
        self.assertFalse(res_d['candidate'])

        # 3. Ellis WITH real stellar quadratic drift should still be distinguishable in equal-freedom trend test!
        jd_ed = _make_syn_multisurvey(np.random.default_rng(1912), 'ellis', thetaE=6.0, tE=110.0, u0=0.45, piE=0.25, quad_drift=-0.03, with_kmt=True)
        et, _ = M.fit_physical(jd_ed, 'ellis', trend_deg=2, max_nfev=120, n_grid_seeds=3)
        pt, _ = M.fit_physical(jd_ed, 'point', trend_deg=2, warm_starts=[et], max_nfev=120, n_grid_seeds=3)
        self.assertGreater(pt['chi2'] - et['chi2'], 25.0)

        # 4. NaN error never passes silently
        jd_nan = _make_syn_multisurvey(np.random.default_rng(1913), None)
        jd_nan.streams[0].f[0] = np.nan
        jd_nan.streams[0].xf[0] = np.nan
        res_nan = D.screen_joint(jd_nan, delta_chi2_min=25.0)
        self.assertEqual(res_nan['status'], 'error')
        self.assertFalse(res_nan['candidate'])

    def test_score_cv_tab_detects_tampered_mixture(self):
        rows = []
        for v in range(5):
            for j in range(2):
                rows.append(dict(
                    visit=v,
                    null_sq_pull=4.0, smooth_sq_pull=4.0,
                    ellis_sq_pull=1.0, ellis_opp_sq_pull=1.0, ellis_w0=0.6, ellis_w1=0.4, ellis_mix_nll=1.0,
                    point_sq_pull=3.0, point_opp_sq_pull=3.0, point_w0=1.0, point_w1=0.0, point_mix_nll=3.0,
                    point_trend_sq_pull=3.0, point_trend_opp_sq_pull=3.0, point_trend_w0=1.0, point_trend_w1=0.0, point_trend_mix_nll=3.0,
                ))
        tab = pd.DataFrame(rows)
        sc = D.score_cv_tab(tab, mode='bimodal')
        self.assertTrue(sc['cv_all_pass'])
        bad = tab.copy()
        bad.loc[0, 'ellis_mix_nll'] = 0.2
        with self.assertRaises(ValueError):
            D.score_cv_tab(bad, mode='bimodal')


if __name__ == '__main__':
    unittest.main(verbosity=2)
