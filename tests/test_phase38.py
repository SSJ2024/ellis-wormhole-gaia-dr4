"""Unit and physics-identity regression tests for Phase 38."""

from __future__ import annotations

import math
import pathlib
import sys
import unittest

import numpy as np
from scipy.special import beta as beta_fn

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / '02_code'))

import phase36_physics as P36
import phase38_catalog as C38
import phase38_exposure as E38
import phase38_population as P38
import phase38_repro_audit as R38


class Phase38PhysicsAndExposureTests(unittest.TestCase):
    def test_ellis_geometry_matches_phase36_exactly(self) -> None:
        for a_km in (1.0e4, 1.0e5, 1.0e6):
            ref = P36.physical_geometry(a_km, source_distance_kpc=2.0, lens_distance_kpc=1.0, transverse_speed_km_s=50.0)
            re_km, theta_e, t_e, pi_e = P38.ellis_lensing_observables(a_km, 1.0, 2.0, 50.0)
            self.assertTrue(math.isclose(float(re_km), ref['einstein_radius_km'], rel_tol=1e-12))
            self.assertTrue(math.isclose(float(theta_e), ref['theta_e_mas'], rel_tol=1e-12))
            self.assertTrue(math.isclose(float(t_e), ref['t_e_days'], rel_tol=1e-12))
            self.assertTrue(math.isclose(float(pi_e), ref['pi_e'], rel_tol=1e-12))

    def test_uniform_optical_depth_matches_analytic_beta_integral(self) -> None:
        """For uniform n_0=1, tau(a; D_S) = pi * (pi/4)^(2/3) * a^(4/3) * D_S^(5/3) * B(5/3, 5/3)."""
        model = P38.POPULATION_MODELS['uniform_local_v50']
        a_km = 1.0e5
        ds_kpc = 3.2
        a_pc = a_km / P38.PC_KM
        ds_pc = ds_kpc * 1000.0
        analytic = (
            math.pi * ((math.pi / 4.0) ** (2.0 / 3.0))
            * (a_pc ** (4.0 / 3.0)) * (ds_pc ** (5.0 / 3.0))
            * float(beta_fn(5.0 / 3.0, 5.0 / 3.0))
        )
        numeric = P38.optical_depth_per_unit_n0(model, a_km, l_deg=60.0, b_deg=14.0, d_s_kpc=ds_kpc, n_x=80)
        self.assertTrue(math.isclose(numeric, analytic, rel_tol=1e-4))

    def test_paczynski_rate_timescale_optical_depth_identity(self) -> None:
        """Verify exact identity: Gamma(u<=1) * (pi/2) * <t_E>_Gamma / yr == tau for every Galactic model."""
        for name, model in P38.POPULATION_MODELS.items():
            res = P38.event_rate_and_mean_te_per_unit_n0(
                model, throat_radius_km=1.0e5, l_deg=55.0, b_deg=14.0, d_s_kpc=2.5,
                ra_deg=278.0, dec_deg=24.0, pmra_masyr=-3.5, pmdec_masyr=-7.2, u_max=1.0,
            )
            lhs = res['rate_per_n0_pc3_yr'] * (0.5 * math.pi) * (res['mean_tE_days'] / P38.JULIAN_YEAR_DAYS)
            rhs = res['tau_per_n0_pc3']
            self.assertTrue(math.isclose(lhs, rhs, rel_tol=5e-3), f'{name}: {lhs} != {rhs}')

    def test_spatial_density_normalized_at_sun(self) -> None:
        for model in P38.POPULATION_MODELS.values():
            f0 = float(P38.spatial_density_ratio(model, np.array([0.0]), l_deg=60.0, b_deg=14.0)[0])
            self.assertTrue(math.isclose(f0, 1.0, rel_tol=1e-12))

    def test_edsd_distance_posterior_normalizes_and_recovers_high_snr_parallax(self) -> None:
        _, w, stats = C38.distance_posterior_quadrature(
            parallax_mas=0.5, parallax_err_mas=0.01, scale_length_kpc=1.35, parallax_bias_mas=0.0,
        )
        self.assertTrue(math.isclose(float(np.sum(w)), 1.0, rel_tol=1e-9))
        self.assertLess(abs(stats['d_median_kpc'] - 2.0), 0.05)
        _, w_neg, stats_neg = C38.distance_posterior_quadrature(
            parallax_mas=-0.05, parallax_err_mas=0.08, scale_length_kpc=1.35,
        )
        self.assertTrue(math.isclose(float(np.sum(w_neg)), 1.0, rel_tol=1e-9))
        self.assertTrue(math.isfinite(stats_neg['d_median_kpc']) and stats_neg['d_median_kpc'] > 1.0)

    def test_efficiency_calibration_matches_phase36_and_phase37_anchors(self) -> None:
        cal = E38.verify_efficiency_calibration()
        self.assertLess(cal['phase36_max_abs_residual'], 0.025)
        self.assertLess(cal['phase37_max_abs_residual'], 0.045)

    def test_efficiency_mode_ordering_and_matched_domain(self) -> None:
        th = np.array([0.713, 3.308, 15.354])
        te = np.array([24.68, 114.55, 531.68])
        dec = E38.u_eff_decomposed(th, te, survey='ZTF')
        # Strict ordering on shared [0, 2.0] and [0, 1.85] domains (zero domain mismatch!)
        self.assertTrue(bool(np.all(dec['u_cons_tested'] <= dec['u_tested_box'] + 1e-12)))
        self.assertTrue(bool(np.all(dec['u_tested_box'] + dec['u_untested_gap'] <= dec['u_emp'] + 1e-12)))
        self.assertTrue(bool(np.all(dec['u_emp'] <= dec['u_ceiling_2p0'] + 1e-12)))
        self.assertTrue(bool(np.all(dec['u_emp_1p85'] <= dec['u_ceiling_1p85'] + 1e-12)))
        # Untested u0 in (0.35, 1.15) contributes ~45% at 100k km and ~55% at 1M km
        gap_frac_100k = float(dec['u_untested_gap'][1] / dec['u_emp'][1])
        gap_frac_1M = float(dec['u_untested_gap'][2] / dec['u_emp'][2])
        self.assertGreater(gap_frac_100k, 0.40)
        self.assertGreater(gap_frac_1M, 0.50)

    def test_kish_deff_monotonic_in_rho(self) -> None:
        counts = {'G041p14': 128, 'G043p14': 166, 'G045p14': 122}
        deffs = [E38.kish_design_effect(counts, rho)[0] for rho in E38.RHO_GRID]
        self.assertEqual(deffs[0], 1.0)
        self.assertTrue(all(b > a for a, b in zip(deffs, deffs[1:])))

    def test_ueff_grid_matches_exact_u_eff_width(self) -> None:
        grid = E38._get_ueff_grid('ZTF', 'ZTF', 'late')
        th = np.array([1.2, 3.308, 15.354])
        te = np.array([40.0, 114.55, 531.68])
        ev = grid.evaluate(th, te)
        dec = E38.u_eff_decomposed(th, te, survey='ZTF')
        np.testing.assert_allclose(ev['u_emp'], dec['u_emp'], rtol=0.015, atol=1e-3)
        np.testing.assert_allclose(ev['u_tested_box'], dec['u_tested_box'], rtol=0.02, atol=1e-3)
        np.testing.assert_allclose(ev['u_untested_gap'], dec['u_untested_gap'], rtol=0.02, atol=1e-3)
        np.testing.assert_allclose(ev['u_cons_tested'], dec['u_cons_tested'], rtol=0.03, atol=1e-3)

    def test_objective1_simd_probe_point_and_mul_invariant(self) -> None:
        probe = R38.probe_numpy_simd_dispatch()
        self.assertTrue(probe['point_exact_match'])
        self.assertTrue(probe['ellis_mul_exact_match'])


if __name__ == '__main__':
    unittest.main()
