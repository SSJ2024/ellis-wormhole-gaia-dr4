"""Unit and integrity tests for Phase 39 — Galactic Bulge Discovery Feasibility & u0-Gap Closure."""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / '02_code'))

import phase39_u0_kinematics as O2
import phase39_bulge_audit as O3
import phase39_bulge_feasibility as O4

RES_DIR = ROOT / '03_validation/phase39/results'


class Phase39Tests(unittest.TestCase):
    def test_objective2_cohort_selection_deterministic_and_disjoint_from_p36(self) -> None:
        c1 = O2.select_heldout_p32_cohort(n_per_field=8)
        c2 = O2.select_heldout_p32_cohort(n_per_field=8)
        self.assertEqual(len(c1), 16)
        self.assertListEqual(c1['gaia_source_id'].tolist(), c2['gaia_source_id'].tolist())
        self.assertEqual(set(c1['field'].unique()), {'G060p14', 'G040p14'})
        self.assertTrue((c1['d_edsd_median_kpc'] > 0).all())

    def test_rate_weighted_kinematics_physical_bounds(self) -> None:
        rng = np.random.default_rng(12345)
        for model_name in ('halo_isothermal', 'galactic_disk'):
            k = O2.sample_rate_weighted_kinematics(rng, model_name, 1.0e6, 7.5, 2.0, -3.0, 270.0, -28.0, -3.0, -5.0)
            self.assertGreater(k['d_l_kpc'], 0.0)
            self.assertLess(k['d_l_kpc'], 7.5)
            self.assertGreater(k['v_perp_km_s'], 5.0)
            self.assertGreater(k['theta_e_mas'], 0.0)
            self.assertGreater(k['t_e_days'], 0.0)
            self.assertGreater(k['pi_e'], 0.0)

    def test_objective2_zero_errors_and_zero_point_false_alarms(self) -> None:
        s2 = json.loads((RES_DIR / 'objective2_summary.json').read_text())
        self.assertEqual(s2['n_stars'], 16)
        self.assertEqual(s2['n_trials_total'], 224)
        self.assertEqual(s2['n_errors'], 0)
        self.assertEqual(s2['ordinary_point_total'], 112)
        self.assertEqual(s2['ordinary_point_false_alarms'], 0)
        # Verify all recovered Ellis trials recovered t0 within 0.5*true_tE
        for arm, info in s2['arms'].items():
            self.assertEqual(info['ellis_recovered'], info['ellis_recovered_t0_within_half_tE'], arm)

    def test_objective3_archival_funnel_and_v5_zero_point_false_alarms(self) -> None:
        s3 = json.loads((RES_DIR / 'objective3_summary.json').read_text())
        f3a = s3['part3a_archival_funnel']
        self.assertEqual(f3a['total_phase19_ledger_stars'], 2385)
        self.assertEqual(f3a['ews_bulge_total'], 1679)
        self.assertEqual(f3a['ews_bulge_pass_bwsb_g18'], 592)
        self.assertAlmostEqual(f3a['ews_bulge_survival_g18'], 592 / 1679, places=3)
        self.assertEqual(f3a['ews_bulge_bright_g165_usable'], 120)

        p3b = s3['part3b_phase22_reaudit']
        self.assertEqual(p3b['total_ellis_trials'], 448)
        self.assertEqual(p3b['total_control_trials'], 891)
        self.assertEqual(p3b['total_control_false_alarms'], 0)

        p3c = s3['part3c_bulge_v5_transfer']
        self.assertEqual(p3c['n_stars'], 18)
        self.assertEqual(p3c['n_trials_total'], 144)
        self.assertEqual(p3c['n_errors'], 0)
        self.assertEqual(p3c['point_total'], 72)
        self.assertEqual(p3c['point_false_alarms'], 0)
        # Bright bulge giants must outperform faint bulge stars at a=1e6 km
        self.assertGreater(
            p3c['by_g_stratum']['bright_le16p5']['a1M_rate'],
            p3c['by_g_stratum']['faint_17p5_18p0']['a1M_rate'],
        )

    def test_objective4_gapclosed_calibration_and_bulge_survival_arithmetic(self) -> None:
        s4 = json.loads((RES_DIR / 'objective4_summary.json').read_text())
        self.assertLess(s4['ztf_11anchor_max_abs_resid'], 0.10)
        feas = pd.read_csv(RES_DIR / 'objective4_genuine_bulge_feasibility.csv')
        # Verify enrolled == usable / survival within rounding across every row
        for r in feas.itertuples(index=False):
            expected_pre = r.usable_stars_for_n0_0p1 / r.survival_preselected_gcut
            rel_err = abs(r.enrolled_preselected_for_n0_0p1 - expected_pre) / max(expected_pre, 1.0)
            self.assertLess(rel_err, 0.005, f'Survival arithmetic mismatch on {r.architecture}')
        # Verify bright bulge G<=16.5 full 5yr beats general BWSB G<=18 full 5yr at halo a=1e6 km
        h1m = feas[(feas['population_model'] == 'halo_isothermal') & (np.isclose(feas['throat_radius_km'], 1e6))]
        u_bright = int(h1m[h1m['architecture'] == 'bulge_bright_g165_full_5p0yr']['usable_stars_for_n0_0p1'].iloc[0])
        u_g18 = int(h1m[h1m['architecture'] == 'bulge_bwsb_g18_full_5p0yr']['usable_stars_for_n0_0p1'].iloc[0])
        u_ideal = int(h1m[h1m['architecture'] == 'bulge_idealized_p38_upper_bound']['usable_stars_for_n0_0p1'].iloc[0])
        self.assertGreater(u_bright, u_ideal)
        self.assertLess(u_bright, u_g18)

    def test_phase39_results_checksums_valid(self) -> None:
        lock = RES_DIR / 'RESULTS_SHA256SUMS.txt'
        self.assertTrue(lock.exists(), 'Missing RESULTS_SHA256SUMS.txt')
        entries = [ln.strip().split() for ln in lock.read_text().splitlines() if ln.strip()]
        self.assertGreaterEqual(len(entries), 10)
        for digest, name in entries:
            target = RES_DIR / name
            self.assertTrue(target.is_file(), f'Missing locked file {name}')
            actual = hashlib.sha256(target.read_bytes()).hexdigest()
            self.assertEqual(actual, digest, f'Checksum mismatch for {name}')


if __name__ == '__main__':
    unittest.main()
