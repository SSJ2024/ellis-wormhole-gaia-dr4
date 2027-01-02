"""Unit and integrity tests for Phase 40 — Independent Galactic Bulge Survey Pilot."""

from __future__ import annotations

import json
import pathlib
import sys
import unittest

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
CODE = ROOT / '02_code'
RES = ROOT / '03_validation/phase40/results'
if str(CODE) not in sys.path:
    sys.path.insert(0, str(CODE))

import phase40_stage_a as A40_S
import phase40_audit as A40
import phase40_feasibility as F40


class TestPhase40(unittest.TestCase):
    def test_no_raw_kmtnet_data_tracked(self) -> None:
        priv = ROOT / '03_validation/phase40/raw_private'
        # Verify .gitignore covers raw_private and no raw CSV exists inside committed results/
        gi = (ROOT / '.gitignore').read_text()
        self.assertIn('03_validation/phase40/raw_private/', gi)
        for csv_p in RES.glob('*.csv'):
            with csv_p.open() as fh:
                first = fh.readline().strip()
            self.assertFalse(first.startswith('date,flux,err,chi2'), f'Raw KMTNet CSV found in results: {csv_p}')
        _ = priv

    def test_stage_a_catalog_invariants(self) -> None:
        cat = pd.read_csv(RES / 'cohort_100_catalog.csv', dtype={'gaia_source_id': str})
        self.assertEqual(len(cat), 100)
        self.assertEqual(cat['gaia_source_id'].nunique(), 100)
        self.assertEqual(set(cat['field']), {'BLG02', 'BLG03', 'BLG14', 'BLG04', 'BLG33'})
        for f, sub in cat.groupby('field'):
            self.assertEqual(len(sub), 20, f)
        self.assertTrue(((cat['phot_g_mean_mag'] >= 12.0) & (cat['phot_g_mean_mag'] <= 16.5)).all())

        # Alert-independence against local historical cohorts
        excl, _ = A40_S.load_local_exclusions(ROOT)
        self.assertEqual(len(set(cat['gaia_source_id']) & excl), 0)

    def test_giant_classifier_logic(self) -> None:
        fg = A40_S.classify_bulge_giant({
            'phot_g_mean_mag': 14.5, 'bp_rp': 0.9, 'parallax': 1.2, 'parallax_error': 0.03,
            'tentative_parallax_bias': 0.0, 'distance_gspphot': 830.0, 'teff': 5800.0, 'logg': 4.4, 'ebpminrp': 0.1,
        })
        self.assertEqual(fg['giant_class'], 'foreground_star')
        gi = A40_S.classify_bulge_giant({
            'phot_g_mean_mag': 15.8, 'bp_rp': 2.2, 'parallax': 0.12, 'parallax_error': 0.04,
            'tentative_parallax_bias': 0.0, 'distance_gspphot': 8100.0, 'teff': 4400.0, 'logg': 1.8, 'ebpminrp': 0.8,
        })
        self.assertEqual(gi['giant_class'], 'confirmed_distant_giant')
        self.assertTrue(gi['strict_distant_giant'])

    def test_kmtnet_diapl_constants_and_i_mag(self) -> None:
        self.assertAlmostEqual(A40.I_ZP_DIAPL, 27.90, places=2)
        i_est = A40.estimate_i_mag_from_gaia(16.439, 15.45, 1.75)
        self.assertGreater(i_est, 14.8)
        self.assertLess(i_est, 16.0)

    def test_geom_exposure_matches_phase39_scale(self) -> None:
        eg_bulge = F40.geom_exposure_per_star_pc3('halo_isothermal', 1.0e6, 7.5, 2.0, -3.0, 5.5, 0.0, 1.85)
        self.assertGreater(eg_bulge, 0.008)
        self.assertLess(eg_bulge, 0.011)

    def test_results_integrity_when_present(self) -> None:
        if not (RES / 'objective7_8_summary.json').exists():
            self.skipTest('Phase 40 downstream results not yet generated')
        aud_sum = json.loads((RES / 'objective4_audit_summary.json').read_text())
        inj_sum = json.loads((RES / 'objective5_summary.json').read_text())
        feas_sum = json.loads((RES / 'objective7_8_summary.json').read_text())
        self.assertEqual(aud_sum['n_enrolled'], 100)
        self.assertEqual(inj_sum['total_errors'], 0)
        self.assertIn(feas_sum['verdict'], {
            'GO_WITH_CONDITIONS',
            'CONDITIONAL_PREFER_TARGETED_OR_NORTHERN_BENCHMARK',
            'NO_GO_BULGE_UNDERPERFORMS_NORTHERN',
        })
        lock_sha = (RES / 'objective5_injection_lock.sha256').read_text().split()[0]
        import hashlib
        actual_sha = hashlib.sha256((RES / 'objective5_injection_lock.csv').read_bytes()).hexdigest()
        self.assertEqual(lock_sha, actual_sha)


if __name__ == '__main__':
    unittest.main()
