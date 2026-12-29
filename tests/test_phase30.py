"""Deterministic unit tests for Phase 30 Detector v5, protocol invariants, signal sealing, and parallax."""
import json, math, pathlib, sys, zipfile
import unittest
import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))
import phase19_ephem as E19
import phase25_cadence as c
import phase29_sim_gate as S29
import phase30_detector as D30
import phase30_stage_a as A30
import phase30_stage_b as B30


class Phase30Tests(unittest.TestCase):
    def test_detector_v5_ccd_flag_and_multiccd_guard(self):
        self.assertEqual(D30.ALLOWED_CCD_FLAGS_V5, (0, 8192))
        self.assertEqual(D30.MIN_AF_CCDS_V5, 2)
        self.assertTrue(D30.is_clean_ccd_flag_v5(0))
        self.assertTrue(D30.is_clean_ccd_flag_v5(8192))
        for bad in (6, 16, 32, 64, 128, 512, 528, 592, 622, 1024, 8256, 8720):
            self.assertFalse(D30.is_clean_ccd_flag_v5(bad), f'Expected flag {bad} to be rejected')

    def test_v5_eliminates_transit_117411436704600158_without_agis_cut(self):
        # Directly verify on real archived Phase 28 Gaia DR4 receipt for b310 4065901468740408448
        raw_zip = pathlib.Path('archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip')
        with zipfile.ZipFile(raw_zip) as zf:
            with zf.open('raw_gaia/b310_4065901468740408448_gaia_al.response') as f:
                aa = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
            with zf.open('raw_gaia/b310_4065901468740408448_gaia_g.response') as f:
                pp = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
        ga, gp, ccd, e_agis, n_agis, stats = D30.load_gaia_real_v5(aa, pp, 272.1703269, -24.0837616)
        self.assertNotIn('117411436704600158', set(ga['transit_id'].astype(str)))
        self.assertNotIn('117411436704600158', set(gp['transit_id'].astype(str)))
        # Ensure clean non-AGIS transits (cf=(512,8192,0,...,0), n_ccd=9) are RETAINED (no AGIS drop!)
        self.assertIn('17608773159674762', set(ga['transit_id'].astype(str)))
        self.assertTrue((ga['n_ccd'] >= 2).all())

    def test_fields_and_window_grid(self):
        self.assertEqual(len(A30.FIELDS), 4)
        self.assertEqual(4 * A30.ENROLL_PER_FIELD, 120)
        self.assertEqual(len(A30.WINDOWS_14), 14)
        self.assertEqual(120 * len(A30.WINDOWS_14), 1680)
        for name, (ra, dec, l0, b0) in A30.FIELDS.items():
            self.assertEqual(abs(b0), 14.0)
            self.assertLess(dec, -10.0)

    def test_stage_b_signal_sealing_allowlists(self):
        for forbidden in ('centroid_pos_al', 'g_flux', 'g_flux_mag'):
            self.assertNotIn(forbidden, B30.AA_SAFE)
            self.assertNotIn(forbidden, B30.PP_SAFE)
        sample = b'source_id,transit_id,g_obs_time,g_flux,g_flux_error,g_n_obs\n1,10,2760.5,999.0,0.5,9\n'
        rows, st = B30.csv_rows_allowlist(sample, B30.PP_SAFE)
        self.assertEqual(st, 'OK')
        self.assertEqual(len(rows), 1)
        self.assertNotIn('g_flux', rows[0])

    def test_earth_parallax_matches_gaia_dr4_al(self):
        # Guard against double-JD_GAIA_EPOCH regression in Phase 30
        raw_zip = pathlib.Path('archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip')
        with zipfile.ZipFile(raw_zip) as zf:
            with zf.open('raw_gaia/b310_4065901468740408448_gaia_al.response') as f:
                aa = pd.read_csv(f, usecols=S29.AA_SAFE)
        t_ga = np.array([float(str(s).strip('()[]').split(',')[1]) / 86400e9 for s in aa['obs_time_tcb']])
        phi = np.deg2rad([float(str(s).strip('()[]').split(',')[1]) for s in aa['scan_pos_angle']])
        pe, pn = E19.earth_parallax_en(t_ga, 272.1703269, -24.0837616, observer_au_scale=1.01)
        pred_al = pe * np.sin(phi) + pn * np.cos(phi)
        obs_al = aa['parallax_factor_al'].to_numpy(float)
        ok = np.isfinite(pred_al) & np.isfinite(obs_al)
        rms = float(np.sqrt(np.mean((pred_al[ok] - obs_al[ok]) ** 2)))
        self.assertLess(rms, 0.03)

    def test_single_band_window_rule_unchanged(self):
        mid = 55197 + 2760
        before = [mid - 30 + i for i in range(3)]
        after = [mid + 10 + i for i in range(9)]
        outside = [mid - 200 + i for i in range(10)]
        self.assertTrue(c.independent_window(before + after + outside, 2760, 120)['independent_rich'])
        self.assertFalse(c.independent_window(before + after[:8] + outside, 2760, 120)['independent_rich'])

    def test_exact_onesided_95_ub(self):
        import phase30_real_search as R30
        self.assertAlmostEqual(R30.exact_one_sided_95_ub(3), 0.63160, places=4)
        self.assertAlmostEqual(R30.exact_one_sided_95_ub(100), 0.02951, places=4)


if __name__ == '__main__':
    unittest.main(verbosity=2)
