"""Deterministic unit tests for Phase 31 WINDOWS_99, signal sealing, both-band emission, witness diversity, binary diag, and parallax/v5 invariants."""
import math, pathlib, sys, zipfile
import unittest
import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))
import phase19_ephem as E19
import phase29_sim_gate as S29
import phase30_detector as D30
import phase31_binary_diag as BD31
import phase31_real_search as R31
import phase31_sim_gate as S31
import phase31_stage_b as B31


class Phase31Tests(unittest.TestCase):
    def test_windows_99_regular_full_mission_grid(self):
        self.assertEqual(len(B31.T0_GRID), 33)
        self.assertEqual(B31.T0_GRID[0], 1900)
        self.assertEqual(B31.T0_GRID[-1], 3500)
        self.assertEqual(B31.TE_GRID, (30, 60, 120))
        self.assertEqual(len(B31.WINDOWS_99), 99)
        self.assertEqual(120 * len(B31.WINDOWS_99), 11880)
        self.assertEqual(len(set(B31.WINDOWS_99)), 99)

    def test_stage_b_signal_sealing_allowlists(self):
        for bad in ('mag', 'flux', 'limit', 'centroid_pos_al', 'g_flux'):
            self.assertNotIn(bad, B31.SAFE_ASASSN_COLS)
            self.assertNotIn(bad, B31.SAFE_GAIA_COLS)
        self.assertNotIn('centroid_pos_al', S31.AA_SAFE)
        self.assertNotIn('g_flux', S31.PP_SAFE)

    def test_binary_excess_diagnostic_flags(self):
        # Mimics Phase 30 G350m14 6721645121283876224 unresolved binary signature
        bin_row = dict(
            n_AL=79, null_chi2_AL=4055.1, e_agis_mas=0.0,
            dchi2_AL_null=215.33, dchi2_ground_null=-0.004,
            ellis_tE=5.0, point_tE=5.0,
        )
        res = BD31.classify_astrometric_excess(bin_row)
        self.assertTrue(res['flag_high_null_red_al'])
        self.assertTrue(res['flag_al_only_te_cap'])
        self.assertTrue(res['flag_binary_excess_diag'])
        self.assertGreater(res['null_red_chi2_AL'], 50.0)

        clean_row = dict(
            n_AL=62, null_chi2_AL=6.92, e_agis_mas=0.05,
            dchi2_AL_null=0.2, dchi2_ground_null=12.0,
            ellis_tE=120.0, point_tE=118.0,
        )
        res_c = BD31.classify_astrometric_excess(clean_row)
        self.assertFalse(res_c['flag_binary_excess_diag'])
        self.assertEqual(res_c['binary_diag_reasons'], 'clean')

    def test_v5_eliminates_transit_117411436704600158_without_agis_cut(self):
        raw_zip = pathlib.Path('archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip')
        with zipfile.ZipFile(raw_zip) as zf:
            with zf.open('raw_gaia/b310_4065901468740408448_gaia_al.response') as f:
                aa = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
            with zf.open('raw_gaia/b310_4065901468740408448_gaia_g.response') as f:
                pp = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
        ga, gp, ccd, e_agis, n_agis, stats = D30.load_gaia_real_v5(aa, pp, 272.1703269, -24.0837616)
        self.assertNotIn('117411436704600158', set(ga['transit_id'].astype(str)))
        self.assertNotIn('117411436704600158', set(gp['transit_id'].astype(str)))
        self.assertIn('17608773159674762', set(ga['transit_id'].astype(str)))

    def test_earth_parallax_matches_gaia_dr4_al(self):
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

    def test_exact_onesided_95_ub_values(self):
        self.assertAlmostEqual(R31.exact_one_sided_95_ub(33), 0.08678, places=4)
        self.assertAlmostEqual(R31.exact_one_sided_95_ub(82), 0.03587, places=4)
        self.assertAlmostEqual(R31.exact_one_sided_95_ub(115), 0.02571, places=4)

    def test_phase31_stage_b_both_band_and_witness_invariants(self):
        p30 = pathlib.Path('03_validation/phase30/results')
        p31 = pathlib.Path('03_validation/phase31/results')
        if not (p31 / 'joint_qualified_window_bands.csv').exists():
            self.skipTest('Phase 31 Stage B outputs not yet generated')
        wb = pd.read_csv(p31 / 'joint_qualified_window_bands.csv', dtype={'gaia_source_id': str})
        self.assertTrue((wb['f_frac_16as'] >= 0.80).all())
        self.assertEqual(set(wb['band'].unique()), {'V', 'g'})
        # Confirm both-band windows are represented separately (no dropped g band!)
        dups = wb.groupby(['gaia_source_id', 't0_tcb', 'tE_days'])['band'].nunique()
        self.assertGreater(int((dups == 2).sum()), 0)
        # Confirm 8 unique (field, band) witnesses if raw_gaia/cohort available
        wits = S31.pick_witnesses(p30, p31)
        self.assertEqual(len(wits), 8)
        self.assertEqual(len({w['source_id'] for w in wits}), 8)
        self.assertEqual(sum(w['band'] == 'V' for w in wits), 4)
        self.assertEqual(sum(w['band'] == 'g' for w in wits), 4)

    def test_resolve_receipt_prefers_http200_retry(self):
        import tempfile, json
        with tempfile.TemporaryDirectory() as td:
            d = pathlib.Path(td)
            (d / 'F_1_gaia_g.response').write_text('503 error')
            (d / 'F_1_gaia_g.json').write_text(json.dumps({'http': 503, 'error': 'HTTP Error 503'}))
            (d / 'F_1_gaia_g_r1.response').write_text('source_id,transit_id\n1,2\n')
            (d / 'F_1_gaia_g_r1.json').write_text(json.dumps({'http': 200, 'error': None}))
            chosen = R31.resolve_receipt_path(d, 'F_1_gaia_g')
            self.assertEqual(chosen.name, 'F_1_gaia_g_r1.response')


if __name__ == '__main__':
    unittest.main(verbosity=2)
