"""Deterministic unit tests for Phase 29 protocol invariants, signal sealing, crowding math, and Ellis physics."""
import csv, hashlib, json, math, pathlib, sys, tempfile, unittest
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))
import lens
import phase25_cadence as c
import phase29_stage_a as A29
import phase29_stage_b as B29


class Phase29Tests(unittest.TestCase):
    def test_window_grid_1050_and_structure(self):
        self.assertEqual(len(A29.WINDOWS_14), 14)
        self.assertEqual(len(set(A29.WINDOWS_14)), 14)
        counts = {te: sum(1 for _, t in A29.WINDOWS_14 if t == te) for te in (30, 60, 120)}
        self.assertEqual(counts, {30: 3, 60: 5, 120: 6})
        self.assertEqual(75 * len(A29.WINDOWS_14), 1050)
        # All centers lie inside Gaia DR4 peak 2017-2019 (tcb 2680..3440)
        self.assertTrue(all(2680 <= t0 <= 3440 for t0, _ in A29.WINDOWS_14))

    def test_asassn_signal_sealing_allowlist(self):
        for forbidden in ('mag', 'flux', 'limit'):
            self.assertNotIn(forbidden, B29.ASASSN_INFO_COLS)
        sample_csv = (
            "# format: SP3-CSV 1\n"
            "# release: 85548276addd484b\n"
            "bjd,mag,mag_err,limit,flux,flux_err,quality,detected,camera,image_num,curve,field,band,aperture\n"
            "2457957.5,15.1234,0.035,17.5,2.999,0.095,0,true,bA,123,0,f1,V,1.5\n"
            "2457958.5,14.9999,0.040,17.5,3.333,0.120,1,true,bA,124,0,f1,V,1.5\n"
            "2457959.5,99.999,99.999,17.2,0.01,0.150,0,false,bA,125,0,f1,V,1.5\n"
        ).encode('utf-8')
        rows, comments, st = B29.parse_asassn_info_only(sample_csv)
        self.assertEqual(st, 'OK')
        self.assertEqual(len(comments), 2)
        self.assertEqual(len(rows), 3)
        for r in rows:
            self.assertNotIn('mag', r)
            self.assertNotIn('flux', r)
            self.assertNotIn('limit', r)
        clean, n_det, n_masked = B29.clean_asassn_epochs(rows)
        self.assertEqual(n_det, 2)
        self.assertEqual(n_masked, 1)  # quality=1 triggers BAD_PIXEL_APERTURE in 0x617
        self.assertEqual(len(clean), 1)
        self.assertAlmostEqual(clean[0]['mjd'], 57957.0, places=6)

    def test_crowding_flux_fraction_math(self):
        star = dict(gaia_source_id='1', gaia_ra='272.0', gaia_dec='-24.0', gaia_g_mag='15.0')
        # Equal-brightness neighbor at 10" -> f_frac_8as=1.0, f_frac_16as=0.5, f_frac_24as=0.5
        nbs = [
            dict(source_id='1', ra='272.0', dec='-24.0', phot_g_mean_mag='15.0'),
            dict(source_id='2', ra='272.0', dec=str(-24.0 + 10.0 / 3600.0), phot_g_mean_mag='15.0'),
            dict(source_id='3', ra='272.0', dec=str(-24.0 + 20.0 / 3600.0), phot_g_mean_mag='17.5'),
        ]
        st = A29.compute_crowding(star, nbs)
        self.assertEqual(st['n_nbr_8as'], 0)
        self.assertAlmostEqual(st['f_frac_8as'], 1.0, places=6)
        self.assertEqual(st['n_nbr_16as'], 1)
        self.assertAlmostEqual(st['f_frac_16as'], 0.5, places=6)
        self.assertEqual(st['n_nbr_24as'], 2)
        self.assertAlmostEqual(st['f_frac_24as'], 1.0 / 2.1, places=6)

    def test_physical_ellis_dimming_vs_p28_mirror(self):
        chk = lens.checks()
        self.assertGreater(chk['dimming_percent'], 4.0)
        self.assertLess(chk['dimming_percent'], 4.5)
        m_small, _ = lens.ellis(np.array([0.2]))
        m_wing, _ = lens.ellis(np.array([chk['u_at_minimum']]))
        self.assertGreater(float(m_small[0]), 2.0)  # Brightening-dominated core
        self.assertLess(float(m_wing[0]), 0.96)     # Physical ~4.2% dimming wing
        # Mirrored dip used in P28 drops unphysically below physical min
        mirr_small = max(1.0 - (float(m_small[0]) - 1.0), 0.15)
        self.assertEqual(mirr_small, 0.15)

    def test_single_band_window_rule_unchanged(self):
        mid = 55197 + 2760
        before = [mid - 30 + i for i in range(3)]
        after = [mid + 10 + i for i in range(9)]
        outside = [mid - 200 + i for i in range(10)]
        self.assertTrue(c.independent_window(before + after + outside, 2760, 120)['independent_rich'])
        self.assertFalse(c.independent_window(before + after[:8] + outside, 2760, 120)['independent_rich'])

    def test_earth_parallax_matches_gaia_dr4_al(self):
        # Regression test: earth_parallax_en expects Gaia TCB days directly (do NOT add JD_GAIA_EPOCH).
        import io, zipfile
        import pandas as pd
        import phase19_ephem as E19
        import phase29_sim_gate as S29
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
        self.assertLess(rms, 0.03)  # Exact epoch match within ~0.03; double-epoch bug gives >> 0.5


if __name__ == '__main__':
    unittest.main(verbosity=2)
