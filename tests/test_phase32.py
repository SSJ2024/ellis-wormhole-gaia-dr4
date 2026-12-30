"""Deterministic unit tests for Phase 32 helpers, ZTF signal sealing, primary-oid selection,
Stage A/B invariants, and required Gaia DR4 parallax / Detector v5 / retry-receipt invariants.
"""

from __future__ import annotations

import json
import pathlib
import sys
import tempfile
import unittest
import zipfile

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))
import phase19_ephem as E19
import phase29_sim_gate as S29
import phase30_detector as D30
import phase32_common as C32
import phase32_sim_gate as S32
import phase32_stage_a as A32
import phase32_stage_b as B32


class Phase32Tests(unittest.TestCase):
    def test_resolve_receipt_prefers_http200_retry(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            d = pathlib.Path(td)
            (d / 'F_1_gaia_g.response').write_text('503 error')
            (d / 'F_1_gaia_g.json').write_text(json.dumps({'http': 503, 'error': 'HTTP Error 503'}))
            (d / 'F_1_gaia_g_r1.response').write_text('source_id,transit_id\n1,2\n')
            (d / 'F_1_gaia_g_r1.json').write_text(json.dumps({'http': 200, 'error': None}))
            chosen = C32.resolve_receipt_path(d, 'F_1_gaia_g')
            self.assertEqual(chosen.name, 'F_1_gaia_g_r1.response')

    def test_stage_a_parent_cols_include_ruwe_and_nss(self) -> None:
        self.assertIn('ruwe', A32.PARENT_COLS)
        self.assertIn('astrometric_excess_noise', A32.PARENT_COLS)
        self.assertIn('nss_number_of_pairs', A32.NSS_COLS)
        for field, (_, dec, _, b0) in A32.FIELDS.items():
            self.assertAlmostEqual(abs(b0), 14.0, places=3, msg=field)
            self.assertGreater(dec, -10.0, msg=field)

    def test_stage_b_signal_sealing_allowlists(self) -> None:
        for bad in ('mag', 'flux', 'limit', 'centroid_pos_al', 'g_flux', 'g_flux_mag'):
            self.assertNotIn(bad, B32.SAFE_ZTF_COLS)
            self.assertNotIn(bad, B32.AA_SAFE)
            self.assertNotIn(bad, B32.PP_SAFE)
        self.assertNotIn('centroid_pos_al', S32.AA_SAFE)
        self.assertNotIn('g_flux', S32.PP_SAFE)

    def test_select_primary_ztf_oids_never_mixes_fields(self) -> None:
        ra0, dec0 = 280.0, 15.0
        rows = [
            # Primary oid 100: 3 clean epochs right on target
            {'oid': '100', 'filtercode': 'zr', 'catflags': '0', 'mjd': '58300.1', 'magerr': '0.02', 'ra': str(ra0), 'dec': str(dec0), 'limitmag': '20.5'},
            {'oid': '100', 'filtercode': 'zr', 'catflags': '0', 'mjd': '58301.1', 'magerr': '0.02', 'ra': str(ra0), 'dec': str(dec0), 'limitmag': '20.5'},
            {'oid': '100', 'filtercode': 'zr', 'catflags': '0', 'mjd': '58302.1', 'magerr': '0.02', 'ra': str(ra0), 'dec': str(dec0), 'limitmag': '20.5'},
            # Secondary overlapping-field oid 200: 1 clean epoch on target (must NOT be mixed with oid 100)
            {'oid': '200', 'filtercode': 'zr', 'catflags': '0', 'mjd': '58303.1', 'magerr': '0.03', 'ra': str(ra0), 'dec': str(dec0), 'limitmag': '20.4'},
            # Offset neighbor oid 300: 1.6" away (> 1.0" median match limit, must be rejected even if richer)
            {'oid': '300', 'filtercode': 'zg', 'catflags': '0', 'mjd': '58300.1', 'magerr': '0.02', 'ra': str(ra0), 'dec': str(dec0 + 1.6 / 3600.0), 'limitmag': '20.5'},
            # Bad catflags epoch on oid 100 (must be dropped)
            {'oid': '100', 'filtercode': 'zr', 'catflags': '32768', 'mjd': '58304.1', 'magerr': '0.02', 'ra': str(ra0), 'dec': str(dec0), 'limitmag': '20.5'},
        ]
        sel, clean = B32.select_primary_ztf_oids(rows, ra0, dec0)
        self.assertEqual(set(sel.keys()), {'zr'})
        self.assertEqual(sel['zr']['oid'], '100')
        self.assertEqual(sel['zr']['n_clean_epochs'], 3)
        self.assertEqual(sel['zr']['n_oids_matched_1as'], 2)
        self.assertEqual(len(clean), 3)

    def test_multiradius_crowding_metrics(self) -> None:
        star = {'gaia_source_id': '1', 'gaia_ra': 10.0, 'gaia_dec': 0.0, 'gaia_g_mag': 14.0}
        nbs = [
            {'source_id': '1', 'ra': 10.0, 'dec': 0.0, 'phot_g_mean_mag': 14.0},
            {'source_id': '2', 'ra': 10.0 + 10.0 / 3600.0, 'dec': 0.0, 'phot_g_mean_mag': 14.0},
        ]
        st = C32.compute_crowding_multiradius(star, nbs)
        self.assertEqual(st['n_nbr_2as'], 0)
        self.assertEqual(st['n_nbr_4as'], 0)
        self.assertEqual(st['n_nbr_8as'], 0)
        self.assertEqual(st['n_nbr_16as'], 1)
        self.assertAlmostEqual(float(st['f_frac_4as']), 1.0, places=6)
        self.assertAlmostEqual(float(st['f_frac_16as']), 0.5, places=6)

    def test_exact_onesided_95_ub_values(self) -> None:
        self.assertAlmostEqual(C32.exact_one_sided_95_ub(115), 0.02571, places=4)
        self.assertAlmostEqual(C32.exact_one_sided_95_ub(2995), 0.00100, places=4)
        self.assertLess(C32.exact_one_sided_95_ub(250), C32.exact_one_sided_95_ub(115))

    def test_v5_eliminates_transit_117411436704600158_without_agis_cut(self) -> None:
        raw_zip = pathlib.Path('archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip')
        with zipfile.ZipFile(raw_zip) as zf:
            with zf.open('raw_gaia/b310_4065901468740408448_gaia_al.response') as f:
                aa = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
            with zf.open('raw_gaia/b310_4065901468740408448_gaia_g.response') as f:
                pp = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
        ga, gp, _, _, _, _ = D30.load_gaia_real_v5(aa, pp, 272.1703269, -24.0837616)
        self.assertNotIn('117411436704600158', set(ga['transit_id'].astype(str)))
        self.assertNotIn('117411436704600158', set(gp['transit_id'].astype(str)))
        self.assertIn('17608773159674762', set(ga['transit_id'].astype(str)))

    def test_earth_parallax_matches_gaia_dr4_al(self) -> None:
        raw_zip = pathlib.Path('archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip')
        with (
            zipfile.ZipFile(raw_zip) as zf,
            zf.open('raw_gaia/b310_4065901468740408448_gaia_al.response') as f,
        ):
            aa = pd.read_csv(f, usecols=S29.AA_SAFE)
        t_ga = np.array([float(str(s).strip('()[]').split(',')[1]) / 86400e9 for s in aa['obs_time_tcb']])
        phi = np.deg2rad([float(str(s).strip('()[]').split(',')[1]) for s in aa['scan_pos_angle']])
        pe, pn = E19.earth_parallax_en(t_ga, 272.1703269, -24.0837616, observer_au_scale=1.01)
        pred_al = pe * np.sin(phi) + pn * np.cos(phi)
        obs_al = aa['parallax_factor_al'].to_numpy(float)
        ok = np.isfinite(pred_al) & np.isfinite(obs_al)
        rms = float(np.sqrt(np.mean((pred_al[ok] - obs_al[ok]) ** 2)))
        self.assertLess(rms, 0.03)


if __name__ == '__main__':
    unittest.main(verbosity=2)
