"""Unit tests for Phase 34 reconciliation, cohort lock, parity, blinding, and decision logic."""

from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / '02_code'))

import phase19_ephem as E19
import phase30_detector as D30
import phase32_real_search as R32
import phase34_analyze as A34
import phase34_prepare as P34
import phase34_score as S34
from prepare import DAY_NS


class TestPhase34LocksAndReconciliation(unittest.TestCase):
    def test_cohort_sha256_and_job_counts(self):
        cohort, jobs, batches = P34.verify_cohort_and_locks(ROOT / '03_validation/phase34')
        self.assertEqual(len(cohort), 100)
        self.assertEqual(len(batches), 29)
        self.assertEqual(cohort.groupby('field').size().unique().tolist(), [5])
        self.assertEqual(len(jobs), 2066)
        self.assertEqual(len(jobs) * 9, 18594)
        self.assertTrue((cohort['n_distinct_w120'] >= 1).all())

    def test_reconciliation_exact_counts(self):
        rec = json.loads((ROOT / '03_validation/phase34/reconciliation.json').read_text())
        self.assertEqual(rec['expansion_29_batches']['windows_jobs'], 46010)
        self.assertEqual(rec['commissioning']['window_jobs'], 1456)
        self.assertEqual(rec['phase33_combined']['window_jobs'], 47466)
        self.assertEqual(rec['phase33_combined']['window_evaluated'], 47462)
        self.assertEqual(rec['phase33_combined']['window_errors'], 4)
        self.assertEqual(rec['next_steps_discrepancy']['next_steps_line_11_window_jobs'], 48922)
        self.assertEqual(rec['next_steps_discrepancy']['difference_jobs'], 1456)
        self.assertEqual(rec['phase33_combined']['enrolled'], 2900)
        self.assertEqual(rec['phase33_combined']['complete_searched_stars'], 2548)
        self.assertEqual(rec['phase33_combined']['sealed_stars'], 348)
        self.assertEqual(rec['phase33_combined']['incomplete_qualified_stars'], 4)
        self.assertEqual(rec['prior_baselines']['combined_mixed_survey_complete'], 2760)
        self.assertEqual(rec['prior_baselines']['combined_gaia_ztf_complete'], 2645)
        self.assertEqual(rec['expansion_2469_distinct_windows']['total'], 22544)
        self.assertEqual(rec['expansion_2469_distinct_windows']['tE_120'], 21859)
        self.assertEqual(rec['expansion_2469_distinct_windows']['tE_60'], 685)
        self.assertEqual(rec['expansion_2469_distinct_windows']['tE_30'], 0)

    def test_no_commissioning_overlap(self):
        import zipfile
        import csv
        cohort = pd.read_csv(ROOT / '03_validation/phase34/cohort_100.csv', dtype={'gaia_source_id': str})
        cc = json.loads((ROOT / '03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json').read_text())
        with zipfile.ZipFile(ROOT / cc['archive_path']) as zf:
            comm_ids = {r['gaia_source_id'] for r in csv.DictReader(ln.decode() for ln in zf.open('cohort_lock.csv'))}
        self.assertEqual(len(set(cohort['gaia_source_id']) & comm_ids), 0)


class TestPhase34ParityAndSynthesis(unittest.TestCase):
    def test_ztf_preprocessing_matches_production_load_ztf_real_band(self):
        rng = np.random.default_rng(42)
        mjd = np.round(np.sort(58200.0 + rng.uniform(0.0, 900.0, 120)), 8)
        # Inject duplicate-day pair to test 0.5-day inverse-variance binning
        mjd[10] = np.round(mjd[9] + 0.05, 8)
        mag = np.round(14.5 + rng.normal(0.0, 0.02, 120), 6)
        mag_err = np.round(rng.uniform(0.01, 0.04, 120), 6)
        ra, dec = 280.0, 20.0
        with tempfile.TemporaryDirectory() as td:
            td_p = pathlib.Path(td)
            lines = ['oid,mjd,mag,magerr,catflags,filtercode']
            for i in range(len(mjd)):
                lines.append(f'123,{mjd[i]:.8f},{mag[i]:.6f},{mag_err[i]:.6f},0,zg')
            (td_p / 'G041p14_999_ztf.response').write_text('\n'.join(lines) + '\n')

            for t0_ref, te_ref in [(None, None), (3200, 120)]:
                od_prod, info_prod = R32.load_ztf_real_band(td_p, 'G041p14', '999', '123', 'zg', ra, dec, t0_ref=t0_ref, tE_ref=te_ref)
                mag_med = float(np.median(mag))
                f_raw = 10.0 ** (-0.4 * (mag - mag_med))
                fe_raw = f_raw * E19.LN10_OVER_2P5 * mag_err
                od_syn, info_syn = P34.preprocess_ztf_from_raw_flux(mjd, f_raw, fe_raw, ra, dec, t0_ref=t0_ref, tE_ref=te_ref)
                pd.testing.assert_frame_equal(od_prod, od_syn, rtol=1e-12, atol=1e-12)
                self.assertAlmostEqual(info_prod['mad_scale'], info_syn['mad_scale'], places=12)

    def test_gaia_timing_v5_matches_load_gaia_real_v5(self):
        rng = np.random.default_rng(7)
        n = 30
        ra, dec, gmag = 282.0, 22.0, 14.5
        t_base = np.linspace(1800.0, 3550.0, n)
        aa_rows = []
        pp_rows = []
        for i in range(n):
            tid = str(100000 + i)
            t_ns = [int((t_base[i] + j * 1e-5) * DAY_NS) for j in range(10)]
            phi = [float(30.0 + (i * 37.0) % 180.0 + j * 0.001) for j in range(10)]
            w = [float(rng.normal(0.0, 0.2)) for _ in range(10)]
            sig = [0.25] * 10
            # Make transit 5 have 0x210 bad flags -> dropped by v5; transit 6 have 8192 -> kept!
            if i == 5:
                cf = [0, 528, 512, 512, 512, 512, 512, 512, 512, 512]
            elif i == 6:
                cf = [0, 8192, 0, 0, 0, 0, 0, 0, 0, 0]
            else:
                cf = [0] * 10
            agis = ['false'] * 10
            def fmt(xs): return '(' + ','.join(str(x) for x in xs) + ')'
            aa_rows.append({
                'source_id': '999', 'transit_id': tid, 'obs_time_tcb': fmt(t_ns),
                'obs_time_bary_corr': 100.0, 'scan_pos_angle': fmt(phi),
                'centroid_pos_al': fmt(w), 'centroid_pos_error_al': fmt(sig),
                'ccd_proc_flags': fmt(cf), 'used_by_agis_al': fmt(agis),
                'transit_proc_flags': 16, 'multipeak': False, 'blended': False,
                'parallax_factor_al': 0.3, 'parallax_factor_ac': -0.2,
                'agis_source_excess_noise': 0.1,
            })
            f0 = 10.0 ** (-0.4 * (gmag - P34.G_ZP_APPROX))
            pp_rows.append({
                'source_id': '999', 'transit_id': tid,
                'g_obs_time': t_base[i] + 100.0 / DAY_NS + 1e-4,
                'g_flux': f0, 'g_flux_error': 0.01 * f0, 'g_n_obs': 9,
            })
        with tempfile.TemporaryDirectory() as td:
            aa_p = pathlib.Path(td) / 'aa.csv'
            pp_p = pathlib.Path(td) / 'pp.csv'
            pd.DataFrame(aa_rows).to_csv(aa_p, index=False)
            pd.DataFrame(pp_rows).to_csv(pp_p, index=False)
            ga_prod, gp_prod, _, _, _, _ = D30.load_gaia_real_v5(
                pd.read_csv(aa_p, dtype={'source_id': str, 'transit_id': str}),
                pd.read_csv(pp_p, dtype={'source_id': str, 'transit_id': str}),
                ra, dec,
            )
            ga_syn, gp_syn, e_ag, st = P34.load_gaia_timing_v5(aa_p, pp_p, ra, dec, gmag)
            self.assertNotIn('100005', set(ga_syn['transit_id']))
            self.assertIn('100006', set(ga_syn['transit_id']))
            self.assertEqual(len(ga_syn), len(ga_prod))
            np.testing.assert_allclose(ga_syn['t'].to_numpy(), ga_prod['t'].to_numpy(), rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(ga_syn['sin'].to_numpy(), ga_prod['sin'].to_numpy(), rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(ga_syn['p_e'].to_numpy(), ga_prod['p_e'].to_numpy(), rtol=1e-12, atol=1e-12)
            self.assertAlmostEqual(e_ag, 0.1, places=12)

    def test_paired_noise_geometry_and_physical_dim_wing(self):
        n_ga = 25
        ta = np.linspace(1800.0, 3550.0, n_ga)
        pe, pn = E19.earth_parallax_en(ta, 280.0, 20.0, observer_au_scale=1.01)
        ga = pd.DataFrame({
            'transit_id': [str(i) for i in range(n_ga)], 't': ta, 'sigma': np.full(n_ga, 0.2),
            'sin': np.sin(np.linspace(0, 5, n_ga)), 'cos': np.cos(np.linspace(0, 5, n_ga)),
            'parallax_factor_al': np.full(n_ga, 0.3), 'parallax_factor_ac': np.full(n_ga, 0.2),
            'p_e': pe, 'p_n': pn,
        })
        gp = pd.DataFrame({
            'transit_id': [str(i) for i in range(n_ga)], 'g_obs_time': ta,
            'g_flux_error': np.full(n_ga, 0.01), 'p_e': pe, 'p_n': pn,
        })
        mjd_z = np.linspace(58200.0, 59500.0, 80)
        pe_z, pn_z = E19.earth_parallax_en(mjd_z - 55197.0, 280.0, 20.0, observer_au_scale=1.0)
        ztf_raw = {'zg': (mjd_z, np.full(80, 0.015), pe_z, pn_z), 'zr': (mjd_z + 0.2, np.full(80, 0.012), pe_z, pn_z)}
        params, noise = P34.draw_star_spec('12345', [3200, 3300], n_ga, n_ga, {'zg': 80, 'zr': 80}, {'zg': 80, 'zr': 80})

        rows = {tk: P34.trial_truth_row('G041p14', '12345', P34.make_opaque_trial_id('12345', tk), params, tk) for tk in P34.TRIAL_KINDS}
        # Shared geometry across bright trials and late controls
        for tk in ('bright_ref_120', 'bright_late_30', 'bright_late_60', 'bright_late_120', 'bright_early_120', 'point_late_120', 'compound_late_120'):
            self.assertEqual(rows[tk]['true_u0'], rows['bright_late_120']['true_u0'])
            self.assertEqual(rows[tk]['true_phi'], rows['bright_late_120']['true_phi'])
            self.assertEqual(rows[tk]['true_piE'], rows['bright_late_120']['true_piE'])
            self.assertEqual(rows[tk]['sign'], rows['bright_late_120']['sign'])
            self.assertEqual(rows[tk]['true_thetaE'], 4.0)
        self.assertTrue(1.15 <= rows['dim_wing_late_120']['true_u0'] <= 1.85)
        self.assertTrue(3050.0 <= params['t0_late'] <= 3500.0)
        self.assertTrue(1900.0 <= params['t0_early'] < 3050.0)
        self.assertEqual(len({r['opaque_trial_id'] for r in rows.values()}), 9)

        # Far from peak, bright_late_120 and pure_null share identical underlying noise realization
        s_null = P34.synthesize_coherent_trial(ga, gp, 0.1, ztf_raw, noise, rows['pure_null'])
        s_b120 = P34.synthesize_coherent_trial(ga, gp, 0.1, ztf_raw, noise, rows['bright_late_120'])
        s_b30 = P34.synthesize_coherent_trial(ga, gp, 0.1, ztf_raw, noise, rows['bright_late_30'])
        s_dim = P34.synthesize_coherent_trial(ga, gp, 0.1, ztf_raw, noise, rows['dim_wing_late_120'])
        # Early baseline epoch (t=1800 vs late peak >= 3050) agrees closely between 30d and null
        self.assertAlmostEqual(s_b30['gp_f'][0], s_null['gp_f'][0], delta=1e-4)
        # Physical dimming wing has minimum below null at peak region (not sign-flipped brightening!)
        self.assertLess(np.min(s_dim['ztf_binned']['zg'][1] - s_null['ztf_binned']['zg'][1]), 0.0)
        self.assertGreater(np.max(s_b120['ztf_binned']['zg'][1] - s_null['ztf_binned']['zg'][1]), 0.0)

    def test_blind_npz_loads_with_allow_pickle_false_and_builds_joint_data(self):
        n_ga = 25
        ta = np.linspace(1800.0, 3550.0, n_ga)
        pe, pn = E19.earth_parallax_en(ta, 280.0, 20.0, observer_au_scale=1.01)
        ga = pd.DataFrame({
            'transit_id': [str(100000 + i) for i in range(n_ga)], 't': ta, 'sigma': np.full(n_ga, 0.2),
            'sin': np.sin(np.linspace(0, 5, n_ga)), 'cos': np.cos(np.linspace(0, 5, n_ga)),
            'parallax_factor_al': np.full(n_ga, 0.3), 'parallax_factor_ac': np.full(n_ga, 0.2),
            'p_e': pe, 'p_n': pn,
        })
        gp = pd.DataFrame({
            'transit_id': [str(100000 + i) for i in range(n_ga)], 'g_obs_time': ta,
            'g_flux_error': np.full(n_ga, 0.01), 'p_e': pe, 'p_n': pn,
        })
        mjd_z = np.linspace(58200.0, 59500.0, 80)
        pe_z, pn_z = E19.earth_parallax_en(mjd_z - 55197.0, 280.0, 20.0, observer_au_scale=1.0)
        ztf_raw = {'zg': (mjd_z, np.full(80, 0.015), pe_z, pn_z)}
        params, noise = P34.draw_star_spec('999', [3200], n_ga, n_ga, {'zg': 80}, {'zg': 80})
        oid = P34.make_opaque_trial_id('999', 'pure_null')
        trow = P34.trial_truth_row('G041p14', '999', oid, params, 'pure_null')
        syn = P34.synthesize_coherent_trial(ga, gp, 0.1, ztf_raw, noise, trow)
        with tempfile.TemporaryDirectory() as td:
            bd = pathlib.Path(td)
            (bd / 'stars').mkdir()
            (bd / 'arrays').mkdir()
            ga_tid_arr = np.asarray([str(x) for x in ga['transit_id']], dtype=str)
            self.assertEqual(ga_tid_arr.dtype.kind, 'U')
            np.savez_compressed(
                bd / 'stars' / '999.npz',
                ta=ga['t'].to_numpy(float), ga_t_native=ga['t'].to_numpy(float), ga_sigma=ga['sigma'].to_numpy(float),
                ga_sin=ga['sin'].to_numpy(float), ga_cos=ga['cos'].to_numpy(float),
                ga_pf_al=ga['parallax_factor_al'].to_numpy(float), ga_pf_ac=ga['parallax_factor_ac'].to_numpy(float),
                ga_pe=ga['p_e'].to_numpy(float), ga_pn=ga['p_n'].to_numpy(float),
                ga_tid=ga_tid_arr, e_agis=np.asarray([0.1], dtype=float),
                gp_t=gp['g_obs_time'].to_numpy(float), gp_fe=gp['g_flux_error'].to_numpy(float),
                gp_pe=gp['p_e'].to_numpy(float), gp_pn=gp['p_n'].to_numpy(float),
            )
            mjd_b, f_b, fe_b = syn['ztf_binned']['zg']
            np.savez_compressed(
                bd / 'arrays' / f'{oid}.npz',
                wa=syn['wa'], gp_f=syn['gp_f'],
                ztf_zg_mjd=mjd_b, ztf_zg_f=f_b, ztf_zg_fe=fe_b,
            )
            cfg = json.loads(P34.P22_CFG.read_text())
            for mode, t0c, te in [('FULL_BAND_CURVE', '', ''), ('WINDOW_3TE', '3200', '120')]:
                job = {
                    'gaia_source_id': '999', 'opaque_trial_id': oid, 'field': 'G041p14',
                    'ztf_oid': '1', 'band': 'zg', 'mode': mode, 't0_tcb': t0c, 'tE_days': te,
                    'f_frac_16as': 0.95, 'gaia_ra': 280.0, 'gaia_dec': 20.0,
                    'gaia_ruwe': 1.0, 'gaia_aen_mas': 0.0, 'nss_multiplicity_flag': False,
                }
                jd, info = S34.build_joint_data_from_blind(bd, job)
                self.assertEqual(len(jd.ta), n_ga)
                self.assertGreaterEqual(info['n_ground_used'], 20)
                if mode == 'FULL_BAND_CURVE':
                    res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=bd / 'fit.npz')
                    self.assertEqual(res['status'], 'evaluated', msg=str(res))
                    self.assertTrue((bd / 'fit.npz').is_file())


class TestPhase34BlindingAndDecisions(unittest.TestCase):
    def _build_mock_eval_tree(self, td: pathlib.Path, bright_late_pattern, control_flag=False, incomplete=False, unmatched=False):
        fw = json.loads((ROOT / '03_validation/phase34/field_weights.json').read_text())
        fields = sorted(fw['fields'].keys())
        blind_dir = td / 'blind_inputs'
        truth_dir = td / 'truth'
        out_dir = td / 'out'
        blind_dir.mkdir()
        truth_dir.mkdir()
        out_dir.mkdir()

        jobs_rows = []
        truth_rows = []
        score_rows = []
        for fi, f in enumerate(fields):
            for si in range(5):
                sid = f'{fi:02d}{si:02d}000'
                star_idx = fi * 5 + si
                for tk in P34.TRIAL_KINDS:
                    oid = P34.make_opaque_trial_id(sid, tk)
                    truth_rows.append({
                        'opaque_trial_id': oid, 'field': f, 'gaia_source_id': sid, 'trial_kind': tk,
                        'anchor_window_t0': 3200, 'fs_ground': 1.0, 'true_t0': 3200.0,
                        'true_tE': 30.0 if tk.endswith('_30') else (60.0 if tk.endswith('_60') else 120.0),
                        'true_u0': 0.2, 'true_phi': 0.5, 'true_piE': 0.1, 'true_thetaE': 4.0, 'sign': 1.0,
                    })
                    for mode in ('FULL_BAND_CURVE', 'WINDOW_3TE'):
                        jk = f'{oid}_{f}_{sid}_1_zg_{mode}'
                        jobs_rows.append({
                            'job_key': jk, 'base_job_key': f'{f}_{sid}_1_zg_{mode}',
                            'opaque_trial_id': oid, 'field': f, 'gaia_source_id': sid,
                            'ztf_oid': '1', 'band': 'zg', 'mode': mode,
                            't0_tcb': '' if mode == 'FULL_BAND_CURVE' else '3200',
                            'tE_days': '' if mode == 'FULL_BAND_CURVE' else '120',
                        })
                        if incomplete and star_idx == 0 and tk == 'bright_late_120' and mode == 'WINDOW_3TE':
                            continue
                        cand = False
                        fit_t0 = 3200.0
                        if tk == 'bright_late_120' and bright_late_pattern(star_idx):
                            cand = (mode == 'FULL_BAND_CURVE')
                        elif tk == 'bright_ref_120':
                            cand = True
                        elif tk == 'bright_late_60' and unmatched and star_idx == 1 and mode == 'FULL_BAND_CURVE':
                            cand = True
                            fit_t0 = 3400.0  # |3400-3200|=200 > 0.5*60=30 -> unmatched!
                        elif tk == 'compound_late_120' and control_flag and star_idx == 2 and mode == 'WINDOW_3TE':
                            cand = True
                        score_rows.append({
                            'job_key': jk, 'base_job_key': f'{f}_{sid}_1_zg_{mode}',
                            'opaque_trial_id': oid, 'field': f, 'gaia_source_id': sid,
                            'ztf_oid': '1', 'band': 'zg', 'mode': mode,
                            'status': 'evaluated', 'candidate': cand,
                            'ellis_t0': fit_t0, 'reject_stage': 'PASS_ALL_GATES' if cand else 'failed_joint_epoch_evidence',
                        })

        pd.DataFrame(jobs_rows).to_csv(blind_dir / 'blind_jobs.csv', index=False)
        (blind_dir / 'BLIND_INPUT_LOCK.sha256').write_text(f"{P34.sha256_file(blind_dir / 'blind_jobs.csv')}  blind_jobs.csv\n")
        b_sha = P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')

        pd.DataFrame(truth_rows).to_csv(truth_dir / 'truth_hidden.csv', index=False)
        (truth_dir / 'truth_manifest.json').write_text(json.dumps({'blind_input_lock_sha256': b_sha}) + '\n')
        (truth_dir / 'TRUTH_LOCK.sha256').write_text(
            ''.join(f"{P34.sha256_file(truth_dir / n)}  {n}\n" for n in ('truth_hidden.csv', 'truth_manifest.json'))
        )

        # Write fake shard output and lock before truth join
        shard = td / 'shard_0'
        (shard / 'records').mkdir(parents=True)
        (shard / 'SHARD_INPUT_LOCK.json').write_text(json.dumps({'blind_input_lock_sha256': b_sha}) + '\n')
        for r in score_rows:
            (shard / 'records' / f"{r['job_key']}.json").write_text(json.dumps(r) + '\n')
        A34.lock_blind_outputs(blind_dir, shard, out_dir)
        return blind_dir, truth_dir, out_dir

    def test_scorer_refuses_truth_in_blind_dir(self):
        with tempfile.TemporaryDirectory() as td:
            bd = pathlib.Path(td)
            (bd / 'truth_hidden.csv').write_text('x\n')
            with self.assertRaises(RuntimeError):
                S34.assert_blind_directory(bd)

    def test_decision_hierarchy_expansion_supported(self):
        with tempfile.TemporaryDirectory() as td:
            bd, tr, od = self._build_mock_eval_tree(pathlib.Path(td), bright_late_pattern=lambda i: i % 2 == 0)
            s = A34.evaluate_with_truth(bd, tr, od, n_boot=500)
            self.assertEqual(s['decision'], 'EXPANSION_SUPPORTED_FOR_120D_BENCHMARK')
            self.assertTrue(s['expansion_supported'])
            self.assertTrue((od / 'paired_recovery.svg').is_file())
            self.assertTrue((od / 'paired_recovery.png').is_file())
            row_n = [r for r in s['rows'] if r['trial_kind'] == 'pure_null'][0]
            self.assertAlmostEqual(row_n['zero_flag_exact_95_iid_ub'], 1.0 - 0.05 ** (1.0 / 100.0), places=10)

    def test_decision_false_flag_overrides_coverage(self):
        with tempfile.TemporaryDirectory() as td:
            bd, tr, od = self._build_mock_eval_tree(pathlib.Path(td), bright_late_pattern=lambda i: True, control_flag=True)
            s = A34.evaluate_with_truth(bd, tr, od, n_boot=200)
            self.assertEqual(s['decision'], 'FALSE_FLAG')
            self.assertFalse(s['expansion_supported'])
            self.assertEqual(s['control_false_flag_jobs'], 1)

    def test_decision_incomplete_overrides_all_and_unmatched_separated(self):
        with tempfile.TemporaryDirectory() as td:
            bd, tr, od = self._build_mock_eval_tree(
                pathlib.Path(td), bright_late_pattern=lambda i: True, incomplete=True, unmatched=True,
            )
            s = A34.evaluate_with_truth(bd, tr, od, n_boot=200)
            self.assertEqual(s['decision'], 'INCOMPLETE_OR_INVALID')
            row_60 = [r for r in s['rows'] if r['trial_kind'] == 'bright_late_60'][0]
            self.assertEqual(row_60['matched_recovered'], 0)
            self.assertEqual(row_60['unmatched_flag_trials'], 1)

    def test_degenerate_ci_does_not_justify_expansion(self):
        with tempfile.TemporaryDirectory() as td:
            bd, tr, od = self._build_mock_eval_tree(pathlib.Path(td), bright_late_pattern=lambda i: True)
            s = A34.evaluate_with_truth(bd, tr, od, n_boot=200)
            self.assertEqual(s['decision'], 'INCONCLUSIVE_DEGENERATE_CI')
            self.assertFalse(s['expansion_supported'])


if __name__ == '__main__':
    unittest.main()
