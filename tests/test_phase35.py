"""Unit and integration tests for Phase 35 Part A (real-background transfer challenge)."""

from __future__ import annotations

import hashlib
import io
import json
import math
import pathlib
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / '02_code'))

import dev_fit as F
import phase19_ephem as E19
import phase30_detector as D30
import phase32_common as C32
import phase32_real_search as R32
import phase34_prepare as P34
import phase35_analyze as A35
import phase35_prepare as P35
import phase35_score as S35
from prepare import DAY_NS


def _make_toy_gaia_al_csv(sid: str = '9001', n_tr: int = 30) -> bytes:
    cols = [
        'solution_id', 'source_id', 'transit_id', 'ra', 'dec',
        'obs_time_bary_corr', 'obs_time_tcb', 'centroid_pos_al',
        'centroid_pos_error_al', 'scan_pos_angle', 'ccd_proc_flags',
        'used_by_agis_al', 'transit_proc_flags', 'multipeak', 'blended',
        'parallax_factor_al', 'parallax_factor_ac', 'agis_source_excess_noise',
    ]
    rows = [','.join(cols)]
    rng = np.random.default_rng(12345)
    ts = np.linspace(2000.0, 3600.0, n_tr)
    for k, td in enumerate(ts):
        tid = str(100000 + k)
        phi_deg = float((k * 37.0) % 360.0)
        t_ns = [td * DAY_NS + j * 4.4e9 for j in range(10)]
        w_vals = [float(rng.normal(0.0, 0.2)) for _ in range(10)]
        sig_vals = [0.25 for _ in range(10)]
        phi_vals = [phi_deg for _ in range(10)]
        fl_vals = [0 for _ in range(10)]
        ag_vals = ['true' for _ in range(10)]
        def fmt(v):
            return '"(' + ','.join(str(x) for x in v) + ')"'
        rows.append(','.join([
            '1', sid, tid, '275.0', '16.0',
            '12000000000.0', fmt(t_ns), fmt(w_vals),
            fmt(sig_vals), fmt(phi_vals), fmt(fl_vals),
            fmt(ag_vals), '16', 'false', 'false',
            f'{math.sin(k * 0.4):.6f}', f'{math.cos(k * 0.4):.6f}', '0.05',
        ]))
    return ('\n'.join(rows) + '\n').encode('utf-8')


def _make_toy_gaia_g_csv(sid: str = '9001', n_tr: int = 30, f0: float = 10000.0) -> bytes:
    cols = ['source_id', 'transit_id', 'g_obs_time', 'g_flux', 'g_flux_error', 'g_n_obs']
    rows = [','.join(cols)]
    rng = np.random.default_rng(54321)
    ts = np.linspace(2000.0, 3600.0, n_tr)
    for k, td in enumerate(ts):
        tid = str(100000 + k)
        # Match barycentric AL time within < 90s (corr = 12s)
        gt = td + 12000000000.0 / DAY_NS
        gf = f0 + float(rng.normal(0.0, 40.0))
        rows.append(f'{sid},{tid},{gt:.10f},{gf:.6f},40.0,9')
    return ('\n'.join(rows) + '\n').encode('utf-8')


def _make_toy_ztf_csv(oid: str = '777', band: str = 'zr', n_obs: int = 80, mag0: float = 15.0) -> bytes:
    lines = [
        '# toy ZTF receipt',
        'oid,expid,hjd,mjd,mag,magerr,catflags,filtercode,ra,dec,limitmag',
    ]
    rng = np.random.default_rng(98765)
    mjds = np.linspace(58200.0, 58800.0, n_obs)
    for k, mjd in enumerate(mjds):
        mag = mag0 + float(rng.normal(0.0, 0.01))
        lines.append(f'{oid},HATS:{oid}:{k},{mjd + 2400000.5:.6f},{mjd:.6f},{mag:.6f},0.01,0,{band},275.0,16.0,')
    return ('\n'.join(lines) + '\n').encode('utf-8')


class TestPhase35CohortAndExclusions(unittest.TestCase):
    def test_cohort_lock_and_zero_overlap(self) -> None:
        p35 = ROOT / '03_validation/phase35'
        cohort, jobs, _ = P35.verify_cohort_and_locks(p35)
        self.assertEqual(len(cohort), 40)
        self.assertEqual(cohort['field'].nunique(), 20)
        self.assertTrue((cohort.groupby('field').size() == 2).all())

        # Recompute SHA-256 directly from field,gaia_source_id rows
        rows = ''.join(f'{r.field},{r.gaia_source_id}\n' for r in cohort.itertuples(index=False)).encode('ascii')
        self.assertEqual(
            hashlib.sha256(rows).hexdigest(),
            '6b058afecff5d201562bf31cc430e69194ce9f621f87ab33c15e4c9635b08323',
        )
        # Verify exact rank hashes
        for r in cohort.itertuples(index=False):
            want = hashlib.sha256(f'ellis-p35-transfer-v1:{r.field}:{r.gaia_source_id}'.encode('ascii')).hexdigest()
            self.assertEqual(r.rank_sha256, want)

        # Verify job counts
        self.assertEqual(len(jobs), 840)
        full = jobs[jobs['mode'].eq('FULL_BAND_CURVE')]
        win = jobs[jobs['mode'].eq('WINDOW_3TE')]
        self.assertEqual(len(full), 90)
        self.assertEqual(full['band'].value_counts().to_dict(), {'zr': 40, 'zg': 39, 'zi': 11})
        self.assertEqual(len(win), 750)
        self.assertEqual(len(jobs) * 3, 2520)

        # Zero overlap with Phase 34 (100) and commissioning (100)
        import zipfile
        p34 = pd.read_csv(ROOT / '03_validation/phase34/cohort_100.csv', dtype={'gaia_source_id': str})
        comm = json.loads((ROOT / '03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json').read_text())
        with zipfile.ZipFile(ROOT / comm['archive_path']) as zf:
            comm_df = pd.read_csv(zf.open('cohort_lock.csv'), dtype={'gaia_source_id': str})
        p34_ids = set(p34['gaia_source_id'])
        comm_ids = set(comm_df['gaia_source_id'])
        self.assertEqual(len(p34_ids), 100)
        self.assertEqual(len(comm_ids), 100)
        self.assertFalse(set(cohort['gaia_source_id']) & p34_ids)
        self.assertFalse(set(cohort['gaia_source_id']) & comm_ids)

        # Verify Part B exclusions summary matches 6,869
        ex = json.loads((p35 / 'part_b_exclusions_summary.json').read_text())
        self.assertEqual(ex['exact_union_excluded'], 6869)
        self.assertEqual(
            ex['p32_historical_exclusions'] + ex['p32_enrolled'] + ex['p33_commissioning_enrolled'] + ex['p33_expansion_enrolled'],
            6869,
        )


class TestPhase35InjectionsAndParity(unittest.TestCase):
    def test_zero_injection_parity_and_known_offsets(self) -> None:
        aa_raw = _make_toy_gaia_al_csv()
        pp_raw = _make_toy_gaia_g_csv()
        zt_raw = _make_toy_ztf_csv()
        ra, dec = 275.0, 16.0

        # Zero injection leaves loaded Gaia and ZTF arrays identical
        aa_z, st_al0 = P35.inject_gaia_al_csv(aa_raw, ra, dec, None)
        pp_z, st_g0 = P35.inject_gaia_g_csv(pp_raw, ra, dec, None)
        zt_z, st_z0 = P35.inject_ztf_csv(zt_raw, ra, dec, [('777', 'zr')], None)
        self.assertEqual(st_al0['n_ccds_shifted'], 0)
        self.assertEqual(st_g0['n_shifted'], 0)
        self.assertEqual(st_z0['n_shifted'], 0)

        ga0, gp0, _, e0, n0, _ = D30.load_gaia_real_v5(
            pd.read_csv(io.BytesIO(aa_raw), dtype={'source_id': str, 'transit_id': str}),
            pd.read_csv(io.BytesIO(pp_raw), dtype={'source_id': str, 'transit_id': str}),
            ra, dec,
        )
        ga1, gp1, _, e1, n1, _ = D30.load_gaia_real_v5(
            pd.read_csv(io.BytesIO(aa_z), dtype={'source_id': str, 'transit_id': str}),
            pd.read_csv(io.BytesIO(pp_z), dtype={'source_id': str, 'transit_id': str}),
            ra, dec,
        )
        self.assertEqual(e0, e1)
        self.assertEqual(n0, n1)
        np.testing.assert_allclose(ga0['w'], ga1['w'], rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(gp0['g_flux'], gp1['g_flux'], rtol=1e-12, atol=1e-12)

        with tempfile.TemporaryDirectory() as td:
            d0, d1 = pathlib.Path(td) / 'r0', pathlib.Path(td) / 'r1'
            P35._write_receipt_pair(d0 / 'F_9001_ztf.response', zt_raw)
            P35._write_receipt_pair(d1 / 'F_9001_ztf.response', zt_z)
            od0, _ = R32.load_ztf_real_band(d0, 'F', '9001', '777', 'zr', ra, dec)
            od1, _ = R32.load_ztf_real_band(d1, 'F', '9001', '777', 'zr', ra, dec)
            np.testing.assert_allclose(od0['flux'], od1['flux'], rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(od0['flux_err'], od1['flux_err'], rtol=1e-12, atol=1e-12)

        # Known constant offset checks (+2.0 mas on AF CCDs 1..9; +0.25 fractional flux excess)
        aa_off, st_al_off = P35.inject_gaia_al_csv(aa_raw, ra, dec, None, constant_offset_mas=2.0)
        self.assertEqual(st_al_off['n_ccds_shifted'], 30 * 9)
        self.assertAlmostEqual(st_al_off['max_abs_shift_mas'], 2.0, places=12)
        df0 = pd.read_csv(io.BytesIO(aa_raw), dtype={'source_id': str, 'transit_id': str})
        df1 = pd.read_csv(io.BytesIO(aa_off), dtype={'source_id': str, 'transit_id': str})
        for r0, r1 in zip(df0.itertuples(index=False), df1.itertuples(index=False)):
            _, v0 = P35._parse_gaia_tokens(r0.centroid_pos_al)
            _, v1 = P35._parse_gaia_tokens(r1.centroid_pos_al)
            # SM slot v0 stays untouched; AF slots 1..9 shift by exactly +2.0 mas
            self.assertAlmostEqual(v1[0] - v0[0], 0.0, places=12)
            for i in range(1, 10):
                self.assertAlmostEqual(v1[i] - v0[i], 2.0, places=12)

        pp_off, st_g_off = P35.inject_gaia_g_csv(pp_raw, ra, dec, None, constant_frac_excess=0.25)
        gp0_raw = pd.read_csv(io.BytesIO(pp_raw), dtype={'source_id': str, 'transit_id': str})
        gp1_raw = pd.read_csv(io.BytesIO(pp_off), dtype={'source_id': str, 'transit_id': str})
        np.testing.assert_allclose(
            gp1_raw['g_flux'].to_numpy(float) - gp0_raw['g_flux'].to_numpy(float),
            0.25 * st_g_off['f0_g'],
            rtol=1e-12, atol=1e-12,
        )

        zt_off, st_z_off = P35.inject_ztf_csv(zt_raw, ra, dec, [('777', 'zr')], None, constant_frac_excess=0.25)
        mb = st_z_off['mag_base']['777_zr']
        z0_df = pd.read_csv(io.BytesIO(zt_raw), comment='#')
        z1_df = pd.read_csv(io.BytesIO(zt_off), comment='#')
        f0 = 10.0 ** (-0.4 * (z0_df['mag'].to_numpy(float) - mb))
        f1 = 10.0 ** (-0.4 * (z1_df['mag'].to_numpy(float) - mb))
        np.testing.assert_allclose(f1 - f0, 0.25, rtol=1e-12, atol=1e-12)

    def test_physical_ellis_vs_point_injection_and_raw_csv_scoring(self) -> None:
        aa_raw = _make_toy_gaia_al_csv()
        pp_raw = _make_toy_gaia_g_csv()
        zt_raw = _make_toy_ztf_csv()
        ra, dec = 275.0, 16.0
        par = np.array([3250.0, math.log(120.0), math.log(0.20), 0.7, 0.15], dtype=float)

        aa_e, _ = P35.inject_gaia_al_csv(aa_raw, ra, dec, par, sign=1.0, thetaE=4.0, model_key='ellis')
        aa_p, _ = P35.inject_gaia_al_csv(aa_raw, ra, dec, par, sign=1.0, thetaE=4.0, model_key='point')
        pp_e, _ = P35.inject_gaia_g_csv(pp_raw, ra, dec, par, sign=1.0, model_key='ellis')
        pp_p, _ = P35.inject_gaia_g_csv(pp_raw, ra, dec, par, sign=1.0, model_key='point')
        zt_e, _ = P35.inject_ztf_csv(zt_raw, ra, dec, [('777', 'zr')], par, sign=1.0, fs_ground=1.0, model_key='ellis')
        zt_p, _ = P35.inject_ztf_csv(zt_raw, ra, dec, [('777', 'zr')], par, sign=1.0, fs_ground=1.0, model_key='point')

        # Identical timestamps/errors, distinct physical shifts for Ellis vs point
        self.assertNotEqual(aa_e, aa_p)
        self.assertNotEqual(pp_e, pp_p)
        self.assertNotEqual(zt_e, zt_p)

        # Build joint data via phase35_score.build_joint_data_raw_csv and verify positive peak excess
        with tempfile.TemporaryDirectory() as td:
            bd = pathlib.Path(td)
            tr_dir = bd / 'raw_trials' / 'T_test_e'
            P35._write_receipt_pair(tr_dir / 'raw_gaia' / 'F_9001_gaia_al.response', aa_e)
            P35._write_receipt_pair(tr_dir / 'raw_gaia' / 'F_9001_gaia_g.response', pp_e)
            P35._write_receipt_pair(tr_dir / 'raw_ztf' / 'F_9001_ztf.response', zt_e)
            job = {
                'opaque_trial_id': 'T_test_e', 'field': 'F', 'gaia_source_id': '9001',
                'ztf_oid': '777', 'band': 'zr', 'mode': 'FULL_BAND_CURVE',
                'gaia_ra': ra, 'gaia_dec': dec, 'f_frac_16as': 0.95,
                't0_tcb': '', 'tE_days': '', 'gaia_ruwe': 1.0, 'gaia_aen_mas': 0.0,
                'nss_multiplicity_flag': False,
            }
            jd, stats = S35.build_joint_data_raw_csv(bd, job)
            self.assertGreater(float(jd.streams[0].f.max()), 2.0)
            self.assertGreater(stats['n_ga_paired'], 15)
            self.assertEqual(len(jd.ta), stats['n_ga_paired'])
            cfg = json.loads(P35.P22_CFG.read_text())
            res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=cfg)
            self.assertEqual(res['status'], 'evaluated')


class TestPhase35BlindingAndDecisionRules(unittest.TestCase):
    def test_assert_blind_directory_refuses_truth(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            bd = pathlib.Path(td)
            (bd / 'truth_hidden.csv').write_text('x\n1\n')
            with self.assertRaises(RuntimeError):
                S35.assert_blind_directory(bd)

    def _run_rule_case(
        self,
        n_rec_a: int,
        n_rec_b: int,
        n_ff_c: int,
        parity_ok: bool = True,
        drop_one_job: bool = False,
    ) -> dict:
        with tempfile.TemporaryDirectory() as td:
            root = pathlib.Path(td)
            bd, td_dir, shards, out = root / 'blind', root / 'truth', root / 'shards', root / 'out'
            for d in (bd, td_dir, shards / 's0' / 'records'):
                d.mkdir(parents=True, exist_ok=True)
            b_jobs = []
            t_rows = []
            for i in range(40):
                f = f'F{i // 2:02d}'
                sid = str(100 + i)
                for tk in P35.TRIAL_KINDS:
                    oid = P35.make_opaque_trial_id(sid, tk)
                    jk = f'{oid}_{sid}_FULL_zr'
                    b_jobs.append({
                        'job_key': jk, 'base_job_key': f'{sid}_FULL_zr',
                        'opaque_trial_id': oid, 'payload_kind': 'synth_ref' if tk == 'A_synth_ellis' else 'raw_csv',
                        'field': f, 'gaia_source_id': sid, 'ztf_oid': '1', 'band': 'zr',
                        'mode': 'FULL_BAND_CURVE', 't0_tcb': '', 'tE_days': '',
                    })
                    t_rows.append({
                        'opaque_trial_id': oid, 'field': f, 'gaia_source_id': sid, 'trial_kind': tk,
                        'true_t0': 3200.0, 'true_tE': 120.0, 'true_u0': 0.2, 'true_phi': 0.0,
                        'true_piE': 0.1, 'true_thetaE': 4.0, 'sign': 1.0, 'fs_ground': 1.0,
                    })
            pd.DataFrame(b_jobs).to_csv(bd / 'blind_jobs.csv', index=False)
            (bd / 'parity_fixture.json').write_text(json.dumps({'parity_ok': parity_ok}))
            (bd / 'blind_manifest.json').write_text(json.dumps({'parity_ok': parity_ok}))
            (bd / 'BLIND_INPUT_LOCK.sha256').write_text(
                ''.join(f'{P34.sha256_file(bd / fn)}  {fn}\n' for fn in ('blind_jobs.csv', 'parity_fixture.json', 'blind_manifest.json'))
            )
            bsha = P34.sha256_file(bd / 'BLIND_INPUT_LOCK.sha256')
            (shards / 's0' / 'SHARD_INPUT_LOCK.json').write_text(json.dumps({'blind_input_lock_sha256': bsha}))

            # Populate score records
            for idx, r in enumerate(b_jobs):
                if drop_one_job and idx == 0:
                    continue
                t_r = t_rows[idx]
                i_star = idx // 3
                tk = t_r['trial_kind']
                cand = False
                if tk == 'A_synth_ellis' and i_star < n_rec_a:
                    cand = True
                elif tk == 'B_real_ellis' and i_star < n_rec_b:
                    cand = True
                elif tk == 'C_real_point' and i_star < n_ff_c:
                    cand = True
                rec = {
                    'job_key': r['job_key'], 'base_job_key': r['base_job_key'],
                    'opaque_trial_id': r['opaque_trial_id'], 'payload_kind': r['payload_kind'],
                    'field': r['field'], 'gaia_source_id': r['gaia_source_id'],
                    'ztf_oid': '1', 'band': 'zr', 'mode': 'FULL_BAND_CURVE',
                    't0_tcb': '', 'tE_days': '', 'status': 'evaluated', 'candidate': cand,
                    'ellis_t0': 3210.0 if cand else 3000.0,
                    'reject_stage': 'PASS' if cand else 'failed_joint_point',
                    'dchi2_joint_point': 50.0 if cand else 1.0,
                }
                (shards / 's0' / 'records' / f"{r['job_key']}.json").write_text(json.dumps(rec))

            A35.lock_blind_outputs(bd, shards, out)
            pd.DataFrame(t_rows).to_csv(td_dir / 'truth_hidden.csv', index=False)
            (td_dir / 'injection_stats.csv').write_text('field\n')
            (td_dir / 'truth_manifest.json').write_text(json.dumps({'blind_input_lock_sha256': bsha}))
            (td_dir / 'TRUTH_LOCK.sha256').write_text(
                ''.join(f'{P34.sha256_file(td_dir / fn)}  {fn}\n' for fn in ('truth_hidden.csv', 'injection_stats.csv', 'truth_manifest.json'))
            )
            return A35.evaluate_with_truth(bd, td_dir, out, n_boot=500)

    def test_decision_rules(self) -> None:
        s_pass = self._run_rule_case(36, 34, 0)
        self.assertEqual(s_pass['decision'], 'PASS_CONSIDER_PART_B')
        self.assertTrue(s_pass['pass_part_a'])
        self.assertAlmostEqual(s_pass['trials']['C_real_point']['zero_flag_exact_95_iid_ub'], 1.0 - 0.05 ** (1.0 / 40.0), places=10)

        s_ff = self._run_rule_case(38, 37, 1)
        self.assertEqual(s_ff['decision'], 'FAIL_C_FALSE_FLAG')
        self.assertFalse(s_ff['pass_part_a'])
        self.assertEqual(s_ff['control_C_false_flag_jobs'], 1)

        s_drop = self._run_rule_case(38, 33, 0)  # A - B = 5 > 4
        self.assertEqual(s_drop['decision'], 'FAIL_RECOVERY_THRESHOLD')
        self.assertFalse(s_drop['pass_part_a'])

        s_low = self._run_rule_case(34, 31, 0)  # B = 31 < 32
        self.assertEqual(s_low['decision'], 'FAIL_RECOVERY_THRESHOLD')
        self.assertFalse(s_low['pass_part_a'])

        s_inc = self._run_rule_case(38, 37, 0, drop_one_job=True)
        self.assertEqual(s_inc['decision'], 'INCOMPLETE_OR_INVALID')
        self.assertFalse(s_inc['pass_part_a'])

        s_par = self._run_rule_case(38, 37, 0, parity_ok=False)
        self.assertEqual(s_par['decision'], 'INCOMPLETE_OR_INVALID')
        self.assertFalse(s_par['pass_part_a'])


if __name__ == '__main__':
    unittest.main()
