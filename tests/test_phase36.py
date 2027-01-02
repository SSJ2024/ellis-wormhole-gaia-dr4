import math
import pathlib
import sys
import tempfile
import json
import unittest

import numpy as np
import csv
import io
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))

from phase35_prepare import inject_gaia_al_csv, inject_gaia_g_csv, inject_ztf_csv
from phase36_analyze import _paired_tables, _trial_recovery, lock_scores
from phase36_score import validate_shard_jobs
from phase36_physics import (
    EXPECTED_COHORT_SHA256,
    THROAT_RADII_KM,
    beta_binomial_zero_upper,
    field_cluster_bootstrap,
    physical_geometry,
    rng_for,
)


class Phase36PhysicsTests(unittest.TestCase):
    def test_physical_scale_reference_values(self):
        expected = (
            (0.71265, 24.679, 0.70160),
            (3.30784, 114.548, 0.15116),
            (15.35364, 531.683, 0.03257),
        )
        for radius, reference in zip(THROAT_RADII_KM, expected):
            got = physical_geometry(radius)
            self.assertAlmostEqual(got['theta_e_mas'], reference[0], places=5)
            self.assertAlmostEqual(got['t_e_days'], reference[1], places=3)
            self.assertAlmostEqual(got['pi_e'], reference[2], places=5)
        self.assertAlmostEqual(physical_geometry(1e4)['pi_rel_mas'], 0.5, places=12)

    def test_physical_geometry_rejects_inconsistent_distances(self):
        with self.assertRaises(ValueError):
            physical_geometry(1e5, source_distance_kpc=1.0, lens_distance_kpc=2.0)

    def test_beta_binomial_dependence_values_match_independent_reference(self):
        p35 = [19, 25, 17, 18, 22, 26, 20, 25, 21, 27, 18, 27, 27, 25, 27, 27, 26, 26, 25, 26]
        primary = [128, 166, 122, 93, 152, 168, 123, 155, 135, 168, 123, 168, 169, 164, 160, 165, 170, 164, 161, 168]
        expected_p35 = [0.00630018, 0.00637302, 0.00665963, 0.00700851]
        expected_primary = [0.00099082, 0.00106485, 0.00133394, 0.00163350]
        for rho, e1, e2 in zip((0.0, 0.001, 0.005, 0.01), expected_p35, expected_primary):
            self.assertAlmostEqual(beta_binomial_zero_upper(p35, rho), e1, places=7)
            self.assertAlmostEqual(beta_binomial_zero_upper(primary, rho), e2, places=7)

    def test_beta_binomial_independent_limit(self):
        n = 474
        got = beta_binomial_zero_upper([n], 0.0)
        self.assertAlmostEqual(got, 1.0 - 0.05 ** (1 / n), places=14)

    def test_cluster_bootstrap_is_reproducible_and_flags_collapsed_interval(self):
        values = {f'field{i:02d}': [0.0, 0.0] for i in range(20)}
        a = field_cluster_bootstrap(values, draws=1000, seed=42)
        b = field_cluster_bootstrap(values, draws=1000, seed=42)
        self.assertEqual(a, b)
        self.assertTrue(a['collapsed'])
        self.assertEqual((a['lo'], a['hi']), (0.0, 0.0))

    def test_namespace_rng_is_deterministic_and_separated(self):
        a = rng_for('p36-test', 'star-1').normal(size=5)
        b = rng_for('p36-test', 'star-1').normal(size=5)
        c = rng_for('p36-test', 'star-2').normal(size=5)
        np.testing.assert_array_equal(a, b)
        self.assertFalse(np.array_equal(a, c))

    def test_expected_selection_hash_is_sha256_format(self):
        self.assertEqual(len(EXPECTED_COHORT_SHA256), 64)
        self.assertTrue(all(char in '0123456789abcdef' for char in EXPECTED_COHORT_SHA256))


class Phase36InjectionTests(unittest.TestCase):
    def test_zero_and_known_gaia_al_offsets(self):
        vals = [str(float(i)) for i in range(10)]
        raw = (
            'source_id,centroid_pos_al,obs_time_tcb,scan_pos_angle,obs_time_bary_corr\n'
            f'1,"({",".join(vals)})","({",".join(vals)})","({",".join(vals)})",0\n'
        ).encode()
        zero, zero_stats = inject_gaia_al_csv(raw, 10.0, -20.0, None, thetaE=0.0)
        self.assertEqual(zero_stats['n_ccds_shifted'], 0)
        shifted, stats = inject_gaia_al_csv(raw, 10.0, -20.0, None, constant_offset_mas=2.0)
        self.assertEqual(stats['n_ccds_shifted'], 9)
        row = next(csv.DictReader(io.StringIO(shifted.decode())))
        result = [float(x) for x in row['centroid_pos_al'].strip('()').split(',')]
        self.assertEqual(result[0], 0.0)
        self.assertTrue(all(math.isclose(result[i], float(i) + 2.0) for i in range(1, 10)))

    def test_zero_and_known_gaia_g_flux_excess(self):
        raw = ('g_obs_time,g_flux,g_flux_error,g_n_obs\n'
               '3050,100,1,1\n3051,200,1,1\n3052,300,1,1\n').encode()
        zero, zstats = inject_gaia_g_csv(raw, 1.0, 2.0, None)
        self.assertEqual(zstats['n_shifted'], 0)
        shifted, stats = inject_gaia_g_csv(raw, 1.0, 2.0, None, constant_frac_excess=0.25)
        self.assertEqual(stats['n_shifted'], 3)
        values = [float(r['g_flux']) for r in csv.DictReader(io.StringIO(shifted.decode()))]
        np.testing.assert_allclose(values, [150.0, 250.0, 350.0])
        self.assertEqual(float(next(csv.DictReader(io.StringIO(zero.decode())))['g_flux']), 100.0)

    def test_zero_and_known_ztf_flux_excess(self):
        raw = 'oid,filtercode,catflags,mjd,mag,magerr\n' + ''.join(
            f'99,zg,0,{58000+i},15.0,0.05\n' for i in range(20)
        )
        zero, zstats = inject_ztf_csv(raw.encode(), 1.0, 2.0, [('99', 'zg')], None)
        self.assertEqual(zstats['n_shifted'], 0)
        shifted, stats = inject_ztf_csv(raw.encode(), 1.0, 2.0, [('99', 'zg')], None, constant_frac_excess=0.25)
        self.assertEqual(stats['n_shifted'], 20)
        mags = [float(r['mag']) for r in csv.DictReader(io.StringIO(shifted.decode()))]
        expected_mag = 15.0 - 2.5 * math.log10(1.25)
        np.testing.assert_allclose(mags, expected_mag, atol=1e-12)
        self.assertEqual(float(next(csv.DictReader(io.StringIO(zero.decode())))['mag']), 15.0)


class Phase36RecoveryRuleTests(unittest.TestCase):
    def test_recovery_uses_half_true_tE_and_keeps_fixed_60_day_secondary(self):
        truth = pd.DataFrame([{
            'opaque_trial_id': 'T_test', 'field': 'G041p14', 'gaia_source_id': '123',
            'trial_kind': 'a10000_ellis', 'true_t0': 100.0, 'true_tE': 40.0,
            'true_u0': 0.2, 'true_phi': 0.5, 'true_piE': 0.7,
        }])
        jobs = pd.DataFrame([
            {'opaque_trial_id': 'T_test', 'job_key': 'j1'},
            {'opaque_trial_id': 'T_test', 'job_key': 'j2'},
        ])
        scores = pd.DataFrame([
            {'opaque_trial_id': 'T_test', 'field': 'G041p14', 'gaia_source_id': '123',
             'job_key': 'j1', 'status': 'evaluated', 'candidate': True, 'ellis_t0': 121.0},
            {'opaque_trial_id': 'T_test', 'field': 'G041p14', 'gaia_source_id': '123',
             'job_key': 'j2', 'status': 'evaluated', 'candidate': False, 'ellis_t0': 100.0},
        ])
        trials, _ = _trial_recovery(truth, scores, jobs)
        self.assertTrue(bool(trials.iloc[0]['complete']))
        self.assertFalse(bool(trials.iloc[0]['recovered_half_tE']))
        self.assertTrue(bool(trials.iloc[0]['recovered_60d']))
        self.assertEqual(int(trials.iloc[0]['candidate_jobs']), 1)

    def test_score_shard_validation_requires_two_stars_and_seven_trials_per_field(self):
        rows = []
        for field in ('G041p14', 'G043p14'):
            for star in ('1', '2'):
                for trial in range(7):
                    rows.append({'field': field, 'gaia_source_id': field + star, 'opaque_trial_id': f'T_{field}_{star}_{trial}', 'job_key': f'J_{field}_{star}_{trial}'})
        jobs = pd.DataFrame(rows)
        self.assertEqual(len(validate_shard_jobs(jobs, ['G041p14', 'G043p14'])), 28)
        with self.assertRaises(AssertionError):
            validate_shard_jobs(jobs.iloc[:-1], ['G041p14', 'G043p14'])

    def test_blind_score_lock_summary_is_native_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            blind = root / 'blind'
            scores = root / 'scores' / 's01' / 'records'
            out = root / 'results'
            blind.mkdir(parents=True)
            scores.mkdir(parents=True)
            pd.DataFrame([{'job_key': 'J1', 'opaque_trial_id': 'T1'}]).to_csv(blind / 'blind_jobs.csv', index=False)
            (scores / 'J1.json').write_text(json.dumps({'job_key': 'J1', 'status': 'evaluated', 'candidate': False}))
            summary = lock_scores(blind, root / 'scores', out)
            self.assertTrue(summary['all_jobs_present_once'])
            self.assertTrue(summary['all_jobs_evaluated'])
            self.assertTrue((out / 'SCORES_LOCK.sha256').is_file())

    def test_paired_tables_keep_ordinary_control_column_unambiguous(self):
        rows = []
        for field in ('G041p14', 'G043p14'):
            for n, impact in enumerate(('low_u0_0p10_0p35', 'high_u0_1p15_1p85')):
                sid = f'{field}-{n}'
                for radius in (10000.0, 100000.0, 1000000.0):
                    rows.append({'field': field, 'gaia_source_id': sid, 'trial_kind': f'a{int(radius)}_ellis',
                                 'throat_radius_km': radius, 'impact_stratum': impact,
                                 'recovered_half_tE': True, 'control_flag': False})
                    rows.append({'field': field, 'gaia_source_id': sid, 'trial_kind': f'a{int(radius)}_ordinary_point',
                                 'throat_radius_km': radius, 'impact_stratum': impact,
                                 'recovered_half_tE': False, 'control_flag': False})
                rows.append({'field': field, 'gaia_source_id': sid, 'trial_kind': 'positive_reference',
                             'throat_radius_km': float('nan'), 'impact_stratum': 'bright_reference',
                             'recovered_half_tE': True, 'control_flag': False})
        paired = _paired_tables(pd.DataFrame(rows))
        self.assertIn('contrast', paired.columns)
        self.assertEqual(len(paired), 27)


if __name__ == '__main__':
    unittest.main()
