import math
import pathlib
import sys
import unittest

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))

from phase36_physics import THROAT_RADII_KM, physical_geometry
from phase37_physics import (
    EPOCH_BINS,
    EXPECTED_COHORT_KEY_SHA256,
    EXPECTED_JOBS,
    EXPECTED_TRIALS,
    FIELDS,
    cohort_key,
    epoch_draw,
    holm_adjust,
    impact_assignments,
    paired_mcnemar,
)
from phase37_prepare import inject_asassn_csv


class Phase37DesignTests(unittest.TestCase):
    def test_expected_cohort_and_run_sizes(self):
        self.assertEqual(len(EXPECTED_COHORT_KEY_SHA256), 64)
        self.assertEqual(EXPECTED_TRIALS, 840)
        self.assertEqual(EXPECTED_JOBS, 1281)

    def test_epoch_draws_are_reproducible_and_in_bounds(self):
        for name, low, high in EPOCH_BINS:
            first = epoch_draw('source-1', name)
            self.assertEqual(first, epoch_draw('source-1', name))
            self.assertGreaterEqual(first, low)
            self.assertLess(first, high)

    def test_impact_assignment_is_balanced_by_field(self):
        ids = {field: [f'{field}-{i}' for i in range(10)] for field in FIELDS}
        assigned = impact_assignments(ids)
        self.assertEqual(len(assigned), 40)
        for field in FIELDS:
            values = [assigned[sid][0] for sid in ids[field]]
            self.assertEqual(values.count('low_u0_0p10_0p35'), 5)
            self.assertEqual(values.count('high_u0_1p15_1p85'), 5)

    def test_physical_parameters_match_phase36_relation(self):
        expected = ((0.71265, 24.679), (3.30784, 114.548), (15.35364, 531.683))
        for radius, reference in zip(THROAT_RADII_KM, expected):
            got = physical_geometry(radius)
            self.assertAlmostEqual(got['theta_e_mas'], reference[0], places=5)
            self.assertAlmostEqual(got['t_e_days'], reference[1], places=3)

    def test_paired_mcnemar_and_holm_adjustment(self):
        result = paired_mcnemar([True, False, False, True], [False, True, False, True])
        self.assertEqual((result['early_only'], result['later_only'], result['both'], result['neither']), (1, 1, 1, 1))
        self.assertEqual(result['mcnemar_p_iid'], 1.0)
        np.testing.assert_allclose(holm_adjust([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06])

    def test_cohort_key_is_order_sensitive(self):
        first = cohort_key([('field-a', '1'), ('field-b', '2')])
        second = cohort_key([('field-b', '2'), ('field-a', '1')])
        self.assertEqual(len(first), 64)
        self.assertNotEqual(first, second)


class Phase37InjectionTests(unittest.TestCase):
    def setUp(self):
        self.raw = (
            'band,detected,quality,bjd,mag,mag_err,flux,flux_err,curve,aperture\n'
            'V,true,0,2458297.5,14.0,0.05,100.0,2.0,1,1\n'
            'V,true,0,2458307.5,14.0,0.05,100.0,2.0,1,1\n'
            'V,true,0,2458317.5,14.0,0.05,100.0,2.0,1,1\n'
            'g,true,0,2458297.5,14.5,0.05,70.0,2.0,1,1\n'
            'g,true,0,2458307.5,14.5,0.05,70.0,2.0,1,1\n'
            'g,true,0,2458317.5,14.5,0.05,70.0,2.0,1,1\n'
        ).encode()

    def test_zero_mode_preserves_source_bytes(self):
        unchanged, stats = inject_asassn_csv(self.raw, 10.0, -20.0, None)
        self.assertEqual(unchanged, self.raw)
        self.assertTrue(stats['zero_mode'])
        self.assertEqual(stats['n_shifted'], 0)

    def test_injection_changes_flux_and_matching_magnitude_only(self):
        par = np.asarray([3107.0, math.log(120.0), math.log(0.15), 0.4, 0.1], dtype=float)
        injected, stats = inject_asassn_csv(self.raw, 10.0, -20.0, par, model_key='ellis')
        self.assertEqual(stats['n_shifted'], 6)
        rows = [line.split(',') for line in injected.decode().splitlines() if line and not line.startswith('#')][1:]
        self.assertTrue(any(float(row[6]) > (100.0 if row[0] == 'V' else 70.0) for row in rows))
        for row in rows:
            baseline = 100.0 if row[0] == 'V' else 70.0
            original_mag = 14.0 if row[0] == 'V' else 14.5
            expected_mag = original_mag - 2.5 * math.log10(float(row[6]) / baseline)
            self.assertAlmostEqual(float(row[4]), expected_mag, places=12)
            self.assertEqual(float(row[7]), 2.0)

    def test_no_valid_baseline_is_rejected(self):
        raw = self.raw.replace(b',0.05,', b',2.0,')
        with self.assertRaises(ValueError):
            inject_asassn_csv(raw, 10.0, -20.0, np.asarray([3100, math.log(120), math.log(0.2), 0, 0.1]))


if __name__ == '__main__':
    unittest.main()
