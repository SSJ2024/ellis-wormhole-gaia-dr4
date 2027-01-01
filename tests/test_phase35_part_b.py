"""Unit and integration tests for Phase 35 Part B safeguards, exclusions, stop-on-candidate, and bounds."""

from __future__ import annotations

import csv
import json
import math
import pathlib
import sys
import tempfile
import unittest
import zipfile

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / '02_code'))

import phase25_metadata as P
import phase32_common as C32
import phase35_part_b_analyze as B35
import phase35_part_b_real_search as R35B
import phase35_part_b_stage_a as A35B


def _fake_worker_hit_on_3(job_tuple: tuple) -> dict:
    mode, field, sid, oid, band = job_tuple[2:7]
    t0c, te = job_tuple[14], job_tuple[15]
    cand = (str(sid) == '999000000000000002' and band == 'zr')
    return {
        'mode': mode, 'field': field, 'gaia_source_id': str(sid), 'ztf_oid': str(oid),
        'band': band, 't0_tcb': '' if t0c is None else t0c, 'tE_days': '' if te is None else te,
        'gaia_ruwe': 1.0, 'nss_multiplicity_flag': False, 'status': 'evaluated',
        'candidate': cand, 'reject_stage': 'PASS_ALL_GATES' if cand else 'failed_joint_point',
        'dchi2_joint_point': 50.0 if cand else 1.0, 'saved_fit': '',
    }


def _fake_worker_null(job_tuple: tuple) -> dict:
    mode, field, sid, oid, band = job_tuple[2:7]
    t0c, te = job_tuple[14], job_tuple[15]
    return {
        'mode': mode, 'field': field, 'gaia_source_id': str(sid), 'ztf_oid': str(oid),
        'band': band, 't0_tcb': '' if t0c is None else t0c, 'tE_days': '' if te is None else te,
        'gaia_ruwe': 1.0, 'nss_multiplicity_flag': False, 'status': 'evaluated',
        'candidate': False, 'reject_stage': 'failed_joint_point',
        'dchi2_joint_point': 1.0, 'saved_fit': '',
    }


class TestPhase35PartBSafeguards(unittest.TestCase):
    def test_exact_6869_exclusions_and_quota_cap(self) -> None:
        excl, meta = A35B.build_exclusions(ROOT)
        self.assertEqual(len(excl), 6869)
        self.assertEqual(meta['exact_union_excluded'], 6869)
        self.assertEqual(
            meta['sha256_sorted_exclusions'],
            '223d1e0a495d3152201d130bfcd3b86bae7a05c382422088b9cf4f81277f3f08',
        )
        with self.assertRaises(AssertionError):
            A35B.run('/tmp/should_not_exist_p35b', quota=28)

    def test_p33_field_counts_and_shared_field_sensitivity(self) -> None:
        fc = B35.load_p33_complete_by_field(ROOT)
        self.assertEqual(sum(fc.values()), 2548)
        self.assertEqual(len(fc), 20)
        sens = B35.shared_field_sensitivity(fc)
        self.assertEqual(sens[0]['rho'], 0.0)
        self.assertAlmostEqual(sens[0]['one_sided_95_ub'], C32.exact_one_sided_95_ub(2548), places=12)
        self.assertEqual(sens[-1]['rho'], 1.0)
        n_kish = (sum(fc.values()) ** 2) / sum(v * v for v in fc.values())
        self.assertAlmostEqual(sens[-1]['one_sided_95_ub'], 1.0 - 0.05 ** (1.0 / n_kish), places=12)
        self.assertGreaterEqual(sens[-1]['one_sided_95_ub'], C32.exact_one_sided_95_ub(20))
        # Monotonically non-decreasing with rho
        ubs = [r['one_sided_95_ub'] for r in sens]
        self.assertTrue(all(ubs[i] <= ubs[i + 1] for i in range(len(ubs) - 1)))

    def test_split_batches_and_stop_on_first_candidate_and_aggregate(self) -> None:
        comm = json.loads((ROOT / '03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json').read_text())
        with tempfile.TemporaryDirectory() as td:
            root = pathlib.Path(td)
            sa = root / 'stage_a'
            sa.mkdir()
            gate = root / 'gate'
            with zipfile.ZipFile(ROOT / comm['archive_path']) as zf:
                zf.extractall(gate)

            # Build 4 toy eligible stars across 2 real cones
            rows = []
            for idx, (f, sid) in enumerate([
                ('G041p14', '999000000000000001'),
                ('G041p14', '999000000000000002'),
                ('G043p14', '999000000000000003'),
                ('G043p14', '999000000000000004'),
            ]):
                rows.append({
                    'field': f, 'sha256_order_rank': idx + 1, 'sha256_key': f'k{idx}',
                    'gaia_source_id': sid, 'gaia_ra': 274.0, 'gaia_dec': 13.5,
                    'gaia_g_mag': 14.5, 'gaia_l': 41.0, 'gaia_b': 14.0,
                    'gaia_ref_epoch': 2016.0, 'gaia_pmra': 1.0, 'gaia_pmdec': -1.0,
                    'gaia_ruwe': 1.0, 'gaia_aen_mas': 0.0,
                    'has_epoch_astrometry': True, 'has_epoch_photometry': True,
                    'nss_number_of_pairs': '', 'nss_multiplicity_flag': False, 'nss_status': 'OK',
                    'f_frac_16as': 0.95, 'n_brighter_16as': 0, 'n_nbr_2as': 0,
                })
            P.csv_write(sa / 'historical_exclusions_gaia.csv', [{'source_id': '1'}], ['source_id'])
            P.csv_write(sa / 'cohort_lock.csv', rows, list(rows[0]))
            P.csv_write(sa / 'parent_dispositions.csv', [{'field': 'G041p14', 'source_id': '1', 'disposition': 'ENROLLED'}], ['field', 'source_id', 'disposition'])
            wins = [dict(field=r['field'], gaia_source_id=r['gaia_source_id'], t0_tcb=t0, tE_days=te) for r in rows for t0, te in A35B.WINDOWS]
            P.csv_write(sa / 'cohort_windows_lock.csv', wins, ['field', 'gaia_source_id', 't0_tcb', 'tE_days'])
            (sa / 'stage_a_summary.json').write_text(json.dumps({'enrolled_total': 4, 'field_shortfalls': {}}))
            (sa / 'STAGE_A_LOCK.sha256').write_text(
                ''.join(f'{P.hashb((sa / n).read_bytes())}  {n}\n' for n in ('historical_exclusions_gaia.csv', 'cohort_lock.csv', 'parent_dispositions.csv', 'cohort_windows_lock.csv', 'stage_a_summary.json'))
            )

            excl, _ = A35B.build_exclusions(ROOT)
            chunks = A35B.split_batches(sa, sa / 'batches', excl, max_batch=2)
            self.assertEqual(len(chunks), 2)

            # Prepare batch_000 for scoring with fake authorize hook (skip network raw check on toy)
            b0 = sa / 'batches' / 'batch_000'
            pairs = [
                {'field': 'G041p14', 'gaia_source_id': '999000000000000001', 'ztf_oid': '1', 'band': 'zg'},
                {'field': 'G041p14', 'gaia_source_id': '999000000000000002', 'ztf_oid': '2', 'band': 'zr'},
            ]
            wb = [
                {'field': 'G041p14', 'gaia_source_id': '999000000000000001', 'ztf_oid': '1', 'band': 'zg', 't0_tcb': 3200, 'tE_days': 120},
                {'field': 'G041p14', 'gaia_source_id': '999000000000000002', 'ztf_oid': '2', 'band': 'zr', 't0_tcb': 3200, 'tE_days': 120},
                {'field': 'G041p14', 'gaia_source_id': '999000000000000002', 'ztf_oid': '2', 'band': 'zr', 't0_tcb': 3250, 'tE_days': 120},
            ]
            P.csv_write(b0 / 'qualified_star_bands.csv', pairs, list(pairs[0]))
            P.csv_write(b0 / 'joint_qualified_window_bands.csv', wb, list(wb[0]))

            # Monkeypatch authorize_and_check_applicability strictly to bypass STAGE_B_LOCK on toy fixture
            orig_auth = R35B.authorize_and_check_applicability
            R35B.authorize_and_check_applicability = lambda *a, **k: ({'toy': True}, {'applicable': True})
            try:
                # 1. Stop-on-first-candidate test (workers=1 -> exact halt on job #2, 3 outstanding!)
                res_stop = R35B.score_batch(b0, gate, workers=1, _task_fn=_fake_worker_hit_on_3, _excl_override=excl)
                self.assertTrue(res_stop['candidate_stop_triggered'])
                self.assertEqual(res_stop['candidate_stars'], 1)
                self.assertEqual(res_stop['outstanding_jobs'], 3)
                self.assertTrue((b0 / 'real_search' / 'CANDIDATE_STOP.json').is_file())

                # Aggregate candidate stop -> NO zero-flag bound!
                out_stop = root / 'out_stop'
                agg_stop = B35.aggregate(sa, [b0], out_stop, repo_root=ROOT)
                self.assertEqual(agg_stop['scientific_status'], 'UNEXPLAINED_CANDIDATE_HALTED_FOR_INDEPENDENT_VETTING')
                self.assertIsNone(agg_stop['populations']['primary_same_20_cones']['one_sided_95_iid_ub_selected_star'])
                self.assertEqual(agg_stop['candidate_source_ids'], ['999000000000000002'])

                # 2. Clean null aggregation on batch_001
                b1 = sa / 'batches' / 'batch_001'
                p1 = [{'field': 'G043p14', 'gaia_source_id': '999000000000000003', 'ztf_oid': '3', 'band': 'zg'}]
                w1 = [{'field': 'G043p14', 'gaia_source_id': '999000000000000003', 'ztf_oid': '3', 'band': 'zg', 't0_tcb': 3200, 'tE_days': 120}]
                P.csv_write(b1 / 'qualified_star_bands.csv', p1, list(p1[0]))
                P.csv_write(b1 / 'joint_qualified_window_bands.csv', w1, list(w1[0]))
                res_null = R35B.score_batch(b1, gate, workers=1, _task_fn=_fake_worker_null, _excl_override=excl)
                self.assertFalse(res_null['candidate_stop_triggered'])
                self.assertEqual(res_null['complete_searched_stars'], 1)
                self.assertEqual(res_null['sealed_stars'], 1)

                out_null = root / 'out_null'
                agg_null = B35.aggregate(sa, [b1], out_null, repo_root=ROOT)
                self.assertEqual(agg_null['complete_new'], 1)
                self.assertEqual(agg_null['sealed_new'], 1)
                self.assertEqual(agg_null['benchmark_120d_3050_3500_complete_stars'], 1)
                self.assertEqual(agg_null['populations']['primary_same_20_cones']['complete_stars'], 2549)
                self.assertEqual(agg_null['populations']['secondary_all_gaia_ztf']['complete_stars'], 2646)
                self.assertEqual(agg_null['populations']['descriptive_all_surveys']['complete_stars'], 2761)
                self.assertAlmostEqual(
                    agg_null['populations']['primary_same_20_cones']['one_sided_95_iid_ub_selected_star'],
                    C32.exact_one_sided_95_ub(2549),
                    places=12,
                )
            finally:
                R35B.authorize_and_check_applicability = orig_auth

    def test_gate_applicability_refuses_unsupported_band_and_overlap(self) -> None:
        comm = json.loads((ROOT / '03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json').read_text())
        with tempfile.TemporaryDirectory() as td:
            gate = pathlib.Path(td) / 'gate'
            with zipfile.ZipFile(ROOT / comm['archive_path']) as zf:
                zf.extractall(gate)
            coh = pd.read_csv(gate / 'cohort_lock.csv', dtype={'gaia_source_id': str}).set_index('gaia_source_id')
            pairs = pd.read_csv(gate / 'qualified_star_bands.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})
            wb = pd.read_csv(gate / 'joint_qualified_window_bands.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})
            excl, _ = A35B.build_exclusions(ROOT)
            # Commissioning IDs are inside 6,869 exclusions -> MUST refuse!
            with self.assertRaises(AssertionError):
                R35B.authorize_and_check_applicability(gate, gate, coh, pairs, wb, excl)


if __name__ == '__main__':
    unittest.main()
