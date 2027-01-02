"""Freeze a paired Phase 36 physical sensitivity experiment from Phase 35B archives."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pathlib
import shutil
import sys
import zipfile

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import phase32_common as C32
import phase34_prepare as P34
import phase35_prepare as P35
import phase32_real_search as R32
from phase36_physics import (
    EXPECTED_COHORT_SHA256,
    FIELDS,
    THROAT_RADII_KM,
    physical_geometry,
    rng_for,
    sha256_bytes,
)

NS = 'ellis-p36-physical-sensitivity-v1'
P35B_RUN_ID = 53136371237
P35B_FINAL_ARTIFACT_ID = 18413348081
P35B_BATCH_ARTIFACT_IDS = (18403795273, 18405284329, 18409660602, 18410957102, 18413920008, 18412999091)
P35B_BATCH_ZIP_SHA256 = (
    'd72bc5c9ba1c7c44fe5bf38b2c915bef17922de0434afafd1f90bbc3728ab4f0',
    '2d18cbe50aa87dc6b469926927376d53668916573873335af7f20d6d61334914',
    'f2ecca80a49f1ca8ad018cdce440dc204c310ab0fb22b00ebc87bdad889eb515',
    '4c7d94ba84a157a83234b58d849596e449ec124ad4d4f56e90a8da459b6c6e30',
    'fb9ba6e53ff07bc477a0b119582e00b6c1feeb9078e3a069e9f24b0cb16a5d80',
    'f0575ae41dc3a2637886eb92931c6bf26ce6536e4653341f15fe6c414a469f59',
)
P35B_FINAL_ZIP_SHA256 = 'f50486e98ea836f1b6048adfab3ba65a479bc109cf723baa12be459c3ab02b9e'
ARTIFACT_EXPIRATION = '2027-04-01T12:09:14Z'


def parse_sha_lock(data: bytes) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in data.decode('utf-8').splitlines():
        if line.strip():
            digest, name = line.split(None, 1)
            result[name.strip().lstrip('./')] = digest.strip()
    return result


def verify_lock_tree(root: pathlib.Path, lock_name: str) -> int:
    lock_path = root / lock_name
    lock = parse_sha_lock(lock_path.read_bytes())
    for relative, expected in lock.items():
        path = root / relative
        if not path.is_file():
            raise FileNotFoundError(f'{lock_name} names missing file {path}')
        actual = P34.sha256_file(path)
        if actual != expected:
            raise RuntimeError(f'{lock_name} mismatch for {relative}: {actual} != {expected}')
    return len(lock)


def _artifact_paths(archive_root: pathlib.Path) -> tuple[pathlib.Path, list[pathlib.Path]]:
    final = archive_root / f'phase35b-final-results-{P35B_RUN_ID}'
    batches = [archive_root / f'phase35b-batch_{i:03d}-{P35B_RUN_ID}' for i in range(6)]
    missing = [p for p in [final, *batches] if not p.is_dir()]
    if missing:
        raise FileNotFoundError(f'Missing Phase 35B artifact directories: {missing}')
    return final, batches


def verify_archives(archive_root: pathlib.Path) -> tuple[pathlib.Path, list[pathlib.Path], dict]:
    final, batches = _artifact_paths(archive_root)
    per_batch = []
    for i, batch in enumerate(batches):
        stage_a_n = verify_lock_tree(batch, 'STAGE_A_LOCK.sha256')
        stage_b_n = verify_lock_tree(batch, 'STAGE_B_LOCK.sha256')
        raw_n = verify_lock_tree(batch, 'RAW_RECEIPTS.sha256')
        real_lock = json.loads((batch / 'real_search/REAL_INPUT_LOCK.json').read_text())
        if real_lock['stage_a_sha'] != P34.sha256_file(batch / 'STAGE_A_LOCK.sha256'):
            raise RuntimeError(f'P35B real input lock Stage A mismatch in {batch.name}')
        if real_lock['stage_b_sha'] != P34.sha256_file(batch / 'STAGE_B_LOCK.sha256'):
            raise RuntimeError(f'P35B real input lock Stage B mismatch in {batch.name}')
        if real_lock['config_sha'] != P34.sha256_file(P35.P22_CFG):
            raise RuntimeError(f'P35B Detector v5 configuration mismatch in {batch.name}')
        per_batch.append({
            'artifact_name': batch.name,
            'artifact_id': P35B_BATCH_ARTIFACT_IDS[i],
            'source_zip_sha256_from_GitHub': P35B_BATCH_ZIP_SHA256[i],
            'stage_a_lock_entries_verified': stage_a_n,
            'stage_b_lock_entries_verified': stage_b_n,
            'raw_receipt_entries_verified': raw_n,
            'scores_sha256': P34.sha256_file(batch / 'real_search/scores.csv'),
            'real_input_lock': real_lock,
        })

    final_count = verify_lock_tree(final, 'OUTPUT_MANIFEST.sha256')
    summary = json.loads((final / 'summary.json').read_text())
    if (summary.get('complete_new'), summary.get('flags_total'), summary.get('jobs_errors')) != (474, 0, 1):
        raise RuntimeError(f'Unexpected preserved Phase 35B result in final summary: {summary}')
    if int(summary.get('populations', {}).get('primary_same_20_cones', {}).get('complete_stars', 0)) != 3022:
        raise RuntimeError('Phase 35B primary population count changed')
    audit = {
        'source_run_id': P35B_RUN_ID,
        'source_run_url': f'https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/{P35B_RUN_ID}',
        'final_artifact_id': P35B_FINAL_ARTIFACT_ID,
        'final_artifact_name': final.name,
        'final_zip_sha256_from_GitHub': P35B_FINAL_ZIP_SHA256,
        'artifact_expiration_utc': ARTIFACT_EXPIRATION,
        'final_manifest_entries_verified': final_count,
        'historical_result': {
            'p35b_complete_stars': 474,
            'p35b_flags': 0,
            'primary_complete_stars': 3022,
            'primary_flags': 0,
            'evaluated_jobs': 9824,
            'one_errored_job': 'G067p14/2093764984501311232/zr/WINDOW_3TE/t0=3500/tE=120',
        },
        'batches': per_batch,
        'note': 'GitHub ZIP digests are recorded from the artifact listing; Actions downloads are unpacked by the official action. Every unpacked Stage A, Stage B, RAW_RECEIPTS, and final output manifest entry was independently SHA-256 verified before use.',
    }
    return final, batches, audit


def select_completed_cohort(final_dir: pathlib.Path, batch_dirs: list[pathlib.Path]) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    cohort = pd.read_csv(final_dir / 'cohort_lock.csv', dtype={'gaia_source_id': str})
    if len(cohort) != 540 or cohort['gaia_source_id'].duplicated().any():
        raise RuntimeError('P35B frozen cohort lock is not 540 unique stars')
    score_parts = []
    for i, batch in enumerate(batch_dirs):
        frame = pd.read_csv(batch / 'real_search/scores.csv', dtype={'gaia_source_id': str, 'ztf_oid': str, 'job_key': str})
        frame['_batch_index'] = i
        score_parts.append(frame)
    scores = pd.concat(score_parts, ignore_index=True)
    if scores['job_key'].duplicated().any():
        raise RuntimeError('P35B score artifacts contain duplicate locked job keys')
    if len(scores) != 9825 or int(scores['status'].eq('evaluated').sum()) != 9824:
        raise RuntimeError('P35B score row count no longer matches its locked report')
    status_by_sid = scores.groupby('gaia_source_id', sort=False)['status'].agg(list)
    complete = {str(sid) for sid, statuses in status_by_sid.items() if statuses and all(x == 'evaluated' for x in statuses)}
    if len(complete) != 474:
        raise RuntimeError(f'Expected 474 complete P35B sources; found {len(complete)}')
    picks = []
    for field in FIELDS:
        eligible = cohort[(cohort['field'] == field) & cohort['gaia_source_id'].isin(complete)].copy()
        if len(eligible) < 2:
            raise RuntimeError(f'Fewer than two completed P35B sources in {field}')
        eligible['_selection_hash'] = eligible['gaia_source_id'].map(
            lambda sid: hashlib.sha256(f'ellis-p36-geometry-v1:{field}:{sid}'.encode('ascii')).hexdigest()
        )
        eligible = eligible.sort_values(['_selection_hash', 'gaia_source_id']).head(2)
        eligible['p36_rank'] = range(1, len(eligible) + 1)
        picks.append(eligible)
    selected = pd.concat(picks, ignore_index=True).drop(columns=['_selection_hash'])
    key_bytes = ''.join(f'{r.field},{r.gaia_source_id}\n' for r in selected.itertuples(index=False)).encode('ascii')
    key_sha = sha256_bytes(key_bytes)
    if key_sha != EXPECTED_COHORT_SHA256:
        raise RuntimeError(f'P36 cohort key mismatch {key_sha} != {EXPECTED_COHORT_SHA256}')
    selected_ids = set(selected['gaia_source_id'].astype(str))
    base_jobs = scores[scores['gaia_source_id'].isin(selected_ids)].copy()
    if len(base_jobs) != 866 or not base_jobs['status'].eq('evaluated').all():
        raise RuntimeError(f'Expected 866 evaluated base jobs for the 40-star cohort, found {len(base_jobs)}')
    if base_jobs['mode'].value_counts().to_dict() != {'WINDOW_3TE': 774, 'FULL_BAND_CURVE': 92}:
        raise RuntimeError('P36 selected cohort does not match the preregistered 92 full + 774 window grid')
    all_targets = set(zip(base_jobs['ztf_oid'].astype(str), base_jobs['band'].astype(str)))
    full_targets = set(zip(
        base_jobs.loc[base_jobs['mode'].eq('FULL_BAND_CURVE'), 'ztf_oid'].astype(str),
        base_jobs.loc[base_jobs['mode'].eq('FULL_BAND_CURVE'), 'band'].astype(str),
    ))
    if all_targets != full_targets:
        raise RuntimeError('Selected job grid has window-only ZTF bands; refusing to omit their physical injections')
    selection_audit = {
        'n_completed_p35b_sources': len(complete),
        'n_selected': len(selected),
        'n_fields': int(selected['field'].nunique()),
        'cohort_key_sha256': key_sha,
        'n_full_band_jobs': 92,
        'n_window_band_jobs': 774,
        'n_base_jobs': 866,
        'completed_ids_sha256_sorted': sha256_bytes('\n'.join(sorted(complete)).encode('ascii')),
        'selected_source_ids': selected['gaia_source_id'].astype(str).tolist(),
    }
    return selected, base_jobs, selection_audit


def run_unchanged_parity_fixture(
    selected: pd.DataFrame,
    base_jobs: pd.DataFrame,
    batch_dirs: list[pathlib.Path],
    audit_dir: pathlib.Path,
) -> dict:
    """Re-score one untouched archived full curve with the Phase 35B production scorer."""
    star = selected.sort_values(['field', 'p36_rank']).iloc[0]
    sid, field = str(star['gaia_source_id']), str(star['field'])
    group = base_jobs[(base_jobs['gaia_source_id'] == sid) & (base_jobs['mode'] == 'FULL_BAND_CURVE')]
    if group.empty:
        raise RuntimeError('P36 parity star has no full curve')
    row = group.sort_values('band').iloc[0]
    batch_index = int(row['_batch_index'])
    original = pd.read_csv(batch_dirs[batch_index] / 'real_search/scores.csv', dtype={'gaia_source_id': str, 'ztf_oid': str, 'job_key': str})
    pub = original[original['job_key'].eq(str(row['job_key']))].iloc[0]
    f = float(star['f_frac_16as'])
    ruwe = float(star['gaia_ruwe']) if pd.notna(star['gaia_ruwe']) else float('nan')
    aen = float(star['gaia_aen_mas']) if pd.notna(star['gaia_aen_mas']) else float('nan')
    nss = str(star['nss_multiplicity_flag']).lower() in ('true', '1')
    out = audit_dir / 'parity_fit'
    (out / 'fits').mkdir(parents=True, exist_ok=True)
    task = (
        str(batch_dirs[batch_index]), str(out), 'FULL_BAND_CURVE', field, sid, str(row['ztf_oid']), str(row['band']),
        f, float(star['gaia_ra']), float(star['gaia_dec']), float(star['gaia_g_mag']), ruwe, aen, nss, None, None,
    )
    got = R32.score_curve_task_p32(task)
    tol = 1.0e-4
    fields = ('status', 'candidate', 'reject_stage', 'n_ground_used', 'n_G', 'n_AL')
    field_match = {k: (str(got.get(k)) == str(pub.get(k))) for k in fields}
    dchi = abs(float(got['dchi2_joint_point']) - float(pub['dchi2_joint_point']))
    null_al = abs(float(got['null_chi2_AL']) - float(pub['null_chi2_AL']))
    report = {
        'fixture_field': field,
        'fixture_source_id': sid,
        'fixture_base_job_key': str(row['job_key']),
        'artifact_batch': batch_dirs[batch_index].name,
        'comparison_fields': field_match,
        'abs_diff_dchi2_joint_point': dchi,
        'abs_diff_null_chi2_AL': null_al,
        'tolerance': tol,
        'parity_ok': all(field_match.values()) and dchi <= tol and null_al <= tol,
    }
    if not report['parity_ok']:
        raise RuntimeError(f'Unchanged production parity fixture failed: {report}')
    shutil.rmtree(out, ignore_errors=True)
    return report


def _selected_raw_bytes(batch_dir: pathlib.Path, field: str, sid: str, kind: str) -> bytes:
    if kind == 'gaia_al':
        stem = f'{field}_{sid}_gaia_al'
        folder = 'raw_gaia'
    elif kind == 'gaia_g':
        stem = f'{field}_{sid}_gaia_g'
        folder = 'raw_gaia'
    elif kind == 'ztf':
        stem = f'{field}_{sid}_ztf'
        folder = 'raw_ztf'
    else:
        raise ValueError(kind)
    return C32.resolve_receipt_path(batch_dir / folder, stem).read_bytes()


def _impact_assignments(selected: pd.DataFrame) -> dict[str, tuple[str, float]]:
    result = {}
    for field, group in selected.groupby('field', sort=True):
        ids = sorted(group['gaia_source_id'].astype(str).tolist())
        if len(ids) != 2:
            raise RuntimeError(f'Expected exactly two selected stars in {field}')
        gen = rng_for(NS, f'impact-assignment:{field}')
        permuted = gen.permutation(np.asarray(ids, dtype=object)).tolist()
        u_low = float(gen.uniform(0.10, 0.35))
        u_high = float(gen.uniform(1.15, 1.85))
        result[str(permuted[0])] = ('low_u0_0p10_0p35', u_low)
        result[str(permuted[1])] = ('high_u0_1p15_1p85', u_high)
    return result


def _physical_geometry_draw(sid: str) -> dict[str, float]:
    gen = rng_for(NS, f'event-geometry:{sid}')
    return {
        'true_t0': float(gen.uniform(3050.0, 3500.0)),
        'true_phi': float(gen.uniform(0.0, 2.0 * math.pi)),
        'sign': float(gen.choice([1.0, -1.0])),
    }


def _reference_draw(sid: str) -> dict[str, float]:
    # Exact order and distributions from Phase 35 Part A bright_late_120.
    gen = P35.rng_for(f'geo:{sid}')
    return {
        'true_t0': float(gen.uniform(3050.0, 3500.0)),
        'true_tE': 120.0,
        'true_u0': float(gen.uniform(0.10, 0.35)),
        'true_phi': float(gen.uniform(0.0, 2.0 * math.pi)),
        'true_piE': float(gen.uniform(0.05, 0.35)),
        'true_thetaE': 4.0,
        'sign': float(gen.choice([1.0, -1.0])),
        'fs_ground': 1.0,
        'trial_kind': 'positive_reference',
    }


def _make_opaque(sid: str, label: str) -> str:
    return 'T_' + hashlib.sha256(f'{NS}:opaque:{sid}:{label}'.encode('ascii')).hexdigest()[:20]


def prepare(archive_root: pathlib.Path, out_root: pathlib.Path) -> dict:
    archive_root = pathlib.Path(archive_root)
    out_root = pathlib.Path(out_root)
    blind_dir = out_root / 'blind_inputs'
    truth_dir = out_root / 'truth_hidden'
    audit_dir = out_root / 'preparation_audit'
    if out_root.exists():
        shutil.rmtree(out_root)
    blind_dir.mkdir(parents=True)
    truth_dir.mkdir(parents=True)
    audit_dir.mkdir(parents=True)

    final_dir, batch_dirs, archive_audit = verify_archives(archive_root)
    selected, base_jobs, selection_audit = select_completed_cohort(final_dir, batch_dirs)
    parity = run_unchanged_parity_fixture(selected, base_jobs, batch_dirs, audit_dir)

    repo_root = HERE.parent
    software_paths = [
        HERE / 'phase36_physics.py', HERE / 'phase36_prepare.py', HERE / 'phase36_score.py',
        HERE / 'phase36_analyze.py', HERE / 'phase30_detector.py', HERE / 'phase35_prepare.py',
        HERE / 'phase35_score.py', HERE / 'phase32_real_search.py', HERE / 'phase34_prepare.py',
        HERE / 'phase32_common.py', HERE / 'requirements.txt', pathlib.Path(P35.P22_CFG),
        repo_root / 'tests/test_phase36.py', repo_root / '.github/workflows/phase36-checks.yml',
        repo_root / '.github/workflows/phase36-physical-sensitivity.yml',
        repo_root / '03_validation/phase36/PROTOCOL.md', repo_root / '03_validation/phase36/RUN_REQUEST.json',
    ]
    software_manifest = {
        str(path.resolve().relative_to(repo_root.resolve())): P34.sha256_file(path)
        for path in sorted(software_paths, key=lambda p: str(p))
    }
    (blind_dir / 'software_manifest.json').write_text(json.dumps(software_manifest, indent=2) + '\n')
    (audit_dir / 'PHASE36_SOFTWARE_LOCK.sha256').write_text(
        ''.join(f'{digest}  {name}\n' for name, digest in sorted(software_manifest.items()))
    )

    selected = selected.copy()
    selected['gaia_source_id'] = selected['gaia_source_id'].astype(str)
    selected.to_csv(blind_dir / 'cohort40.csv', index=False, lineterminator='\n')
    key_bytes = ''.join(f'{r.field},{r.gaia_source_id}\n' for r in selected.itertuples(index=False)).encode('ascii')
    (blind_dir / 'cohort40_key.csv').write_bytes(key_bytes)
    if sha256_bytes(key_bytes) != EXPECTED_COHORT_SHA256:
        raise RuntimeError('Cohort key changed after writing')

    base_jobs = base_jobs.copy()
    base_jobs['gaia_source_id'] = base_jobs['gaia_source_id'].astype(str)
    base_jobs['ztf_oid'] = base_jobs['ztf_oid'].astype(str)
    base_jobs.to_csv(blind_dir / 'base_job_grid.csv', index=False, lineterminator='\n')

    star_to_batch = {}
    for _, row in base_jobs[['gaia_source_id', '_batch_index']].drop_duplicates().iterrows():
        star_to_batch[str(row['gaia_source_id'])] = int(row['_batch_index'])
    selected_by_sid = {str(r.gaia_source_id): r for r in selected.itertuples(index=False)}
    impact = _impact_assignments(selected)
    truth_rows: list[dict] = []
    injection_rows: list[dict] = []
    blind_rows: list[dict] = []
    payload_files: list[str] = []

    for sid in selected['gaia_source_id'].astype(str):
        star = selected_by_sid[sid]
        field = str(star.field)
        batch_dir = batch_dirs[star_to_batch[sid]]
        al_orig = _selected_raw_bytes(batch_dir, field, sid, 'gaia_al')
        g_orig = _selected_raw_bytes(batch_dir, field, sid, 'gaia_g')
        z_orig = _selected_raw_bytes(batch_dir, field, sid, 'ztf')
        all_jobs = base_jobs[base_jobs['gaia_source_id'].eq(sid)]
        target_oid_bands = sorted(set(zip(all_jobs['ztf_oid'].astype(str), all_jobs['band'].astype(str))))
        impact_label, u0 = impact[sid]
        geom = _physical_geometry_draw(sid)

        trial_specs: list[tuple[str, dict, float, str]] = []
        for a_km in THROAT_RADII_KM:
            pg = physical_geometry(a_km)
            shared = {
                **geom,
                'true_tE': pg['t_e_days'],
                'true_u0': u0,
                'true_thetaE': pg['theta_e_mas'],
                'true_piE': pg['pi_e'],
                'throat_radius_km': a_km,
                'source_distance_kpc': pg['source_distance_kpc'],
                'lens_distance_kpc': pg['lens_distance_kpc'],
                'transverse_speed_km_s': pg['transverse_speed_km_s'],
                'einstein_radius_km': pg['einstein_radius_km'],
                'pi_rel_mas': pg['pi_rel_mas'],
                'fs_ground': 1.0,
                'impact_stratum': impact_label,
            }
            for model_name, model_key in (('ellis', 'ellis'), ('ordinary_point', 'point')):
                label = f'a{int(a_km)}_{model_name}'
                trial_specs.append((label, {**shared, 'trial_kind': label, 'signal_model': model_name}, pg['theta_e_mas'], model_key))
        ref = _reference_draw(sid)
        trial_specs.append(('positive_reference', {**ref, 'impact_stratum': 'bright_reference'}, 4.0, 'ellis'))
        if len(trial_specs) != 7:
            raise AssertionError('Each selected source must have exactly seven frozen trials')

        for label, truth, theta_e, model_key in trial_specs:
            opaque = _make_opaque(sid, label)
            t0 = float(truth['true_t0'])
            t_e = float(truth['true_tE'])
            u = float(truth['true_u0'])
            phi = float(truth['true_phi'])
            pi_e = float(truth['true_piE'])
            sign = float(truth['sign'])
            par = np.asarray([t0, math.log(t_e), math.log(u), phi, pi_e], dtype=float)
            al_new, al_stats = P35.inject_gaia_al_csv(
                al_orig, float(star.gaia_ra), float(star.gaia_dec), par, sign=sign,
                thetaE=theta_e, model_key=model_key,
            )
            g_new, g_stats = P35.inject_gaia_g_csv(
                g_orig, float(star.gaia_ra), float(star.gaia_dec), par, sign=sign, model_key=model_key,
            )
            z_new, z_stats = P35.inject_ztf_csv(
                z_orig, float(star.gaia_ra), float(star.gaia_dec), target_oid_bands, par,
                sign=sign, fs_ground=1.0, model_key=model_key,
            )
            trial_root = blind_dir / 'raw_trials' / opaque
            for relative, data in (
                (f'raw_gaia/{field}_{sid}_gaia_al.response', al_new),
                (f'raw_gaia/{field}_{sid}_gaia_g.response', g_new),
                (f'raw_ztf/{field}_{sid}_ztf.response', z_new),
            ):
                P35._write_receipt_pair(trial_root / relative, data, {'phase36_model': 'hidden'})
                payload_files.extend((f'raw_trials/{opaque}/{relative}', f'raw_trials/{opaque}/{relative[:-len(".response")]}.json'))
            truth_rows.append({
                'opaque_trial_id': opaque,
                'field': field,
                'gaia_source_id': sid,
                'trial_kind': label,
                **truth,
            })
            injection_rows.append({
                'opaque_trial_id': opaque,
                'field': field,
                'gaia_source_id': sid,
                'trial_kind': label,
                'signal_model': model_key,
                'al_ccds_shifted': al_stats['n_ccds_shifted'],
                'al_max_abs_shift_mas': al_stats['max_abs_shift_mas'],
                'g_rows_shifted': g_stats['n_shifted'],
                'ztf_rows_shifted': z_stats['n_shifted'],
                'ztf_targets': len(target_oid_bands),
                'input_gaia_al_sha256': sha256_bytes(al_orig),
                'input_gaia_g_sha256': sha256_bytes(g_orig),
                'input_ztf_sha256': sha256_bytes(z_orig),
            })
            for job in all_jobs.to_dict('records'):
                base_key = str(job['job_key'])
                blind_rows.append({
                    'job_key': f'{opaque}_{base_key}',
                    'base_job_key': base_key,
                    'opaque_trial_id': opaque,
                    'payload_kind': 'raw_csv',
                    'field': field,
                    'gaia_source_id': sid,
                    'ztf_oid': str(job['ztf_oid']),
                    'band': str(job['band']),
                    'mode': str(job['mode']),
                    't0_tcb': '' if pd.isna(job['t0_tcb']) or str(job['t0_tcb']) == '' else int(float(job['t0_tcb'])),
                    'tE_days': '' if pd.isna(job['tE_days']) or str(job['tE_days']) == '' else int(float(job['tE_days'])),
                    'f_frac_16as': float(star.f_frac_16as),
                    'gaia_ra': float(star.gaia_ra),
                    'gaia_dec': float(star.gaia_dec),
                    'gaia_g_mag': float(star.gaia_g_mag),
                    'gaia_ruwe': float(star.gaia_ruwe) if pd.notna(star.gaia_ruwe) else float('nan'),
                    'gaia_aen_mas': float(star.gaia_aen_mas) if pd.notna(star.gaia_aen_mas) else float('nan'),
                    'nss_multiplicity_flag': str(star.nss_multiplicity_flag).lower() in ('true', '1'),
                })

    truth_df = pd.DataFrame(truth_rows).sort_values(['field', 'gaia_source_id', 'trial_kind']).reset_index(drop=True)
    if len(truth_df) != 280 or truth_df['opaque_trial_id'].duplicated().any():
        raise RuntimeError('Expected 280 unique truth rows')
    jobs_df = pd.DataFrame(blind_rows)
    if len(jobs_df) != 6062 or jobs_df['job_key'].duplicated().any():
        raise RuntimeError(f'Expected 6,062 unique locked score jobs, found {len(jobs_df)}')
    if set(jobs_df['opaque_trial_id']) != set(truth_df['opaque_trial_id']):
        raise RuntimeError('Blind and truth trial keys do not match')
    jobs_df = jobs_df.sort_values(['field', 'gaia_source_id', 'opaque_trial_id', 'mode', 'band', 't0_tcb', 'tE_days'], key=lambda col: col.astype(str)).reset_index(drop=True)
    jobs_df.to_csv(blind_dir / 'blind_jobs.csv', index=False, lineterminator='\n')
    selected.to_csv(blind_dir / 'cohort40.csv', index=False, lineterminator='\n')
    (blind_dir / 'cohort40_key.csv').write_bytes(key_bytes)
    (blind_dir / 'base_job_grid.csv').write_text(base_jobs.drop(columns=['_batch_index']).to_csv(index=False, lineterminator='\n'))
    pd.DataFrame(archive_audit['batches']).to_json(blind_dir / 'source_artifact_manifest.json', orient='records', indent=2)

    config_sha = P34.sha256_file(P35.P22_CFG)
    detector_sha = P34.sha256_file(HERE / 'phase30_detector.py')
    blind_manifest = {
        'namespace': NS,
        'source_run_id': P35B_RUN_ID,
        'source_final_artifact_id': P35B_FINAL_ARTIFACT_ID,
        'detector_config_sha256': config_sha,
        'detector_code_sha256': detector_sha,
        'detector_version': 'v5',
        'delta_chi2_min': 25.0,
        'parity_ok': True,
        'n_stars': 40,
        'n_trials': 280,
        'n_physical_trials': 240,
        'n_positive_reference_trials': 40,
        'n_jobs': 6062,
        'n_full_jobs_per_base_cohort': 92,
        'n_window_jobs_per_base_cohort': 774,
        'cohort_key_sha256': EXPECTED_COHORT_SHA256,
        'archive_verified': True,
        'parity_fixture_sha256': sha256_bytes(json.dumps(parity, sort_keys=True).encode('utf-8')),
    }
    (blind_dir / 'blind_manifest.json').write_text(json.dumps(blind_manifest, indent=2) + '\n')
    input_lock_files = [
        'base_job_grid.csv', 'blind_jobs.csv', 'blind_manifest.json', 'cohort40.csv', 'cohort40_key.csv', 'software_manifest.json',
        'source_artifact_manifest.json', *sorted(payload_files),
    ]
    (blind_dir / 'BLIND_INPUT_LOCK.sha256').write_text(
        ''.join(f'{P34.sha256_file(blind_dir / name)}  {name}\n' for name in input_lock_files)
    )
    verify_lock_tree(blind_dir, 'BLIND_INPUT_LOCK.sha256')

    truth_df.to_csv(truth_dir / 'truth_hidden.csv', index=False, lineterminator='\n')
    pd.DataFrame(injection_rows).to_csv(truth_dir / 'injection_stats.csv', index=False, lineterminator='\n')
    truth_manifest = {
        'namespace': NS,
        'blind_input_lock_sha256': P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256'),
        'n_trials': 280,
        'n_jobs': 6062,
        'trial_counts': truth_df['trial_kind'].value_counts().sort_index().to_dict(),
    }
    (truth_dir / 'truth_manifest.json').write_text(json.dumps(truth_manifest, indent=2) + '\n')
    (truth_dir / 'TRUTH_LOCK.sha256').write_text(
        ''.join(f'{P34.sha256_file(truth_dir / name)}  {name}\n' for name in ('truth_hidden.csv', 'injection_stats.csv', 'truth_manifest.json'))
    )

    (audit_dir / 'archive_audit.json').write_text(json.dumps(archive_audit, indent=2) + '\n')
    (audit_dir / 'selection_audit.json').write_text(json.dumps(selection_audit, indent=2) + '\n')
    (audit_dir / 'parity_fixture.json').write_text(json.dumps(parity, indent=2) + '\n')
    final_counts = pd.read_csv(final_dir / 'by_field_summary.csv')
    final_counts.to_csv(audit_dir / 'source_field_counts.csv', index=False, lineterminator='\n')
    physical = [physical_geometry(a) for a in THROAT_RADII_KM]
    (audit_dir / 'physical_parameters.json').write_text(json.dumps(physical, indent=2) + '\n')
    return {
        'n_stars': len(selected),
        'n_trials': len(truth_df),
        'n_jobs': len(jobs_df),
        'cohort_sha256': EXPECTED_COHORT_SHA256,
        'blind_lock_sha256': P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256'),
        'truth_lock_sha256': P34.sha256_file(truth_dir / 'TRUTH_LOCK.sha256'),
        'parity_ok': parity['parity_ok'],
        'physical_parameters': physical,
    }


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--archive-root', required=True, type=pathlib.Path)
    ap.add_argument('--out', required=True, type=pathlib.Path)
    args = ap.parse_args()
    print(json.dumps(prepare(args.archive_root, args.out), indent=2), flush=True)
