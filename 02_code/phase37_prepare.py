"""Prepare a paired early/middle/late sensitivity test on archived Phase 31 fields."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import pathlib
import shutil
import sys
import zipfile

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

import dev_fit as F
import phase19_ephem as E19
import phase28_stage_b as B28
import phase31_real_search as R31
import phase34_prepare as P34
import phase35_prepare as P35
from phase36_physics import THROAT_RADII_KM, physical_geometry
from phase37_physics import (
    COHORT_SIZE_PER_FIELD,
    EPOCH_BINS,
    EXPECTED_COHORT_KEY_SHA256,
    EXPECTED_FULL_BANDS,
    EXPECTED_JOBS,
    EXPECTED_TRIALS,
    FIELDS,
    NS,
    cohort_key,
    epoch_draw,
    impact_assignments,
    selection_rank,
    sha256_bytes,
    rng_for,
)

P30_RESULTS = ROOT / '03_validation/phase30/results'
P31_RESULTS = ROOT / '03_validation/phase31/results'
P30_ARCHIVE = ROOT / 'archives/v0.30.0'
ARCHIVE_SHA256 = {
    'Phase30_Tables_And_Locks.zip': '36b3547cd546f2253fb498699267899d2e042c52527f38cdac686b1317cb3b03',
    'Phase30_Raw_StageB_ASASSN_Receipts.zip': '00af9b04dd92bbbbfca609dfa2c21b79ebcbeb544810b0b49906dc5de318d973',
    'Phase30_Raw_StageB_Gaia_Receipts.zip': 'da1f4abda4d60dd3d7fee5d84ce205df892596f54ae3e880965ae015d44125ed',
}
P31_SIM_ARCHIVE = ROOT / 'archives/v0.31.0/Phase31_SimGate_Arrays_And_Fits.zip'
P31_SIM_ARCHIVE_SHA256 = '4d221d7053921057a92afeb7a69f1001cd93901f7e5f8991d060b1e4d769a780'


def _write_receipt(path: pathlib.Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    path.with_suffix('.json').write_text(json.dumps({
        'http': 200,
        'bytes': len(data),
        'sha256': sha256_bytes(data),
        'phase37_payload': 'injected_archived_copy',
    }, indent=2) + '\n')


def _parse_quality(value: str) -> int:
    raw = str(value).strip()
    return int(raw, 0) if raw else 0


def inject_asassn_csv(
    raw_bytes: bytes,
    ra: float,
    dec: float,
    par: np.ndarray | None,
    sign: float = 1.0,
    fs_ground: float = 1.0,
    model_key: str = 'ellis',
) -> tuple[bytes, dict]:
    """Add a coherent magnification to ASAS-SN flux and matching magnitude columns.

    Formal flux and magnitude errors, quality flags, limits, and all unrelated rows
    remain unchanged. The flux baseline is the per-band median of clean detections,
    matching the relative-flux construction used by the production ASAS-SN loader.
    """
    if not math.isfinite(float(fs_ground)) or fs_ground < 0.0:
        raise ValueError('fs_ground must be finite and nonnegative')
    if par is None:
        return raw_bytes, {'n_rows': 0, 'n_shifted': 0, 'baseline_flux': {}, 'zero_mode': True}

    text = raw_bytes.decode('utf-8-sig')
    comments = [line for line in text.splitlines() if line.startswith('#')]
    body = [line for line in text.splitlines() if line and not line.startswith('#')]
    reader = csv.DictReader(body)
    fieldnames = list(reader.fieldnames or [])
    rows = list(reader)
    required = {'band', 'detected', 'quality', 'bjd', 'mag', 'mag_err', 'flux', 'flux_err'}
    if not required.issubset(fieldnames):
        raise ValueError(f'ASAS-SN receipt missing columns: {sorted(required - set(fieldnames))}')

    clean_by_band: dict[str, list[float]] = {}
    for row in rows:
        detected = str(row.get('detected', '')).strip().lower() in ('true', '1', 't')
        try:
            quality = _parse_quality(row.get('quality', ''))
            flux = float(row['flux'])
            flux_err = float(row['flux_err'])
            bjd = float(row['bjd'])
            mag_err = float(row['mag_err'])
        except (TypeError, ValueError):
            continue
        band = str(row['band']).strip()
        if (detected and (quality & 0x617) == 0 and math.isfinite(flux) and flux > 0.0
                and math.isfinite(flux_err) and flux_err > 0.0 and math.isfinite(bjd)
                and math.isfinite(mag_err) and 0.0 < mag_err < 1.0):
            clean_by_band.setdefault(band, []).append(flux)
    baseline = {band: float(np.median(values)) for band, values in clean_by_band.items() if values}
    if not baseline:
        raise ValueError('ASAS-SN receipt has no clean positive flux baseline')

    out = io.StringIO()
    for comment in comments:
        out.write(comment + '\n')
    writer = csv.DictWriter(out, fieldnames=fieldnames, lineterminator='\n')
    writer.writeheader()
    n_shifted = 0
    n_nonpositive = 0
    for row in rows:
        band = str(row.get('band', '')).strip()
        detected = str(row.get('detected', '')).strip().lower() in ('true', '1', 't')
        if not detected or band not in baseline:
            writer.writerow(row)
            continue
        try:
            quality = _parse_quality(row.get('quality', ''))
            bjd = float(row['bjd'])
            flux = float(row['flux'])
            mag = float(row['mag'])
            flux_err = float(row['flux_err'])
            mag_err = float(row['mag_err'])
        except (TypeError, ValueError):
            writer.writerow(row)
            continue
        if (quality & 0x617) != 0 or not all(math.isfinite(x) for x in (bjd, flux, mag, flux_err, mag_err)) or flux <= 0.0 or flux_err <= 0.0 or not 0.0 < mag_err < 1.0:
            writer.writerow(row)
            continue
        t_tcb = (bjd - 2400000.5) - 55197.0
        pe, pn = E19.earth_parallax_en(np.asarray([t_tcb]), ra, dec, observer_au_scale=1.0)
        _, _, u = F.track(np.asarray([t_tcb]), pe, pn, par, sign)
        mu, _ = F.MODELS[model_key](u)
        new_flux = flux + float(fs_ground) * baseline[band] * float(mu[0] - 1.0)
        if not math.isfinite(new_flux) or new_flux <= 0.0:
            n_nonpositive += 1
            writer.writerow(row)
            continue
        row['flux'] = repr(float(new_flux))
        row['mag'] = repr(float(mag - 2.5 * math.log10(new_flux / flux)))
        n_shifted += 1
        writer.writerow(row)
    return out.getvalue().encode('utf-8'), {
        'n_rows': len(rows),
        'n_shifted': n_shifted,
        'n_nonpositive_after_injection': n_nonpositive,
        'baseline_flux': baseline,
        'zero_mode': False,
    }


def verify_source_locks() -> dict:
    """Verify archived Phase 30/31 tables and the exact raw archive ZIPs."""
    table_zip = P30_ARCHIVE / 'Phase30_Tables_And_Locks.zip'
    if not table_zip.is_file():
        raise FileNotFoundError(table_zip)
    table_sha = P34.sha256_file(table_zip)
    if table_sha != ARCHIVE_SHA256['Phase30_Tables_And_Locks.zip']:
        raise RuntimeError(f'Archived Phase 30 table ZIP hash mismatch: {table_sha}')
    with zipfile.ZipFile(table_zip) as archive:
        if 'asassn_times.csv' not in archive.namelist():
            raise RuntimeError('Phase 30 table archive lacks asassn_times.csv')
        # This timing-only Stage A input is already committed as part of the archive;
        # materialize it in the ephemeral runner so the historical lock can be checked.
        (P30_RESULTS / 'asassn_times.csv').write_bytes(archive.read('asassn_times.csv'))
    if not P31_SIM_ARCHIVE.is_file():
        raise FileNotFoundError(P31_SIM_ARCHIVE)
    p31_sim_sha = P34.sha256_file(P31_SIM_ARCHIVE)
    if p31_sim_sha != P31_SIM_ARCHIVE_SHA256:
        raise RuntimeError(f'Archived Phase 31 simulation ZIP hash mismatch: {p31_sim_sha}')
    _extract_phase31_sim_archive(P31_SIM_ARCHIVE)
    counts = {
        'phase30_stage_a_entries': B28.verify_sha_lock(P30_RESULTS, 'STAGE_A_LOCK.sha256'),
        'phase30_stage_b_entries': B28.verify_sha_lock(P30_RESULTS, 'STAGE_B_LOCK.sha256'),
        'phase31_stage_b_entries': B28.verify_sha_lock(P31_RESULTS, 'STAGE_B_LOCK.sha256'),
        'phase31_output_entries': B28.verify_sha_lock(P31_RESULTS, 'SHA256SUMS.txt'),
        'phase31_sim_lock_entries': B28.verify_sha_lock(P31_RESULTS / 'sim_gate', 'SIM_LOCK.sha256'),
    }
    archive_hashes = {}
    for name, expected in ARCHIVE_SHA256.items():
        path = P30_ARCHIVE / name
        if not path.is_file():
            raise FileNotFoundError(path)
        actual = P34.sha256_file(path)
        if actual != expected:
            raise RuntimeError(f'Archived receipt ZIP hash mismatch for {name}: {actual} != {expected}')
        archive_hashes[name] = actual
    prior = json.loads((P31_RESULTS / 'real_search/summary.json').read_text())
    if (prior.get('total_unique_stars_scored'), prior.get('candidate_stars_total'),
            prior.get('full_band_curves_scored_total'), prior.get('full_band_errors'),
            prior.get('window_bands_scored_total'), prior.get('window_bands_errors')) != (115, 0, 180, 0, 718, 0):
        raise RuntimeError('Phase 31 archived real-sky null/score totals changed')
    counts['phase31_real_search_preserved'] = {
        'stars': 115, 'candidates': 0, 'full_bands': 180, 'full_errors': 0,
        'window_bands': 718, 'window_errors': 0,
    }
    counts['phase30_archive_sha256'] = archive_hashes
    counts['phase30_tables_archive_sha256'] = table_sha
    counts['phase31_sim_archive_sha256'] = p31_sim_sha
    return counts


def select_cohort() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    cohort = pd.read_csv(P30_RESULTS / 'cohort_lock.csv', dtype={'gaia_source_id': str})
    qualified = pd.read_csv(P31_RESULTS / 'qualified_star_bands.csv', dtype={
        'gaia_source_id': str, 'asassn_star_id': str,
    })
    unique = qualified[['field', 'gaia_source_id']].drop_duplicates()
    if unique['gaia_source_id'].duplicated().any():
        raise RuntimeError('A Phase 31 qualified source maps to more than one field')
    selected_rows = []
    for field in FIELDS:
        eligible = unique[unique['field'].eq(field)].copy()
        if len(eligible) < COHORT_SIZE_PER_FIELD:
            raise RuntimeError(f'Insufficient qualified sources in {field}: {len(eligible)}')
        eligible['_rank'] = [selection_rank(field, sid) for sid in eligible['gaia_source_id'].astype(str)]
        eligible = eligible.sort_values(['_rank', 'gaia_source_id']).head(COHORT_SIZE_PER_FIELD).copy()
        eligible['selection_rank'] = np.arange(1, len(eligible) + 1)
        selected_rows.append(eligible)
    selected = pd.concat(selected_rows, ignore_index=True).drop(columns=['_rank'])
    if len(selected) != 40 or selected['gaia_source_id'].duplicated().any():
        raise RuntimeError('Phase 37 cohort is not 40 unique sources')
    key = [(str(row.field), str(row.gaia_source_id)) for row in selected.itertuples(index=False)]
    actual_key = cohort_key(key)
    if actual_key != EXPECTED_COHORT_KEY_SHA256:
        raise RuntimeError(f'Phase 37 cohort hash mismatch: {actual_key} != {EXPECTED_COHORT_KEY_SHA256}')
    metadata = cohort.set_index('gaia_source_id')
    selected = selected.merge(
        metadata[['gaia_ra', 'gaia_dec', 'gaia_g_mag']],
        left_on='gaia_source_id', right_index=True, how='left', validate='one_to_one',
    )
    if selected[['gaia_ra', 'gaia_dec', 'gaia_g_mag']].isna().any().any():
        raise RuntimeError('A selected Phase 31 source is missing Gaia cohort metadata')
    full_bands = qualified[qualified['gaia_source_id'].isin(set(selected['gaia_source_id']))].copy()
    if full_bands.duplicated(['gaia_source_id', 'band']).any() or len(full_bands) != EXPECTED_FULL_BANDS:
        raise RuntimeError(f'Unexpected Phase 37 full-curve grid: {len(full_bands)} bands')
    field_counts = selected.groupby('field')['gaia_source_id'].nunique().to_dict()
    if field_counts != {field: 10 for field in FIELDS}:
        raise RuntimeError(f'Unexpected per-field Phase 37 cohort: {field_counts}')
    audit = {
        'n_selected_sources': len(selected),
        'n_fields': int(selected['field'].nunique()),
        'cohort_key_sha256': actual_key,
        'field_source_counts': {field: int(field_counts[field]) for field in FIELDS},
        'full_band_jobs_per_trial': len(full_bands),
        'full_band_counts_by_field': {field: int((full_bands['field'] == field).sum()) for field in FIELDS},
    }
    return selected, full_bands, audit


def _safe_extract(zip_path: pathlib.Path, destination: pathlib.Path) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path) as archive:
        for info in archive.infolist():
            target = (destination / info.filename).resolve()
            if destination.resolve() not in target.parents and target != destination.resolve():
                raise RuntimeError(f'Refusing unsafe archive member: {info.filename}')
        archive.extractall(destination)


def _extract_phase31_sim_archive(zip_path: pathlib.Path) -> None:
    """Materialize archived Stage C arrays in the ephemeral workspace for its lock check."""
    with zipfile.ZipFile(zip_path) as archive:
        for info in archive.infolist():
            if info.is_dir():
                continue
            parts = pathlib.PurePosixPath(info.filename).parts
            if '..' in parts:
                raise RuntimeError(f'Refusing unsafe Phase 31 simulation archive member: {info.filename}')
            if 'sim_gate' in parts:
                relative = pathlib.Path(*parts[parts.index('sim_gate'):])
            else:
                relative = pathlib.Path('sim_gate', *parts)
            target = (P31_RESULTS / relative).resolve()
            if P31_RESULTS.resolve() not in target.parents:
                raise RuntimeError(f'Refusing unsafe Phase 31 simulation archive member: {info.filename}')
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(archive.read(info))


def _trial_id(source_id: str, epoch: str, label: str) -> str:
    digest = hashlib.sha256(f'{NS}:opaque:{source_id}:{epoch}:{label}'.encode('ascii')).hexdigest()[:20]
    return f'T_{digest}'


def _physical_truth(source_id: str, epoch: str, u0: float, impact_label: str, a_km: float, model: str) -> dict:
    pg = physical_geometry(a_km)
    gen = rng_for(f'physical-geometry:{source_id}')
    phi = float(gen.uniform(0.0, 2.0 * math.pi))
    sign = float(gen.choice([-1.0, 1.0]))
    return {
        'trial_kind': f'a{int(a_km)}_{model}',
        'epoch': epoch,
        'signal_model': model,
        'true_t0': epoch_draw(source_id, epoch),
        'true_tE': float(pg['t_e_days']),
        'true_u0': float(u0),
        'true_phi': phi,
        'sign': sign,
        'true_thetaE': float(pg['theta_e_mas']),
        'true_piE': float(pg['pi_e']),
        'throat_radius_km': float(a_km),
        'source_distance_kpc': float(pg['source_distance_kpc']),
        'lens_distance_kpc': float(pg['lens_distance_kpc']),
        'transverse_speed_km_s': float(pg['transverse_speed_km_s']),
        'einstein_radius_km': float(pg['einstein_radius_km']),
        'pi_rel_mas': float(pg['pi_rel_mas']),
        'fs_ground': 1.0,
        'impact_stratum': impact_label,
    }


def _reference_truth(source_id: str, epoch: str) -> dict:
    gen = rng_for(f'reference:{source_id}')
    return {
        'trial_kind': 'positive_reference',
        'epoch': epoch,
        'signal_model': 'ellis',
        'true_t0': epoch_draw(source_id, epoch),
        'true_tE': 120.0,
        'true_u0': float(gen.uniform(0.10, 0.35)),
        'true_phi': float(gen.uniform(0.0, 2.0 * math.pi)),
        'sign': float(gen.choice([-1.0, 1.0])),
        'true_thetaE': 4.0,
        'true_piE': float(gen.uniform(0.05, 0.35)),
        'throat_radius_km': '',
        'source_distance_kpc': '',
        'lens_distance_kpc': '',
        'transverse_speed_km_s': '',
        'einstein_radius_km': '',
        'pi_rel_mas': '',
        'fs_ground': 1.0,
        'impact_stratum': 'bright_reference',
    }


def _load_original_receipts(raw_root: pathlib.Path, field: str, sid: str) -> tuple[bytes, bytes, bytes]:
    as_path = R31.resolve_receipt_path(raw_root / 'raw_asassn', f'{field}_{sid}_asassn_lc')
    al_path = R31.resolve_receipt_path(raw_root / 'raw_gaia', f'{field}_{sid}_gaia_al')
    g_path = R31.resolve_receipt_path(raw_root / 'raw_gaia', f'{field}_{sid}_gaia_g')
    return as_path.read_bytes(), al_path.read_bytes(), g_path.read_bytes()


def prepare(out_root: pathlib.Path) -> dict:
    out_root = pathlib.Path(out_root)
    if out_root.exists():
        shutil.rmtree(out_root)
    blind_dir = out_root / 'blind_inputs'
    truth_dir = out_root / 'truth_hidden'
    audit_dir = out_root / 'preparation_audit'
    raw_root = out_root / 'source_raw'
    for directory in (blind_dir, truth_dir, audit_dir, raw_root):
        directory.mkdir(parents=True, exist_ok=True)

    archive_audit = verify_source_locks()
    for name in ('Phase30_Raw_StageB_ASASSN_Receipts.zip', 'Phase30_Raw_StageB_Gaia_Receipts.zip'):
        _safe_extract(P30_ARCHIVE / name, raw_root)
    selected, full_bands, selection_audit = select_cohort()
    field_ids = {field: selected.loc[selected['field'].eq(field), 'gaia_source_id'].astype(str).tolist() for field in FIELDS}
    impact = impact_assignments(field_ids)

    truth_rows: list[dict] = []
    injection_rows: list[dict] = []
    job_rows: list[dict] = []
    payload_paths: list[str] = []
    original_cache: dict[str, tuple[bytes, bytes, bytes]] = {}
    source_hashes: dict[str, dict[str, str]] = {}
    selected_by_sid = {str(row.gaia_source_id): row for row in selected.itertuples(index=False)}

    software_paths = [
        HERE / name for name in (
            'phase37_physics.py', 'phase37_prepare.py', 'phase37_score.py', 'phase37_analyze.py',
            'phase36_physics.py', 'phase35_prepare.py', 'phase31_real_search.py',
            'phase29_real_search.py', 'phase30_real_search.py', 'phase30_detector.py',
            'phase19_models.py', 'phase19_ephem.py', 'phase28_stage_b.py', 'phase34_prepare.py',
            'dev_fit.py', 'prepare.py', 'requirements.txt',
        )
    ] + [
        P34.P22_CFG,
        ROOT / 'tests/test_phase37.py',
        ROOT / '.github/workflows/phase37-checks.yml',
        ROOT / '.github/workflows/phase37-archived-time-coverage.yml',
        ROOT / '03_validation/phase37/PROTOCOL.md',
        ROOT / '03_validation/phase37/RUN_REQUEST.json',
    ]
    missing_software = [str(path) for path in software_paths if not path.is_file()]
    if missing_software:
        raise FileNotFoundError(f'Phase 37 software manifest inputs missing: {missing_software}')
    software_manifest = {
        str(path.resolve().relative_to(ROOT.resolve())): P34.sha256_file(path)
        for path in sorted(software_paths, key=lambda item: str(item))
    }

    for sid in selected['gaia_source_id'].astype(str):
        star = selected_by_sid[sid]
        field = str(star.field)
        if sid not in original_cache:
            original_cache[sid] = _load_original_receipts(raw_root, field, sid)
            source_hashes[sid] = {
                'asassn': sha256_bytes(original_cache[sid][0]),
                'gaia_al': sha256_bytes(original_cache[sid][1]),
                'gaia_g': sha256_bytes(original_cache[sid][2]),
            }
        as_orig, al_orig, g_orig = original_cache[sid]
        impact_label, u0 = impact[sid]
        for epoch, _, _ in EPOCH_BINS:
            specifications: list[tuple[str, dict]] = []
            for radius in THROAT_RADII_KM:
                for model in ('ellis', 'ordinary_point'):
                    truth = _physical_truth(sid, epoch, u0, impact_label, float(radius), model)
                    specifications.append((f'a{int(radius)}_{model}', truth))
            specifications.append(('positive_reference', _reference_truth(sid, epoch)))
            for label, truth in specifications:
                opaque = _trial_id(sid, epoch, label)
                if any(row['opaque_trial_id'] == opaque for row in truth_rows):
                    raise RuntimeError('Opaque trial ID collision')
                par = np.asarray([
                    float(truth['true_t0']), math.log(float(truth['true_tE'])),
                    math.log(float(truth['true_u0'])), float(truth['true_phi']),
                    float(truth['true_piE']),
                ], dtype=float)
                model_key = 'point' if truth['signal_model'] == 'ordinary_point' else 'ellis'
                as_new, as_stats = inject_asassn_csv(
                    as_orig, float(star.gaia_ra), float(star.gaia_dec), par,
                    sign=float(truth['sign']), fs_ground=float(truth['fs_ground']), model_key=model_key,
                )
                al_new, al_stats = P35.inject_gaia_al_csv(
                    al_orig, float(star.gaia_ra), float(star.gaia_dec), par,
                    sign=float(truth['sign']), thetaE=float(truth['true_thetaE']), model_key=model_key,
                )
                g_new, g_stats = P35.inject_gaia_g_csv(
                    g_orig, float(star.gaia_ra), float(star.gaia_dec), par,
                    sign=float(truth['sign']), model_key=model_key,
                )
                trial_root = blind_dir / 'raw_trials' / opaque
                relative_payloads = (
                    (f'raw_asassn/{field}_{sid}_asassn_lc.response', as_new),
                    (f'raw_gaia/{field}_{sid}_gaia_al.response', al_new),
                    (f'raw_gaia/{field}_{sid}_gaia_g.response', g_new),
                )
                for relative, data in relative_payloads:
                    _write_receipt(trial_root / relative, data)
                    payload_paths.extend((f'raw_trials/{opaque}/{relative}', f'raw_trials/{opaque}/{relative[:-len(".response")]}.json'))

                truth_rows.append({
                    'opaque_trial_id': opaque,
                    'field': field,
                    'gaia_source_id': sid,
                    **truth,
                })
                injection_rows.append({
                    'opaque_trial_id': opaque,
                    'field': field,
                    'gaia_source_id': sid,
                    'epoch': epoch,
                    'trial_kind': label,
                    'asassn_rows_shifted': as_stats['n_shifted'],
                    'asassn_baseline_bands': len(as_stats['baseline_flux']),
                    'gaia_al_ccds_shifted': al_stats['n_ccds_shifted'],
                    'gaia_al_max_abs_shift_mas': al_stats['max_abs_shift_mas'],
                    'gaia_g_rows_shifted': g_stats['n_shifted'],
                    **{f'input_{key}_sha256': value for key, value in source_hashes[sid].items()},
                })
                selected_bands = full_bands[full_bands['gaia_source_id'].eq(sid)]
                for row in selected_bands.itertuples(index=False):
                    job_key = f'{opaque}_{row.band}'
                    job_rows.append({
                        'job_key': job_key,
                        'opaque_trial_id': opaque,
                        'payload_kind': 'raw_csv',
                        'field': field,
                        'gaia_source_id': sid,
                        'asassn_star_id': str(row.asassn_star_id),
                        'band': str(row.band),
                        'mode': 'FULL_BAND_CURVE',
                        'f_frac_16as': float(row.f_frac_16as),
                        'gaia_ra': float(star.gaia_ra),
                        'gaia_dec': float(star.gaia_dec),
                        'gaia_g_mag': float(star.gaia_g_mag),
                        't0_tcb': '',
                        'tE_days': '',
                    })

    truth_df = pd.DataFrame(truth_rows).sort_values(['field', 'gaia_source_id', 'epoch', 'trial_kind']).reset_index(drop=True)
    jobs_df = pd.DataFrame(job_rows).sort_values(['field', 'gaia_source_id', 'opaque_trial_id', 'band']).reset_index(drop=True)
    if len(truth_df) != EXPECTED_TRIALS or truth_df['opaque_trial_id'].duplicated().any():
        raise RuntimeError(f'Unexpected Phase 37 truth row count: {len(truth_df)}')
    if len(jobs_df) != EXPECTED_JOBS or jobs_df['job_key'].duplicated().any():
        raise RuntimeError(f'Unexpected Phase 37 job count: {len(jobs_df)}')
    if set(jobs_df['opaque_trial_id']) != set(truth_df['opaque_trial_id']):
        raise RuntimeError('Blind and hidden trial IDs differ')

    selected.to_csv(blind_dir / 'cohort40.csv', index=False, lineterminator='\n')
    full_bands.to_csv(blind_dir / 'full_band_grid.csv', index=False, lineterminator='\n')
    jobs_df.to_csv(blind_dir / 'blind_jobs.csv', index=False, lineterminator='\n')
    (blind_dir / 'software_manifest.json').write_text(json.dumps(software_manifest, indent=2) + '\n')
    blind_manifest = {
        'namespace': NS,
        'detector_version': 'v5',
        'detector_code_sha256': P34.sha256_file(HERE / 'phase30_detector.py'),
        'detector_config_sha256': P34.sha256_file(P35.P22_CFG),
        'delta_chi2_min': 25.0,
        'cohort_key_sha256': EXPECTED_COHORT_KEY_SHA256,
        'source_phase31_real_null_preserved': True,
        'source_fields': list(FIELDS),
        'n_stars': 40,
        'n_trials': EXPECTED_TRIALS,
        'n_physical_ellis_trials': 360,
        'n_ordinary_point_control_trials': 360,
        'n_positive_reference_trials': 120,
        'n_epochs': len(EPOCH_BINS),
        'full_band_curves_per_trial': EXPECTED_FULL_BANDS,
        'n_jobs': EXPECTED_JOBS,
        'primary_scope': 'full-band curves only; no Phase 31 window rows are replayed',
    }
    (blind_dir / 'blind_manifest.json').write_text(json.dumps(blind_manifest, indent=2) + '\n')
    lock_names = [
        'blind_jobs.csv', 'blind_manifest.json', 'cohort40.csv', 'full_band_grid.csv',
        'software_manifest.json', *sorted(payload_paths),
    ]
    (blind_dir / 'BLIND_INPUT_LOCK.sha256').write_text(
        ''.join(f'{P34.sha256_file(blind_dir / name)}  {name}\n' for name in lock_names)
    )

    truth_df.to_csv(truth_dir / 'truth_hidden.csv', index=False, lineterminator='\n')
    pd.DataFrame(injection_rows).to_csv(truth_dir / 'injection_stats.csv', index=False, lineterminator='\n')
    truth_manifest = {
        'namespace': NS,
        'blind_input_lock_sha256': P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256'),
        'n_trials': EXPECTED_TRIALS,
        'n_jobs': EXPECTED_JOBS,
        'trial_counts': truth_df.groupby(['epoch', 'trial_kind']).size().unstack(fill_value=0).to_dict(orient='index'),
    }
    (truth_dir / 'truth_manifest.json').write_text(json.dumps(truth_manifest, indent=2) + '\n')
    (truth_dir / 'TRUTH_LOCK.sha256').write_text(''.join(
        f'{P34.sha256_file(truth_dir / name)}  {name}\n'
        for name in ('truth_hidden.csv', 'injection_stats.csv', 'truth_manifest.json')
    ))
    (audit_dir / 'archive_audit.json').write_text(json.dumps(archive_audit, indent=2) + '\n')
    (audit_dir / 'selection_audit.json').write_text(json.dumps(selection_audit, indent=2) + '\n')
    (audit_dir / 'physical_parameters.json').write_text(json.dumps(
        [physical_geometry(float(radius)) for radius in THROAT_RADII_KM], indent=2,
    ) + '\n')
    (audit_dir / 'epoch_design.json').write_text(json.dumps({
        'epochs': [{'name': name, 'lo_tcb': lo, 'hi_tcb': hi} for name, lo, hi in EPOCH_BINS],
        'impact_strata_by_field': {field: {
            'low_u0_0p10_0p35': sum(impact[sid][0] == 'low_u0_0p10_0p35' for sid in ids),
            'high_u0_1p15_1p85': sum(impact[sid][0] == 'high_u0_1p15_1p85' for sid in ids),
        } for field, ids in field_ids.items()},
    }, indent=2) + '\n')
    (audit_dir / 'PHASE37_SOFTWARE_LOCK.sha256').write_text(''.join(
        f'{digest}  {name}\n' for name, digest in sorted(software_manifest.items())
    ))
    (audit_dir / 'source_receipt_hashes.json').write_text(json.dumps({
        sid: source_hashes[sid] for sid in sorted(source_hashes)
    }, indent=2) + '\n')

    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    B28.verify_sha_lock(truth_dir, 'TRUTH_LOCK.sha256')
    return {
        'n_stars': len(selected),
        'n_trials': len(truth_df),
        'n_jobs': len(jobs_df),
        'n_full_bands_per_trial': len(full_bands),
        'cohort_key_sha256': EXPECTED_COHORT_KEY_SHA256,
        'blind_lock_sha256': P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256'),
        'truth_lock_sha256': P34.sha256_file(truth_dir / 'TRUTH_LOCK.sha256'),
        'archive_audit': archive_audit,
    }


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument('--out', required=True, type=pathlib.Path)
    args = parser.parse_args()
    print(json.dumps(prepare(args.out), indent=2), flush=True)

