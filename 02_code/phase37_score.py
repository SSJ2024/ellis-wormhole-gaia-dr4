"""Score blinded Phase 37 full-band injections with the unchanged Phase 31 v5 worker."""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

import phase28_stage_b as B28
import phase31_real_search as R31
import phase34_prepare as P34
import phase35_prepare as P35
from phase37_physics import EXPECTED_JOBS


def _assert_blind_directory(blind_dir: pathlib.Path) -> tuple[dict, pd.DataFrame, str]:
    for path in blind_dir.rglob('*'):
        if 'truth' in path.name.lower():
            raise RuntimeError(f'REFUSED: truth-named input in blind directory: {path}')
    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    manifest = json.loads((blind_dir / 'blind_manifest.json').read_text())
    if manifest.get('detector_code_sha256') != P34.sha256_file(HERE / 'phase30_detector.py'):
        raise RuntimeError('Frozen Detector v5 code hash mismatch')
    if manifest.get('detector_config_sha256') != P34.sha256_file(P35.P22_CFG):
        raise RuntimeError('Frozen Detector v5 configuration hash mismatch')
    jobs = pd.read_csv(blind_dir / 'blind_jobs.csv', dtype={
        'job_key': str, 'opaque_trial_id': str, 'gaia_source_id': str,
        'asassn_star_id': str, 't0_tcb': str, 'tE_days': str,
    })
    forbidden = {'trial_kind', 'signal_model', 'epoch', 'true_t0', 'true_tE', 'true_u0',
                 'true_thetaE', 'true_piE', 'throat_radius_km', 'sign'} & set(jobs.columns)
    if forbidden:
        raise RuntimeError(f'REFUSED: truth columns leaked into blind job table: {sorted(forbidden)}')
    if len(jobs) != EXPECTED_JOBS or jobs['job_key'].duplicated().any():
        raise RuntimeError(f'Unexpected locked job set: {len(jobs)} rows')
    return manifest, jobs, P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')


def _score_one(args: tuple[str, str, dict]) -> dict:
    blind_root, score_root, job = args
    blind_dir = pathlib.Path(blind_root)
    out_dir = pathlib.Path(score_root) / 'worker_fits' / str(job['job_key'])
    (out_dir / 'fits').mkdir(parents=True, exist_ok=True)
    trial_dir = blind_dir / 'raw_trials' / str(job['opaque_trial_id'])
    task = (
        str(trial_dir), str(out_dir), 'FULL_BAND_CURVE',
        str(job['field']), str(job['gaia_source_id']), str(job['asassn_star_id']),
        str(job['band']), float(job['f_frac_16as']), float(job['gaia_ra']),
        float(job['gaia_dec']), float(job['gaia_g_mag']), None, None,
    )
    started = time.monotonic()
    record = R31.score_curve_task_p31(task)
    fit_file = out_dir / 'fits' / f"{job['field']}_{job['gaia_source_id']}_{job['band']}_FULL.npz"
    if fit_file.exists():
        fit_file.unlink()
    if out_dir.exists():
        shutil.rmtree(out_dir, ignore_errors=True)
    record.update({
        'job_key': str(job['job_key']),
        'opaque_trial_id': str(job['opaque_trial_id']),
        'mode': 'FULL_BAND_CURVE',
        'data_domain': 'PHASE37_REAL_BACKGROUND_INJECTION',
        'runner_seconds_phase37': round(time.monotonic() - started, 3),
    })
    return record


def score(blind_dir: pathlib.Path, out_dir: pathlib.Path, workers: int = 4) -> dict:
    blind_dir = pathlib.Path(blind_dir)
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest, jobs, blind_lock_sha = _assert_blind_directory(blind_dir)
    records_dir = out_dir / 'records'
    records_dir.mkdir(parents=True, exist_ok=True)
    expected = set(jobs['job_key'].astype(str))
    existing: dict[str, dict] = {}
    for path in records_dir.glob('*.json'):
        record = json.loads(path.read_text())
        key = str(record.get('job_key', ''))
        if key in expected:
            existing[key] = record
    todo = [row for row in jobs.to_dict('records') if str(row['job_key']) not in existing]
    start = time.monotonic()
    if todo:
        with ProcessPoolExecutor(max_workers=max(1, int(workers))) as pool:
            futures = [pool.submit(_score_one, (str(blind_dir), str(out_dir), row)) for row in todo]
            for number, future in enumerate(as_completed(futures), 1):
                record = future.result()
                key = str(record['job_key'])
                (records_dir / f'{key}.json').write_text(json.dumps(record, allow_nan=True) + '\n')
                existing[key] = record
                if number % 100 == 0 or number == len(todo):
                    print(f'[P37-SCORE] {number}/{len(todo)} jobs finished', flush=True)
    scored = pd.DataFrame(existing.values())
    if scored['job_key'].duplicated().any() or set(scored['job_key'].astype(str)) != expected:
        raise RuntimeError('Phase 37 scorer output does not match the immutable job keys')
    scored = scored.sort_values('job_key').reset_index(drop=True)
    scored.to_csv(out_dir / 'scores.csv', index=False, lineterminator='\n')
    summary = {
        'blind_input_lock_sha256': blind_lock_sha,
        'expected_jobs': len(jobs),
        'scored_unique_jobs': len(scored),
        'evaluated_jobs': int(scored['status'].eq('evaluated').sum()),
        'error_jobs': int(scored['status'].ne('evaluated').sum()),
        'job_keys_exact': True,
        'workers': max(1, int(workers)),
        'elapsed_seconds': round(time.monotonic() - start, 3),
        'detector_code_sha256': manifest['detector_code_sha256'],
        'detector_config_sha256': manifest['detector_config_sha256'],
        'scorer': 'phase31_real_search.score_curve_task_p31; frozen Detector v5',
    }
    (out_dir / 'score_summary_blind.json').write_text(json.dumps(summary, indent=2) + '\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--blind-dir', required=True, type=pathlib.Path)
    parser.add_argument('--out', required=True, type=pathlib.Path)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    print(json.dumps(score(args.blind_dir, args.out, args.workers), indent=2), flush=True)

