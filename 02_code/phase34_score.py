"""Phase 34 blind shard scorer using frozen Detector v5.

Refuses to run if any truth file is present inside blind_dir or if BLIND_INPUT_LOCK.sha256
fails verification. Checkpoints atomically per job_key and preserves full .npz fits for
all FULL_BAND_CURVE jobs and any passing WINDOW_3TE job.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
import pandas as pd
import scipy

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase19_models as M19
import phase28_stage_b as B28
import phase30_detector as D30
import phase34_prepare as P34

_W_CFG: dict | None = None
_W_BLIND_DIR: pathlib.Path | None = None
_W_OUT_DIR: pathlib.Path | None = None
_W_STAR_CACHE: dict[str, dict] = {}


def assert_blind_directory(blind_dir: pathlib.Path) -> tuple[dict, pd.DataFrame, str]:
    for p in blind_dir.rglob('*'):
        if 'truth' in p.name.lower():
            raise RuntimeError(f'REFUSED: truth-named file present in blind_dir: {p}')
    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    manifest = json.loads((blind_dir / 'blind_manifest.json').read_text())
    assert manifest['detector_config_sha256'] == P34.sha256_file(P34.P22_CFG), 'Detector config SHA mismatch!'
    assert manifest['detector_code_sha256'] == P34.sha256_file(pathlib.Path(__file__).with_name('phase30_detector.py')), 'Detector code SHA mismatch!'
    jobs = pd.read_csv(
        blind_dir / 'blind_jobs.csv',
        dtype={'job_key': str, 'base_job_key': str, 'opaque_trial_id': str,
               'gaia_source_id': str, 'ztf_oid': str, 't0_tcb': str, 'tE_days': str},
    )
    bad_cols = set(jobs.columns) & P34.FORBIDDEN_BLIND_KEYS
    if bad_cols:
        raise RuntimeError(f'REFUSED: forbidden truth column(s) in blind_jobs.csv: {sorted(bad_cols)}')
    return manifest, jobs, P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')


def _init_worker(blind_dir_str: str, out_dir_str: str) -> None:
    global _W_CFG, _W_BLIND_DIR, _W_OUT_DIR
    _W_BLIND_DIR = pathlib.Path(blind_dir_str)
    _W_OUT_DIR = pathlib.Path(out_dir_str)
    _W_CFG = json.loads(P34.P22_CFG.read_text())
    _W_STAR_CACHE.clear()


def _load_star(sid: str) -> dict:
    if sid not in _W_STAR_CACHE:
        with np.load(_W_BLIND_DIR / 'stars' / f'{sid}.npz', allow_pickle=False) as z:
            _W_STAR_CACHE[sid] = {k: z[k].copy() for k in z.files}
    return _W_STAR_CACHE[sid]


def build_joint_data_from_blind(
    blind_dir: pathlib.Path,
    job: dict,
    star_data: dict | None = None,
) -> tuple[M19.JointData, dict]:
    sid = str(job['gaia_source_id'])
    oid_opaque = str(job['opaque_trial_id'])
    band = str(job['band'])
    mode = str(job['mode'])
    ra = float(job['gaia_ra'])
    dec = float(job['gaia_dec'])
    t0c = None if (job['t0_tcb'] == '' or pd.isna(job['t0_tcb'])) else int(float(job['t0_tcb']))
    te = None if (job['tE_days'] == '' or pd.isna(job['tE_days'])) else int(float(job['tE_days']))

    if star_data is None:
        with np.load(blind_dir / 'stars' / f'{sid}.npz', allow_pickle=False) as z:
            star_data = {k: z[k].copy() for k in z.files}

    with np.load(blind_dir / 'arrays' / f'{oid_opaque}.npz', allow_pickle=False) as z:
        bad_keys = set(z.files) & P34.FORBIDDEN_BLIND_KEYS
        if bad_keys:
            raise RuntimeError(f'REFUSED: forbidden key(s) in array {oid_opaque}.npz: {sorted(bad_keys)}')
        wa = z['wa'].copy()
        gp_f = z['gp_f'].copy()
        mjd_b = z[f'ztf_{band}_mjd'].copy()
        f_b = z[f'ztf_{band}_f'].copy()
        fe_b = z[f'ztf_{band}_fe'].copy()

    od_all, o_info = P34.normalize_and_calibrate_ztf_binned(
        mjd_b, f_b, fe_b, ra, dec,
        t0_ref=t0c if mode == 'WINDOW_3TE' else None,
        tE_ref=te if mode == 'WINDOW_3TE' else None,
    )
    if mode == 'WINDOW_3TE':
        od = od_all[np.abs(od_all['t'] - float(t0c)) <= 3.0 * float(te)].reset_index(drop=True)
        tag = f'P34_{job["field"]}_{band}_t0{t0c}_tE{te}'
    else:
        od = od_all
        tag = f'P34_{job["field"]}_{band}_FULL'

    e_agis = float(star_data['e_agis'][0])
    ga = pd.DataFrame({
        'transit_id': star_data['ga_tid'].astype(str),
        't': star_data['ta'],
        't_native': star_data['ga_t_native'],
        'w': wa,
        'sigma': star_data['ga_sigma'],
        'sin': star_data['ga_sin'],
        'cos': star_data['ga_cos'],
        'parallax_factor_al': star_data['ga_pf_al'],
        'parallax_factor_ac': star_data['ga_pf_ac'],
        'p_e': star_data['ga_pe'],
        'p_n': star_data['ga_pn'],
    })
    gp = pd.DataFrame({
        'transit_id': star_data['ga_tid'].astype(str),
        'g_obs_time': star_data['gp_t'],
        'g_flux': gp_f,
        'g_flux_error': star_data['gp_fe'],
        'p_e': star_data['gp_pe'],
        'p_n': star_data['gp_pn'],
    })
    nss_flag = str(job['nss_multiplicity_flag']).lower() in ('true', '1')
    jd = M19.build_joint_data(
        sid, tag, od, gp, ga,
        floor_f_gaia=P34.FLOOR_F_G,
        floor_a_gaia=P34.FLOOR_A_G,
        meta={
            'field': str(job['field']),
            'band': band,
            'f_frac_16as': float(job['f_frac_16as']),
            'ztf_oid': str(job['ztf_oid']),
            'gaia_ruwe': float(job['gaia_ruwe']),
            'gaia_aen_mas': float(job['gaia_aen_mas']),
            'nss_multiplicity_flag': nss_flag,
            'agis_source_excess_noise_mas': e_agis,
            'e_agis_mas': e_agis,
            'data_domain': 'SYNTHETIC_BLIND_PHASE34_V5',
        },
    )
    jd.streams[0].survey = 'ZTF_DR'
    jd.streams[0].band = band
    jd.ccd_df = pd.DataFrame({
        'transit_id': star_data['ga_tid'].astype(str),
        't': star_data['ta'],
        'sigma': star_data['ga_sigma'],
        'sin': star_data['ga_sin'],
        'cos': star_data['ga_cos'],
        'selected': np.ones(len(ga), dtype=bool),
        'agis': np.ones(len(ga), dtype=bool),
        'excess_noise': np.full(len(ga), e_agis, dtype=float),
    })
    o_info['n_ground_used'] = len(od)
    o_info['e_agis_mas'] = e_agis
    return jd, o_info


def _score_job(job: dict) -> dict:
    jk = str(job['job_key'])
    mode = str(job['mode'])
    ts = time.monotonic()
    try:
        star_data = _load_star(str(job['gaia_source_id']))
        jd, o_info = build_joint_data_from_blind(_W_BLIND_DIR, job, star_data=star_data)
        fits_dir = _W_OUT_DIR / 'fits'
        is_full = mode == 'FULL_BAND_CURVE'
        fit_path = fits_dir / (f'{jk}.npz' if is_full else f'_tmp_{jk}.npz')
        res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=_W_CFG, fit_path=fit_path)
        saved_fit = ''
        if is_full:
            saved_fit = f'fits/{jk}.npz' if fit_path.exists() else ''
        elif bool(res.get('candidate', False)) and fit_path.exists():
            kept = fits_dir / f'{jk}.npz'
            fit_path.replace(kept)
            saved_fit = f'fits/{jk}.npz'
        elif fit_path.exists():
            fit_path.unlink()
        t0_out = '' if (job['t0_tcb'] == '' or pd.isna(job['t0_tcb'])) else int(float(job['t0_tcb']))
        te_out = '' if (job['tE_days'] == '' or pd.isna(job['tE_days'])) else int(float(job['tE_days']))
        return {
            'job_key': jk,
            'base_job_key': str(job['base_job_key']),
            'opaque_trial_id': str(job['opaque_trial_id']),
            'field': str(job['field']),
            'gaia_source_id': str(job['gaia_source_id']),
            'ztf_oid': str(job['ztf_oid']),
            'band': str(job['band']),
            'mode': mode,
            't0_tcb': t0_out,
            'tE_days': te_out,
            'f_frac_16as': float(job['f_frac_16as']),
            'gaia_g_mag': float(job['gaia_g_mag']),
            'gaia_ruwe': float(job['gaia_ruwe']),
            'gaia_aen_mas': float(job['gaia_aen_mas']),
            'nss_multiplicity_flag': str(job['nss_multiplicity_flag']).lower() in ('true', '1'),
            'saved_fit': saved_fit,
            **o_info,
            **res,
            'runner_seconds': round(time.monotonic() - ts, 3),
            'data_domain': 'SYNTHETIC_BLIND_PHASE34_V5',
        }
    except Exception as exc:
        tmp_fit = _W_OUT_DIR / 'fits' / f'_tmp_{jk}.npz'
        if tmp_fit.exists():
            tmp_fit.unlink()
        t0_out = '' if (job['t0_tcb'] == '' or pd.isna(job['t0_tcb'])) else int(float(job['t0_tcb']))
        te_out = '' if (job['tE_days'] == '' or pd.isna(job['tE_days'])) else int(float(job['tE_days']))
        return {
            'job_key': jk,
            'base_job_key': str(job['base_job_key']),
            'opaque_trial_id': str(job['opaque_trial_id']),
            'field': str(job['field']),
            'gaia_source_id': str(job['gaia_source_id']),
            'ztf_oid': str(job['ztf_oid']),
            'band': str(job['band']),
            'mode': mode,
            't0_tcb': t0_out,
            'tE_days': te_out,
            'status': 'error',
            'candidate': False,
            'reject_stage': f'loader_error:{type(exc).__name__}:{exc}',
            'dchi2_joint_point': float('nan'),
            'saved_fit': '',
            'runner_seconds': round(time.monotonic() - ts, 3),
            'data_domain': 'SYNTHETIC_BLIND_PHASE34_V5',
        }


def run_shard(
    blind_dir: str | pathlib.Path,
    out_dir: str | pathlib.Path,
    field: str | None = None,
    workers: int = 4,
) -> dict:
    blind_dir = pathlib.Path(blind_dir)
    out_dir = pathlib.Path(out_dir)
    manifest, jobs, blind_lock_sha = assert_blind_directory(blind_dir)
    if field:
        jobs = jobs[jobs['field'].eq(field)].reset_index(drop=True)
        if jobs.empty:
            raise ValueError(f'No jobs for field={field}')

    rec_dir = out_dir / 'records'
    fits_dir = out_dir / 'fits'
    rec_dir.mkdir(parents=True, exist_ok=True)
    fits_dir.mkdir(parents=True, exist_ok=True)

    lock_meta = {
        'blind_input_lock_sha256': blind_lock_sha,
        'field': field or 'ALL',
        'n_jobs': len(jobs),
        'detector_config_sha256': manifest['detector_config_sha256'],
        'detector_code_sha256': manifest['detector_code_sha256'],
    }
    lock_file = out_dir / 'SHARD_INPUT_LOCK.json'
    if lock_file.exists():
        prev = json.loads(lock_file.read_text())
        if prev != lock_meta:
            raise RuntimeError(f'REFUSED: stale shard input lock mismatch: {prev} != {lock_meta}')
    else:
        lock_file.write_text(json.dumps(lock_meta, indent=2) + '\n')

    all_jobs = jobs.to_dict('records')
    # Fail fast if blind npz loading or JointData construction fails on the first job
    if all_jobs:
        build_joint_data_from_blind(blind_dir, all_jobs[0])
    cached = []
    todo = []
    for j in all_jobs:
        rp = rec_dir / f"{j['job_key']}.json"
        if rp.exists():
            cached.append(json.loads(rp.read_text()))
        else:
            todo.append(j)
    print(f'[SCORE {field or "ALL"}] cached={len(cached)} todo={len(todo)} total={len(all_jobs)}', flush=True)

    t0 = time.monotonic()
    done = len(cached)
    flags = sum(bool(r.get('candidate', False)) for r in cached)
    errs = sum(r.get('status') != 'evaluated' for r in cached)
    if todo:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(str(blind_dir), str(out_dir))) as ex:
            futs = [ex.submit(_score_job, j) for j in todo]
            for fut in as_completed(futs):
                rec = fut.result()
                rp = rec_dir / f"{rec['job_key']}.json"
                tmp = rp.with_suffix('.tmp')
                tmp.write_text(json.dumps(rec) + '\n')
                tmp.replace(rp)
                done += 1
                if rec.get('candidate'):
                    flags += 1
                if rec.get('status') != 'evaluated':
                    errs += 1
                if done % 50 == 0 or done == len(all_jobs):
                    print(
                        f'[SCORE {field or "ALL"}] {done}/{len(all_jobs)} '
                        f'(flags={flags}, errs={errs}, elapsed={time.monotonic()-t0:.1f}s)',
                        flush=True,
                    )

    summary = {
        **lock_meta,
        'completed_records': done,
        'flags': flags,
        'errors': errs,
        'elapsed_s': round(time.monotonic() - t0, 1),
        'environment': {
            'python': platform.python_version(),
            'numpy': np.__version__,
            'pandas': pd.__version__,
            'scipy': scipy.__version__,
            'openblas_num_threads': os.environ.get('OPENBLAS_NUM_THREADS', ''),
            'omp_num_threads': os.environ.get('OMP_NUM_THREADS', ''),
        },
    }
    (out_dir / 'shard_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2), flush=True)
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--blind-dir', required=True, type=pathlib.Path)
    ap.add_argument('--out', required=True, type=pathlib.Path)
    ap.add_argument('--field', default=None)
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    run_shard(args.blind_dir, args.out, field=args.field, workers=args.workers)
