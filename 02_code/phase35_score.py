"""Phase 35 Part A blind shard scorer (frozen Detector v5).

Scores Trial A (`synth_ref`) via Phase 34's synthetic loader and Trials B/C (`raw_csv`,
indistinguishable on disk) via the exact production `load_ztf_real_band` + `load_gaia_real_v5`
preprocessing (incl. AGIS fit and 5-sigma CCD residual clipping).
"""

from __future__ import annotations

import argparse
import json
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
import phase32_common as C32
import phase32_real_search as R32
import phase34_prepare as P34
import phase34_score as S34
import phase35_prepare as P35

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
    assert manifest['detector_config_sha256'] == P34.sha256_file(P35.P22_CFG), 'Detector config SHA mismatch!'
    assert manifest['detector_code_sha256'] == P34.sha256_file(pathlib.Path(__file__).with_name('phase30_detector.py')), 'Detector code SHA mismatch!'
    assert manifest.get('parity_ok') is True, 'Unchanged fixture parity check did not pass!'
    jobs = pd.read_csv(
        blind_dir / 'blind_jobs.csv',
        dtype={'job_key': str, 'base_job_key': str, 'opaque_trial_id': str, 'payload_kind': str,
               'gaia_source_id': str, 'ztf_oid': str, 't0_tcb': str, 'tE_days': str},
    )
    bad = set(jobs.columns) & P35.FORBIDDEN_BLIND_KEYS
    if bad:
        raise RuntimeError(f'REFUSED: forbidden truth column(s) in blind_jobs.csv: {sorted(bad)}')
    return manifest, jobs, P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')


def _init_worker(blind_dir_str: str, out_dir_str: str) -> None:
    global _W_CFG, _W_BLIND_DIR, _W_OUT_DIR
    _W_BLIND_DIR = pathlib.Path(blind_dir_str)
    _W_OUT_DIR = pathlib.Path(out_dir_str)
    _W_CFG = json.loads(P35.P22_CFG.read_text())
    _W_STAR_CACHE.clear()


def _load_star(sid: str) -> dict:
    if sid not in _W_STAR_CACHE:
        with np.load(_W_BLIND_DIR / 'stars' / f'{sid}.npz', allow_pickle=False) as z:
            _W_STAR_CACHE[sid] = {k: z[k].copy() for k in z.files}
    return _W_STAR_CACHE[sid]


def build_joint_data_raw_csv(blind_dir: pathlib.Path, job: dict) -> tuple[M19.JointData, dict]:
    """Exact production path from phase32_real_search.score_curve_task_p32 lines 153-191."""
    oid_opaque = str(job['opaque_trial_id'])
    rd = blind_dir / 'raw_trials' / oid_opaque
    field = str(job['field'])
    sid = str(job['gaia_source_id'])
    oid = str(job['ztf_oid'])
    band = str(job['band'])
    mode = str(job['mode'])
    ra = float(job['gaia_ra'])
    dec = float(job['gaia_dec'])
    f16 = float(job['f_frac_16as'])
    t0c = None if (job['t0_tcb'] == '' or pd.isna(job['t0_tcb'])) else int(float(job['t0_tcb']))
    te = None if (job['tE_days'] == '' or pd.isna(job['tE_days'])) else int(float(job['tE_days']))

    od_all, o_info = R32.load_ztf_real_band(
        rd / 'raw_ztf', field, sid, oid, band, ra, dec,
        t0_ref=t0c if mode == 'WINDOW_3TE' else None,
        tE_ref=te if mode == 'WINDOW_3TE' else None,
    )
    if mode == 'WINDOW_3TE':
        od = od_all[np.abs(od_all['t'] - t0c) <= 3.0 * te].reset_index(drop=True)
        tag = f'P35_{field}_{band}_t0{t0c}_tE{te}'
    else:
        od = od_all
        tag = f'P35_{field}_{band}_FULL'

    aa_path = C32.resolve_receipt_path(rd / 'raw_gaia', f'{field}_{sid}_gaia_al')
    pp_path = C32.resolve_receipt_path(rd / 'raw_gaia', f'{field}_{sid}_gaia_g')
    aa = pd.read_csv(aa_path, dtype={'source_id': str, 'transit_id': str})
    pp = pd.read_csv(pp_path, dtype={'source_id': str, 'transit_id': str})
    ga, gp, ccd, e_agis, n_agis, gstats = D30.load_gaia_real_v5(aa, pp, ra, dec)
    nss_flag = str(job['nss_multiplicity_flag']).lower() in ('true', '1')
    jd = M19.build_joint_data(
        sid, tag, od, gp, ga,
        floor_f_gaia=R32.FLOOR_F_G, floor_a_gaia=R32.FLOOR_A_G,
        meta={
            'field': field,
            'band': band,
            'f_frac_16as': f16,
            'ztf_oid': oid,
            'gaia_ruwe': float(job['gaia_ruwe']),
            'gaia_aen_mas': float(job['gaia_aen_mas']),
            'nss_multiplicity_flag': nss_flag,
            'agis_source_excess_noise_mas': e_agis,
            'e_agis_mas': e_agis,
            'n_agis_ccds': n_agis,
            'data_domain': 'REAL_BACKGROUND_INJECTION_PHASE35_PART_A',
        },
    )
    jd.streams[0].survey = 'ZTF_DR'
    jd.streams[0].band = band
    jd.ccd_df = ccd
    stats = {**o_info, **gstats, 'n_ground_used': len(od), 'e_agis_mas': e_agis}
    return jd, stats


def _score_job(job: dict) -> dict:
    jk = str(job['job_key'])
    mode = str(job['mode'])
    pkind = str(job['payload_kind'])
    t0_out = '' if (job['t0_tcb'] == '' or pd.isna(job['t0_tcb'])) else int(float(job['t0_tcb']))
    te_out = '' if (job['tE_days'] == '' or pd.isna(job['tE_days'])) else int(float(job['tE_days']))
    ts = time.monotonic()
    try:
        if pkind == 'synth_ref':
            jd, info = S34.build_joint_data_from_blind(_W_BLIND_DIR, job, star_data=_load_star(str(job['gaia_source_id'])))
        elif pkind == 'raw_csv':
            jd, info = build_joint_data_raw_csv(_W_BLIND_DIR, job)
        else:
            raise ValueError(f'Unknown payload_kind: {pkind}')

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
        return {
            'job_key': jk,
            'base_job_key': str(job['base_job_key']),
            'opaque_trial_id': str(job['opaque_trial_id']),
            'payload_kind': pkind,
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
            **info,
            **res,
            'runner_seconds': round(time.monotonic() - ts, 3),
            'data_domain': 'PHASE35_PART_A_BLIND',
        }
    except Exception as exc:
        tmp_fit = _W_OUT_DIR / 'fits' / f'_tmp_{jk}.npz'
        if tmp_fit.exists():
            tmp_fit.unlink()
        return {
            'job_key': jk,
            'base_job_key': str(job['base_job_key']),
            'opaque_trial_id': str(job['opaque_trial_id']),
            'payload_kind': pkind,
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
            'data_domain': 'PHASE35_PART_A_BLIND',
        }


def run_shard(
    blind_dir: str | pathlib.Path,
    out_dir: str | pathlib.Path,
    fields: list[str] | None = None,
    workers: int = 4,
) -> dict:
    blind_dir = pathlib.Path(blind_dir)
    out_dir = pathlib.Path(out_dir)
    manifest, jobs, blind_lock_sha = assert_blind_directory(blind_dir)
    if fields:
        jobs = jobs[jobs['field'].isin(fields)].reset_index(drop=True)
        if jobs.empty:
            raise ValueError(f'No jobs for fields={fields}')

    rec_dir = out_dir / 'records'
    (out_dir / 'fits').mkdir(parents=True, exist_ok=True)
    rec_dir.mkdir(parents=True, exist_ok=True)

    shard_label = ','.join(sorted(fields)) if fields else 'ALL'
    lock_meta = {
        'blind_input_lock_sha256': blind_lock_sha,
        'fields': shard_label,
        'n_jobs': len(jobs),
        'detector_config_sha256': manifest['detector_config_sha256'],
        'detector_code_sha256': manifest['detector_code_sha256'],
    }
    lock_file = out_dir / 'SHARD_INPUT_LOCK.json'
    if lock_file.exists():
        if json.loads(lock_file.read_text()) != lock_meta:
            raise RuntimeError('REFUSED: stale shard input lock mismatch')
    else:
        lock_file.write_text(json.dumps(lock_meta, indent=2) + '\n')

    all_jobs = jobs.to_dict('records')
    # Fail-fast preflight check on BOTH payload kinds before spawning workers
    for pk in ('synth_ref', 'raw_csv'):
        sub = [j for j in all_jobs if j['payload_kind'] == pk]
        if sub:
            if pk == 'synth_ref':
                S34.build_joint_data_from_blind(blind_dir, sub[0])
            else:
                build_joint_data_raw_csv(blind_dir, sub[0])

    cached = []
    todo = []
    for j in all_jobs:
        rp = rec_dir / f"{j['job_key']}.json"
        if rp.exists():
            cached.append(json.loads(rp.read_text()))
        else:
            todo.append(j)
    print(f'[SCORE-35A {shard_label}] cached={len(cached)} todo={len(todo)} total={len(all_jobs)}', flush=True)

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
                if done % 25 == 0 or done == len(all_jobs):
                    print(
                        f'[SCORE-35A {shard_label}] {done}/{len(all_jobs)} '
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
    ap.add_argument('--fields', default=None, help='Comma-separated fields')
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    flist = [x.strip() for x in args.fields.split(',') if x.strip()] if args.fields else None
    run_shard(args.blind_dir, args.out, fields=flist, workers=args.workers)
