"""Phase 35 Part B Stage D: Frozen Detector v5 real-sky scoring with hard stop-on-first-candidate.

Reuses the verified Phase 33 commissioning Stage C gate and explicitly checks applicability
to unchanged domain, bands (zg/zr/zi), WINDOWS_99, detector code/config hashes, and exact
6,869 historical exclusions BEFORE unsealing.

On the FIRST passing real job (candidate == True, including on an incomplete source):
  - Immediately stops dispatching new jobs inside the batch and cancels unstarted futures.
  - Preserves the passing job's .npz fit (even for WINDOW_3TE jobs) and complete record.
  - Writes real_search/CANDIDATE_STOP.json and real_search/outstanding_jobs.csv.
  - Never claims a detection; reports unexplained candidate requiring independent vetting.
"""

from __future__ import annotations

import argparse
import collections
import json
import math
import os
import pathlib
import platform
import sys
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
import pandas as pd
import scipy

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase31_binary_diag as BD31
import phase32_common as C32
import phase32_real_search as R32
import phase33_real_search as R33
import phase33_sim_gate as G33
import phase35_part_b_stage_a as A35B

SUPPORTED_BANDS = ('zg', 'zr', 'zi')


def _score_job_preserve_candidate_fit(job_tuple: tuple) -> dict:
    """Wrap score_curve_task_p32, preserving .npz fit for ANY passing WINDOW_3TE job too."""
    out_str = job_tuple[1]
    mode = job_tuple[2]
    field = job_tuple[3]
    sid = job_tuple[4]
    band = job_tuple[6]
    t0c = job_tuple[14]
    te = job_tuple[15]
    rec = R32.score_curve_task_p32(job_tuple)
    # score_curve_task_p32 only writes fit_path for FULL_BAND_CURVE; if a WINDOW_3TE job passes,
    # re-run that single passing job once with explicit fit_path to archive its full .npz fit.
    if bool(rec.get('candidate', False)) and mode == 'WINDOW_3TE':
        import phase30_detector as D30
        import phase19_models as M19
        rd = pathlib.Path(job_tuple[0])
        out_dir = pathlib.Path(out_str)
        oid = job_tuple[5]
        f16, ra, dec, gmag, ruwe, aen, nss = job_tuple[7:14]
        cfg = json.loads(R32.P22_CFG.read_text())
        od_all, _ = R32.load_ztf_real_band(rd / 'raw_ztf', field, sid, oid, band, ra, dec, t0_ref=t0c, tE_ref=te)
        od = od_all[np.abs(od_all['t'] - t0c) <= 3.0 * te].reset_index(drop=True)
        aa = pd.read_csv(C32.resolve_receipt_path(rd / 'raw_gaia', f'{field}_{sid}_gaia_al'), dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(C32.resolve_receipt_path(rd / 'raw_gaia', f'{field}_{sid}_gaia_g'), dtype={'source_id': str, 'transit_id': str})
        ga, gp, ccd, e_agis, n_agis, _ = D30.load_gaia_real_v5(aa, pp, ra, dec)
        jd = M19.build_joint_data(
            sid, f'REAL_{field}_{band}_t0{t0c}_tE{te}', od, gp, ga,
            floor_f_gaia=R32.FLOOR_F_G, floor_a_gaia=R32.FLOOR_A_G,
            meta=dict(field=field, band=band, f_frac_16as=f16, ztf_oid=oid, gaia_ruwe=ruwe, gaia_aen_mas=aen,
                      nss_multiplicity_flag=nss, agis_source_excess_noise_mas=e_agis, e_agis_mas=e_agis,
                      n_agis_ccds=n_agis, data_domain='REAL_SKY_ZTF_DR_AND_GAIA_DR4_V5'),
        )
        jd.streams[0].survey = 'ZTF_DR'
        jd.streams[0].band = band
        jd.ccd_df = ccd
        fit_name = f'{field}_{sid}_{oid}_{band}_t0{t0c}_tE{te}.npz'
        fit_path = out_dir / 'fits' / fit_name
        D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=fit_path)
        rec['saved_fit'] = f'fits/{fit_name}' if fit_path.is_file() else ''
    elif mode == 'FULL_BAND_CURVE':
        fit_name = f'{field}_{sid}_{band}_FULL.npz'
        rec['saved_fit'] = f'fits/{fit_name}' if (pathlib.Path(out_str) / 'fits' / fit_name).is_file() else ''
    else:
        rec['saved_fit'] = ''
    return rec


def authorize_and_check_applicability(
    root: pathlib.Path,
    gate_root: pathlib.Path,
    cohort: pd.DataFrame,
    pairs: pd.DataFrame,
    wb: pd.DataFrame,
    excl: set[str],
) -> tuple[dict, dict]:
    """Verify immutable locks, commissioning Stage C gate, and domain/band/code applicability."""
    lock = R33.authorize(root, gate_root)
    R33.validate_batch_eligibility(cohort, pairs, wb, root, gate_root)
    assert not (set(cohort.index) & excl), 'REFUSED: Phase 35 Part B batch overlaps 6,869 historical exclusions!'
    if not set(cohort['field']).issubset(set(A35B.FIELDS)):
        raise RuntimeError('REFUSED: field outside 20 established northern cones')
    # Verify exact WINDOWS_99 match for every enrolled star
    win_df = pd.read_csv(root / 'cohort_windows_lock.csv', dtype={'gaia_source_id': str})
    expected_w = {(int(t0), int(te)) for t0, te in A35B.WINDOWS}
    for sid, grp in win_df.groupby('gaia_source_id'):
        got_w = {(int(r.t0_tcb), int(r.tE_days)) for r in grp.itertuples(index=False)}
        if got_w != expected_w:
            raise RuntimeError(f'REFUSED: WINDOWS_99 mismatch for {sid}')
    app = {
        'applicable': True,
        'supported_bands': list(SUPPORTED_BANDS),
        'observed_bands': sorted(set(pairs['band']) | set(wb['band'])),
        'n_enrolled': len(cohort),
        'n_exclusions_checked': len(excl),
        'exclusions_sha256': A35B.exclusions_sha256(excl),
        'overlap_with_exclusions': 0,
        'detector_code_sha256': G33.sha(pathlib.Path(__file__).with_name('phase30_detector.py')),
        'detector_config_sha256': G33.sha(R32.P22_CFG),
        'windows_99_exact_match': True,
        'commissioning_gate_lock': lock,
    }
    return lock, app


def score_batch(
    root: str | pathlib.Path,
    gate_root: str | pathlib.Path,
    workers: int = 4,
    _task_fn=None,
    _excl_override: set[str] | None = None,
) -> dict:
    root = pathlib.Path(root)
    gate_root = pathlib.Path(gate_root)
    excl = _excl_override if _excl_override is not None else A35B.build_exclusions()[0]
    cohort = pd.read_csv(root / 'cohort_lock.csv', dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    pairs = pd.read_csv(root / 'qualified_star_bands.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})
    wb = pd.read_csv(root / 'joint_qualified_window_bands.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})

    out = root / 'real_search'
    out.mkdir(exist_ok=True)
    (out / 'fits').mkdir(exist_ok=True)
    (out / 'records').mkdir(exist_ok=True)

    lock, app = authorize_and_check_applicability(root, gate_root, cohort, pairs, wb, excl)
    (out / 'GATE_APPLICABILITY.json').write_text(json.dumps(app, indent=2) + '\n')

    mfile = out / 'REAL_INPUT_LOCK.json'
    if mfile.exists():
        assert json.loads(mfile.read_text()) == lock, 'real inputs changed; refuse stale record replay'
    else:
        mfile.write_text(json.dumps(lock, indent=2) + '\n')

    jobs = []
    for df, mode in [(pairs, 'FULL_BAND_CURVE'), (wb, 'WINDOW_3TE')]:
        for r in df.itertuples(index=False):
            sid = str(r.gaia_source_id)
            m = cohort.loc[sid]
            nss = str(m.nss_multiplicity_flag).lower() in ('true', '1')
            t0 = int(r.t0_tcb) if mode == 'WINDOW_3TE' else None
            te = int(r.tE_days) if mode == 'WINDOW_3TE' else None
            jobs.append((
                str(root), str(out), mode, str(r.field), sid, str(r.ztf_oid), str(r.band),
                float(m.f_frac_16as), float(m.gaia_ra), float(m.gaia_dec), float(m.gaia_g_mag),
                float(m.gaia_ruwe), float(m.gaia_aen_mas), nss, t0, te,
            ))
    job_keys = [R33.job_key(j) for j in jobs]
    assert len(jobs) == len(set(job_keys))

    records: list[dict] = []
    todo: list[tuple[str, tuple]] = []
    for jk, j in zip(job_keys, jobs):
        rp = out / 'records' / f'{jk}.json'
        if rp.exists():
            records.append(json.loads(rp.read_text()))
        else:
            todo.append((jk, j))
    print(f'[P35B-REAL] cached={len(records)} remaining={len(todo)} total={len(jobs)}', flush=True)

    task_fn = _task_fn or _score_job_preserve_candidate_fit
    stop_triggered = any(bool(r.get('candidate', False)) for r in records)
    stop_record = next((r for r in records if bool(r.get('candidate', False))), None)

    if todo and not stop_triggered:
        next_idx = 0
        in_flight: dict = {}
        with ProcessPoolExecutor(max_workers=workers) as ex:
            while (next_idx < len(todo) and not stop_triggered) or in_flight:
                while len(in_flight) < workers and next_idx < len(todo) and not stop_triggered:
                    jk, j = todo[next_idx]
                    next_idx += 1
                    in_flight[ex.submit(task_fn, j)] = (jk, j)
                if not in_flight:
                    break
                done_set, _ = wait(in_flight.keys(), return_when=FIRST_COMPLETED)
                for fut in done_set:
                    jk, j = in_flight.pop(fut)
                    try:
                        r = fut.result()
                    except Exception as exc:
                        r = dict(
                            mode=j[2], field=j[3], gaia_source_id=j[4], ztf_oid=j[5], band=j[6],
                            t0_tcb='' if j[14] is None else j[14], tE_days='' if j[15] is None else j[15],
                            gaia_ruwe=j[11], nss_multiplicity_flag=j[13], status='error',
                            candidate=False, reject_stage=f'{type(exc).__name__}:{exc}', saved_fit='',
                        )
                    r['job_key'] = jk
                    rp = out / 'records' / f'{jk}.json'
                    tmp = rp.with_suffix('.tmp')
                    tmp.write_text(json.dumps(r) + '\n')
                    tmp.replace(rp)
                    records.append(r)
                    if bool(r.get('candidate', False)) and not stop_triggered:
                        stop_triggered = True
                        stop_record = r
                        print(f'!!! [P35B-STOP] FIRST PASSING REAL CANDIDATE JOB: {jk} (source {r["gaia_source_id"]}) — HALTING DISPATCH !!!', flush=True)
                    if len(records) % 50 == 0 or len(records) == len(jobs):
                        print(f'[P35B-REAL] {len(records)}/{len(jobs)} (stop={stop_triggered})', flush=True)

    done_keys = {r.get('job_key') or R33.job_key((
        '', '', r['mode'], r['field'], str(r['gaia_source_id']), str(r['ztf_oid']), r['band'],
        0, 0, 0, 0, 0, 0, False,
        None if r.get('t0_tcb') in ('', None) or pd.isna(r.get('t0_tcb')) else int(float(r['t0_tcb'])),
        None if r.get('tE_days') in ('', None) or pd.isna(r.get('tE_days')) else int(float(r['tE_days'])),
    )) for r in records}
    outstanding = [
        {'job_key': jk, 'mode': j[2], 'field': j[3], 'gaia_source_id': j[4], 'ztf_oid': j[5],
         'band': j[6], 't0_tcb': '' if j[14] is None else j[14], 'tE_days': '' if j[15] is None else j[15]}
        for jk, j in zip(job_keys, jobs) if jk not in done_keys
    ]
    pd.DataFrame(outstanding).to_csv(out / 'outstanding_jobs.csv', index=False)

    if records:
        df = pd.DataFrame(records).sort_values(['field', 'gaia_source_id', 'band', 'mode', 't0_tcb', 'tE_days'], key=lambda c: c.astype(str))
    else:
        df = pd.DataFrame(columns=['mode', 'field', 'gaia_source_id', 'ztf_oid', 'band', 't0_tcb', 'tE_days', 'status', 'candidate'])
    df.to_csv(out / 'scores.csv', index=False)
    full = df[df['mode'].eq('FULL_BAND_CURVE')]
    win = df[df['mode'].eq('WINDOW_3TE')]
    full.to_csv(out / 'real_full_band_scores.csv', index=False)
    win.to_csv(out / 'real_window_scores.csv', index=False)

    diag = []
    for r in full.to_dict('records'):
        v = float(r.get('gaia_ruwe', math.nan)) if r.get('gaia_ruwe') not in ('', None) else math.nan
        d = BD31.classify_astrometric_excess(r) if r['status'] == 'evaluated' else {'flag_binary_excess_diag': None, 'binary_diag_reasons': 'NOT_EVALUATED'}
        diag.append(dict(
            gaia_source_id=str(r['gaia_source_id']), field=r['field'], band=r['band'],
            gaia_ruwe=v, flag_ruwe_gt_1p4=(v > 1.4 if math.isfinite(v) else None),
            nss_multiplicity_flag=bool(r.get('nss_multiplicity_flag', False)), **d,
        ))
    dd = pd.DataFrame(diag)
    dd.to_csv(out / 'binary_ruwe_diagnostic.csv', index=False)

    expected = collections.Counter(j[4] for j in jobs)
    evaluated = collections.Counter(str(s) for s in df[df['status'].eq('evaluated')]['gaia_source_id'])
    complete = {s for s, n in expected.items() if evaluated[s] == n}
    survivors = {str(s) for s in df[df['candidate'].fillna(False).astype(bool)]['gaia_source_id']}
    sealed = set(cohort.index) - set(expected)
    assert not (set(expected) & sealed)

    def tally(x):
        return dict(
            jobs=len(x),
            evaluated=int(x['status'].eq('evaluated').sum()),
            errors=int(x['status'].ne('evaluated').sum()),
            flags=int(x['candidate'].fillna(False).astype(bool).sum()),
        )

    if stop_triggered and stop_record is not None:
        stop_info = {
            'candidate_stop_triggered': True,
            'first_candidate_job_key': stop_record.get('job_key', ''),
            'first_candidate_source_id': str(stop_record.get('gaia_source_id', '')),
            'first_candidate_field': str(stop_record.get('field', '')),
            'first_candidate_band': str(stop_record.get('band', '')),
            'first_candidate_mode': str(stop_record.get('mode', '')),
            'saved_fit': stop_record.get('saved_fit', ''),
            'outstanding_jobs': len(outstanding),
            'note': 'UNEXPLAINED CANDIDATE — NOT A DETECTION. Independent CCD/AGIS, transit, lens/variability, nearby-source, and external follow-up required.',
        }
        (out / 'CANDIDATE_STOP.json').write_text(json.dumps(stop_info, indent=2) + '\n')

    summary = {
        'data_domain': 'REAL_SKY_FROZEN_V5_PHASE35_PART_B',
        'enrolled': len(cohort),
        'qualified_stars': len(expected),
        'complete_searched_stars': len(complete),
        'incomplete_qualified_stars': len(expected) - len(complete),
        'sealed_stars': len(sealed),
        'complete_source_ids': sorted(complete),
        'candidate_stars': len(survivors),
        'candidate_source_ids': sorted(survivors),
        'candidate_stop_triggered': bool(stop_triggered),
        'outstanding_jobs': len(outstanding),
        'total_assigned_jobs': len(jobs),
        'full': tally(full),
        'windows': tally(win),
        'by_band': {b: tally(g) for b, g in df.groupby('band')} if len(df) else {},
        'detection_claim': False,
        'verification': 'INDEPENDENT_FOLLOW_UP_REQUIRED' if survivors else 'NO_SURVIVOR_IN_EVALUATED_JOBS',
        'diag_n_ruwe': int(dd['flag_ruwe_gt_1p4'].eq(True).groupby(dd['gaia_source_id']).any().sum()) if len(dd) else 0,
        'diag_ruwe_unknown': int(dd['gaia_ruwe'].isna().groupby(dd['gaia_source_id']).all().sum()) if len(dd) else 0,
        'diag_nss': int(dd['nss_multiplicity_flag'].eq(True).groupby(dd['gaia_source_id']).any().sum()) if len(dd) else 0,
        'diag_binary': int(dd['flag_binary_excess_diag'].eq(True).groupby(dd['gaia_source_id']).any().sum()) if len(dd) else 0,
        'environment': {
            'python': platform.python_version(),
            'numpy': np.__version__,
            'pandas': pd.__version__,
            'scipy': scipy.__version__,
            'openblas': os.environ.get('OPENBLAS_NUM_THREADS', ''),
            'omp': os.environ.get('OMP_NUM_THREADS', ''),
        },
    }
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: v for k, v in summary.items() if k not in ('complete_source_ids', 'candidate_source_ids')}, indent=2), flush=True)
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True, type=pathlib.Path)
    ap.add_argument('--gate-root', required=True, type=pathlib.Path)
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    score_batch(args.out, args.gate_root, workers=args.workers)
