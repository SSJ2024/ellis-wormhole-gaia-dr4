"""Phase 32 Stage D: Conditional one-shot ZTF DR (zg/zr/zi) + Gaia DR4 real-data search (frozen Detector v5).

ONLY executes if Phase 32 STAGE_A_LOCK, STAGE_B_LOCK, SIM_LOCK ALL verify AND
sim_gate/summary.json has real_data_unseal_allowed == True.

Scores:
  1. ALL unique qualified (source_id, band) FULL_BAND_CURVE pairs (zg/zr/zi separately, single primary oid).
  2. ALL unique qualified (source_id, band, t0_tcb, tE_days) locked +/-3*tE window-bands.
Also runs non-gating secondary diagnostics:
  - Catalog Gaia DR4 `ruwe`, `astrometric_excess_noise`, and `nss_multiplicity` cross-tabulated
    against `phase31_binary_diag.classify_astrometric_excess` across all full-band curves.
  - Legacy Detector v4 replay on candidates, dchi2_joint_point >= 10, top-10 dchi2_joint_point,
    and top-5 null_red_chi2_AL.
  - Combined multi-survey exact one-sided 95% IID UB with Phase 31 (N_P31 = 115 ASAS-SN V3 isolated stars).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import pathlib
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
import scipy

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase19_ephem as E19
import phase19_models as M19
import phase22_detector as D22
import phase28_stage_b as B28
import phase30_detector as D30
import phase30_real_search as R30
import phase31_binary_diag as BD31
import phase32_common as C32

P22_CFG = R30.P22_CFG
FLOOR_F_OPT = 0.005
FLOOR_F_G = R30.FLOOR_F_G
FLOOR_A_G = R30.FLOOR_A_G


def load_ztf_real_band(
    raw_ztf_dir: str | pathlib.Path,
    field: str,
    sid: str,
    oid: str,
    band: str,
    ra: float,
    dec: float,
    t0_ref: int | None = None,
    tE_ref: int | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Load real ZTF DR photometry for ONE Stage-B-locked (source_id, oid, band) curve."""
    path = C32.resolve_receipt_path(raw_ztf_dir, f'{field}_{sid}_ztf')
    text = path.read_bytes().decode('utf-8-sig', 'replace')
    body = [ln for ln in text.splitlines() if ln and not ln.startswith('#')]
    rows = []
    for r in csv.DictReader(body):
        if r['filtercode'].strip() != band or r['oid'].strip() != oid:
            continue
        try:
            cf = int(float(r['catflags']))
            mjd = float(r['mjd'])
            mag = float(r['mag'])
            me = float(r['magerr'])
        except (ValueError, TypeError):
            continue
        if cf != 0:
            continue
        if not (math.isfinite(mjd) and math.isfinite(mag) and math.isfinite(me)):
            continue
        if not (0.0 < me < 1.0):
            continue
        rows.append((mjd, mag, me))
    if len(rows) < 20:
        raise ValueError(f'Too few clean ZTF rows for {field}_{sid}_{band}_{oid}: {len(rows)}')

    df = (
        pd.DataFrame(rows, columns=['mjd', 'mag', 'mag_err'])
        .sort_values(['mjd', 'mag_err'])
        .drop_duplicates(subset=['mjd'], keep='first')
        .sort_values('mjd')
        .reset_index(drop=True)
    )
    mag_med = float(np.median(df['mag'].to_numpy(float)))
    f_raw = 10.0 ** (-0.4 * (df['mag'].to_numpy(float) - mag_med))
    fe_raw = f_raw * E19.LN10_OVER_2P5 * df['mag_err'].to_numpy(float)
    mjd_raw = df['mjd'].to_numpy(float)

    # 0.5-day inverse-variance binning (matching Phase 19/29/30/31 convention)
    bins = np.floor(mjd_raw * 2.0).astype(np.int64)
    mjd_b, f_b, fe_b = [], [], []
    for b_id in np.unique(bins):
        m = bins == b_id
        w = 1.0 / (fe_raw[m] ** 2)
        mjd_b.append(float(np.sum(mjd_raw[m] * w) / np.sum(w)))
        f_b.append(float(np.sum(f_raw[m] * w) / np.sum(w)))
        fe_b.append(float(np.sqrt(1.0 / np.sum(w))))
    mjd_arr = np.asarray(mjd_b, dtype=float)
    f_arr = np.asarray(f_b, dtype=float)
    fe_arr = np.asarray(fe_b, dtype=float)
    t_arr = mjd_arr - 55197.0

    if t0_ref is not None and tE_ref is not None:
        out_m = np.abs(t_arr - float(t0_ref)) > float(tE_ref)
        f_ref = float(np.median(f_arr[out_m])) if int(out_m.sum()) >= 20 else float(np.median(f_arr))
    else:
        f_ref = float(np.median(f_arr))
    f_rel = f_arr / f_ref
    fe_rel = np.hypot(fe_arr / f_ref, FLOOR_F_OPT * np.maximum(f_rel, 1.0))

    k_p2p, n_pairs = E19.p2p_norm_mad(t_arr, f_rel, fe_rel, max_dt_d=5.0, min_pairs=15)
    mad_scale = float(np.clip(max(1.0, k_p2p), 1.0, 20.0)) if np.isfinite(k_p2p) else 1.0
    fe_cal = fe_rel * mad_scale

    # Exact Gaia TCB days passed to earth_parallax_en (do NOT add JD_GAIA_EPOCH!)
    pe, pn = E19.earth_parallax_en(t_arr, ra, dec, observer_au_scale=1.0)
    od = pd.DataFrame({
        'hjd': mjd_arr + 2400000.5,
        't': t_arr,
        'flux': f_rel,
        'flux_err': fe_cal,
        'p_e': pe,
        'p_n': pn,
    })
    return od, {
        'n_raw_clean': len(df),
        'n_binned': len(od),
        'mag_med': round(mag_med, 4),
        'k_p2p': k_p2p,
        'n_p2p_pairs': n_pairs,
        'mad_scale': mad_scale,
    }


def score_curve_task_p32(args: tuple) -> dict:
    rd_str, out_str, task_type, field, sid, oid, band, f16, ra, dec, gmag, ruwe, aen, nss_flag, t0c, te = args
    rd = pathlib.Path(rd_str)
    out_dir = pathlib.Path(out_str)
    cfg = json.loads(P22_CFG.read_text())
    try:
        od_all, o_info = load_ztf_real_band(
            rd / 'raw_ztf', field, sid, oid, band, ra, dec,
            t0_ref=t0c if task_type == 'WINDOW_3TE' else None,
            tE_ref=te if task_type == 'WINDOW_3TE' else None,
        )
        if task_type == 'WINDOW_3TE':
            od = od_all[np.abs(od_all['t'] - t0c) <= 3.0 * te].reset_index(drop=True)
            tag = f'REAL_{field}_{band}_t0{t0c}_tE{te}'
            fit_name = f'{field}_{sid}_{band}_t0{t0c}_tE{te}.npz'
        else:
            od = od_all
            tag = f'REAL_{field}_{band}_FULL'
            fit_name = f'{field}_{sid}_{band}_FULL.npz'

        aa_path = C32.resolve_receipt_path(rd / 'raw_gaia', f'{field}_{sid}_gaia_al')
        pp_path = C32.resolve_receipt_path(rd / 'raw_gaia', f'{field}_{sid}_gaia_g')
        aa = pd.read_csv(aa_path, dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(pp_path, dtype={'source_id': str, 'transit_id': str})
        ga, gp, ccd, e_agis, n_agis, gstats = D30.load_gaia_real_v5(aa, pp, ra, dec)
        jd = M19.build_joint_data(
            sid, tag, od, gp, ga,
            floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
            meta={
                'field': field,
                'band': band,
                'f_frac_16as': f16,
                'ztf_oid': oid,
                'gaia_ruwe': ruwe,
                'gaia_aen_mas': aen,
                'nss_multiplicity_flag': nss_flag,
                'agis_source_excess_noise_mas': e_agis,
                'e_agis_mas': e_agis,
                'n_agis_ccds': n_agis,
                'data_domain': 'REAL_SKY_ZTF_DR_AND_GAIA_DR4_V5',
            },
        )
        jd.streams[0].survey = 'ZTF_DR'
        jd.streams[0].band = band
        jd.ccd_df = ccd
        fit_path = (out_dir / 'fits' / fit_name) if (task_type == 'FULL_BAND_CURVE') else None
        ts = time.monotonic()
        res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=fit_path)
        return {
            'mode': task_type,
            'field': field,
            'gaia_source_id': sid,
            'ztf_oid': oid,
            'band': band,
            't0_tcb': '' if t0c is None else t0c,
            'tE_days': '' if te is None else te,
            'f_frac_16as': f16,
            'gaia_g_mag': gmag,
            'gaia_ruwe': ruwe,
            'gaia_aen_mas': aen,
            'nss_multiplicity_flag': nss_flag,
            'n_ground_used': len(od),
            **o_info,
            **gstats,
            **res,
            'runner_seconds': round(time.monotonic() - ts, 3),
            'data_domain': 'REAL_SKY_ZTF_DR_AND_GAIA_DR4_V5',
        }
    except (ValueError, TypeError, KeyError, FileNotFoundError, RuntimeError, ZeroDivisionError) as exc:
        return {
            'mode': task_type,
            'field': field,
            'gaia_source_id': sid,
            'ztf_oid': oid,
            'band': band,
            't0_tcb': '' if t0c is None else t0c,
            'tE_days': '' if te is None else te,
            'f_frac_16as': f16,
            'gaia_g_mag': gmag,
            'gaia_ruwe': ruwe,
            'gaia_aen_mas': aen,
            'nss_multiplicity_flag': nss_flag,
            'status': 'error',
            'candidate': False,
            'reject_stage': f'loader_error:{exc}',
            'dchi2_joint_point': float('nan'),
            'data_domain': 'REAL_SKY_ZTF_DR_AND_GAIA_DR4_V5',
        }


def run(
    p32_dir: str | pathlib.Path,
    p31_dir: str | pathlib.Path,
    workers: int = 4,
    max_new_win: int | None = None,
) -> dict | None:
    p32_path = pathlib.Path(p32_dir)
    p31_path = pathlib.Path(p31_dir)
    B28.verify_sha_lock(p32_path, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(p32_path, 'STAGE_B_LOCK.sha256')
    B28.verify_sha_lock(p32_path / 'sim_gate', 'SIM_LOCK.sha256')
    sim_summary = json.loads((p32_path / 'sim_gate' / 'summary.json').read_text())
    if not sim_summary.get('real_data_unseal_allowed'):
        raise RuntimeError('REFUSED: Phase 32 Stage C validation gate did not authorize unsealing!')

    p31_summary = json.loads((p31_path / 'real_search' / 'summary.json').read_text())
    n_p31_stars = int(p31_summary['total_unique_stars_scored'])
    n_p31_cands = int(p31_summary['candidate_stars_total'])

    out_dir = p32_path / 'real_search'
    (out_dir / 'fits').mkdir(parents=True, exist_ok=True)
    rec_full_dir = out_dir / 'records_full'
    rec_win_dir = out_dir / 'records_win'
    rec_full_dir.mkdir(parents=True, exist_ok=True)
    rec_win_dir.mkdir(parents=True, exist_ok=True)

    cohort = pd.read_csv(p32_path / 'cohort_lock.csv', dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    pairs_df = pd.read_csv(p32_path / 'qualified_star_bands.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})
    wb_df = pd.read_csv(p32_path / 'joint_qualified_window_bands.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})

    assert (pairs_df['f_frac_16as'] >= 0.80).all()
    assert (wb_df['f_frac_16as'] >= 0.80).all()

    qual_sids = sorted(set(pairs_df['gaia_source_id']))
    sealed_sids = sorted(set(cohort.index) - set(qual_sids))

    full_jobs = []
    for r in pairs_df.itertuples(index=False):
        field = str(r.field)
        sid = str(r.gaia_source_id)
        oid = str(r.ztf_oid)
        band = str(r.band)
        f16 = float(r.f_frac_16as)
        m = cohort.loc[sid]
        ruwe = float(m['gaia_ruwe']) if pd.notna(m['gaia_ruwe']) and str(m['gaia_ruwe']) != '' else float('nan')
        aen = float(m['gaia_aen_mas']) if pd.notna(m['gaia_aen_mas']) and str(m['gaia_aen_mas']) != '' else float('nan')
        nss_flag = str(m['nss_multiplicity_flag']).lower() in ('true', '1')
        full_jobs.append((
            str(p32_path), str(out_dir), 'FULL_BAND_CURVE', field, sid, oid, band, f16,
            float(m['gaia_ra']), float(m['gaia_dec']), float(m['gaia_g_mag']),
            ruwe, aen, nss_flag, None, None,
        ))

    win_jobs = []
    for r in wb_df.itertuples(index=False):
        field = str(r.field)
        sid = str(r.gaia_source_id)
        oid = str(r.ztf_oid)
        band = str(r.band)
        t0c = int(r.t0_tcb)
        te = int(r.tE_days)
        f16 = float(r.f_frac_16as)
        m = cohort.loc[sid]
        ruwe = float(m['gaia_ruwe']) if pd.notna(m['gaia_ruwe']) and str(m['gaia_ruwe']) != '' else float('nan')
        aen = float(m['gaia_aen_mas']) if pd.notna(m['gaia_aen_mas']) and str(m['gaia_aen_mas']) != '' else float('nan')
        nss_flag = str(m['nss_multiplicity_flag']).lower() in ('true', '1')
        win_jobs.append((
            str(p32_path), str(out_dir), 'WINDOW_3TE', field, sid, oid, band, f16,
            float(m['gaia_ra']), float(m['gaia_dec']), float(m['gaia_g_mag']),
            ruwe, aen, nss_flag, t0c, te,
        ))

    print(
        f'[REAL-32D] Qualified isolated ZTF+Gaia stars: {len(qual_sids)}/{len(cohort)} '
        f'(sealed={len(sealed_sids)}) | {len(full_jobs)} full-band curves + {len(win_jobs)} window-bands.',
        flush=True,
    )

    t_start = time.monotonic()
    full_records = []
    todo_full = []
    for j in full_jobs:
        field, sid, band = j[3], j[4], j[6]
        rp = rec_full_dir / f'{field}_{sid}_{band}_FULL.json'
        if rp.exists():
            full_records.append(json.loads(rp.read_text()))
        else:
            todo_full.append(j)
    print(f'[REAL-FULL] cached={len(full_records)}/{len(full_jobs)}, todo={len(todo_full)}', flush=True)
    if todo_full:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(score_curve_task_p32, j) for j in todo_full]
            for i, f in enumerate(as_completed(futs), 1):
                rec = f.result()
                rp = rec_full_dir / f"{rec['field']}_{rec['gaia_source_id']}_{rec['band']}_FULL.json"
                rp.write_text(json.dumps(rec) + '\n')
                full_records.append(rec)
                if i % 30 == 0 or i == len(todo_full):
                    print(f'[REAL-FULL] {i}/{len(todo_full)} new (total {len(full_records)}/{len(full_jobs)}, {time.monotonic() - t_start:.1f}s)', flush=True)

    win_records = []
    todo_win = []
    for j in win_jobs:
        field, sid, band, t0c, te = j[3], j[4], j[6], j[14], j[15]
        rp = rec_win_dir / f'{field}_{sid}_{band}_t0{t0c}_tE{te}.json'
        if rp.exists():
            win_records.append(json.loads(rp.read_text()))
        else:
            todo_win.append(j)
    print(f'[REAL-WIN] cached={len(win_records)}/{len(win_jobs)}, todo={len(todo_win)}', flush=True)
    if max_new_win is not None:
        todo_win = todo_win[:max_new_win]
    if todo_win:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(score_curve_task_p32, j) for j in todo_win]
            for i, f in enumerate(as_completed(futs), 1):
                rec = f.result()
                rp = rec_win_dir / f"{rec['field']}_{rec['gaia_source_id']}_{rec['band']}_t0{rec['t0_tcb']}_tE{rec['tE_days']}.json"
                rp.write_text(json.dumps(rec) + '\n')
                win_records.append(rec)
                if i % 60 == 0 or i == len(todo_win):
                    print(f'[REAL-WIN] {i}/{len(todo_win)} new (total {len(win_records)}/{len(win_jobs)}, {time.monotonic() - t_start:.1f}s)', flush=True)

    if len(full_records) < len(full_jobs) or len(win_records) < len(win_jobs):
        print(
            f'[REAL-32D] Checkpoint saved: full={len(full_records)}/{len(full_jobs)}, '
            f'win={len(win_records)}/{len(win_jobs)}. Re-run to finish.',
            flush=True,
        )
        return None

    df_full = pd.DataFrame(full_records).sort_values(['field', 'gaia_source_id', 'band']).reset_index(drop=True)
    df_win = pd.DataFrame(win_records).sort_values(['field', 'gaia_source_id', 'band', 't0_tcb', 'tE_days']).reset_index(drop=True)
    df_full.to_csv(out_dir / 'real_full_band_scores.csv', index=False)
    df_win.to_csv(out_dir / 'real_window_scores.csv', index=False)

    # 1. Secondary diagnostic: catalog RUWE / NSS multiplicity vs offline phase31_binary_diag
    bdiag_rows = []
    for r in df_full.to_dict('records'):
        d = BD31.classify_astrometric_excess(r)
        ruwe_v = float(r.get('gaia_ruwe', math.nan))
        aen_v = float(r.get('gaia_aen_mas', math.nan))
        nss_v = bool(r.get('nss_multiplicity_flag', False))
        flag_ruwe = bool(math.isfinite(ruwe_v) and ruwe_v > 1.4)
        bdiag_rows.append({
            'field': r['field'],
            'gaia_source_id': r['gaia_source_id'],
            'band': r['band'],
            'gaia_g_mag': r['gaia_g_mag'],
            'f_frac_16as': r['f_frac_16as'],
            'gaia_ruwe': ruwe_v,
            'gaia_aen_mas': aen_v,
            'nss_multiplicity_flag': nss_v,
            'flag_ruwe_gt_1p4': flag_ruwe,
            'n_AL': r.get('n_AL', 0),
            'e_agis_mas': r.get('e_agis_mas', 0.0),
            'null_chi2_AL': r.get('null_chi2_AL', math.nan),
            'dchi2_AL_null': r.get('dchi2_AL_null', math.nan),
            'dchi2_ground_null': r.get('dchi2_ground_null', math.nan),
            'dchi2_G_null': r.get('dchi2_G_null', math.nan),
            'dchi2_joint_point': r.get('dchi2_joint_point', math.nan),
            'ellis_tE': r.get('ellis_tE', math.nan),
            'point_tE': r.get('point_tE', math.nan),
            'candidate': bool(r.get('candidate', False)),
            'reject_stage': r.get('reject_stage', ''),
            **d,
        })
    df_bdiag = pd.DataFrame(bdiag_rows).sort_values('null_red_chi2_AL', ascending=False).reset_index(drop=True)
    df_bdiag.to_csv(out_dir / 'binary_ruwe_diagnostic.csv', index=False)

    # Star-level RUWE vs P31 binary-excess agreement matrix
    st_grp = df_bdiag.groupby('gaia_source_id').agg(
        flag_ruwe=('flag_ruwe_gt_1p4', 'any'),
        flag_nss=('nss_multiplicity_flag', 'any'),
        flag_p31=('flag_binary_excess_diag', 'any'),
        max_null_red_al=('null_red_chi2_AL', 'max'),
        ruwe=('gaia_ruwe', 'first'),
    )
    tp = int((st_grp['flag_ruwe'] & st_grp['flag_p31']).sum())
    fp = int((~st_grp['flag_ruwe'] & st_grp['flag_p31']).sum())
    fn = int((st_grp['flag_ruwe'] & ~st_grp['flag_p31']).sum())
    tn = int((~st_grp['flag_ruwe'] & ~st_grp['flag_p31']).sum())

    # 2. Secondary diagnostic: legacy Detector v4 replay
    cand_or_hi = df_full[(df_full['candidate'] == True) | (df_full['dchi2_joint_point'] >= 10.0)]
    top10 = df_full.sort_values('dchi2_joint_point', ascending=False).head(10)
    top5_al = df_bdiag.head(5)[['field', 'gaia_source_id', 'band']]
    diag_keys = sorted({
        (str(r.field), str(r.gaia_source_id), str(r.band))
        for r in pd.concat([
            cand_or_hi[['field', 'gaia_source_id', 'band']],
            top10[['field', 'gaia_source_id', 'band']],
            top5_al,
        ]).itertuples(index=False)
    })
    cfg = json.loads(P22_CFG.read_text())
    diag_rows = []
    for field, sid, band in diag_keys:
        m = cohort.loc[sid]
        ra, dec = float(m['gaia_ra']), float(m['gaia_dec'])
        v5r = df_full[(df_full['gaia_source_id'] == sid) & (df_full['band'] == band)].iloc[0]
        bdr = df_bdiag[(df_bdiag['gaia_source_id'] == sid) & (df_bdiag['band'] == band)].iloc[0]
        od, _ = load_ztf_real_band(p32_path / 'raw_ztf', field, sid, str(v5r['ztf_oid']), band, ra, dec)
        aa = pd.read_csv(C32.resolve_receipt_path(p32_path / 'raw_gaia', f'{field}_{sid}_gaia_al'), dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(C32.resolve_receipt_path(p32_path / 'raw_gaia', f'{field}_{sid}_gaia_g'), dtype={'source_id': str, 'transit_id': str})
        ga4, gp4, ccd4, e4, n4 = R30.load_gaia_legacy_v4_from_df(aa, pp, ra, dec)
        jd4 = M19.build_joint_data(
            sid, f'V4DIAG_{field}_{band}', od, gp4, ga4,
            floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
            meta={'agis_source_excess_noise_mas': e4, 'e_agis_mas': e4, 'n_agis_ccds': n4},
        )
        jd4.streams[0].survey = 'ZTF_DR'
        jd4.streams[0].band = band
        jd4.ccd_df = ccd4
        r4 = D22.screen_joint_v4(jd4, delta_chi2_min=25.0, cfg=cfg)
        diag_rows.append({
            'field': field,
            'gaia_source_id': sid,
            'band': band,
            'gaia_g_mag': float(m['gaia_g_mag']),
            'gaia_ruwe': float(bdr['gaia_ruwe']),
            'f_frac_16as': float(v5r['f_frac_16as']),
            'n_ga_v4': len(ga4),
            'n_ga_v5': int(v5r['n_AL']),
            'v4_null_chi2_AL': round(float(r4['null_chi2_AL']), 3),
            'v5_null_chi2_AL': round(float(v5r['null_chi2_AL']), 3),
            'v4_dchi2_AL_null': round(float(r4['dchi2_AL_null']), 3),
            'v5_dchi2_AL_null': round(float(v5r['dchi2_AL_null']), 3),
            'v4_dchi2_G_null': round(float(r4['dchi2_G_null']), 3),
            'v5_dchi2_G_null': round(float(v5r['dchi2_G_null']), 3),
            'v4_dchi2_grd_null': round(float(r4['dchi2_ground_null']), 3),
            'v5_dchi2_grd_null': round(float(v5r['dchi2_ground_null']), 3),
            'v4_dchi2_joint_pt': round(float(r4['dchi2_joint_point']), 3),
            'v5_dchi2_joint_pt': round(float(v5r['dchi2_joint_point']), 3),
            'v4_candidate': bool(r4['candidate']),
            'v5_candidate': bool(v5r['candidate']),
            'v4_reject': str(r4['reject_stage']),
            'v5_reject': str(v5r['reject_stage']),
            'binary_diag_reasons': str(bdr['binary_diag_reasons']),
        })
    pd.DataFrame(diag_rows).to_csv(out_dir / 'v4_diagnostic_comparison.csv', index=False)

    cand_stars_p32 = sorted(set(df_full[df_full['candidate']]['gaia_source_id']) | set(df_win[df_win['candidate']]['gaia_source_id']))
    n_comb = n_p31_stars + len(qual_sids)
    n_comb_cands = n_p31_cands + len(cand_stars_p32)
    ub95_p32 = C32.exact_one_sided_95_ub(len(qual_sids)) if not cand_stars_p32 else None
    ub95_comb = C32.exact_one_sided_95_ub(n_comb) if n_comb_cands == 0 else None

    summary = {
        'data_domain': 'REAL_SKY_ZTF_DR_AND_GAIA_DR4_WINDOWS_99_ONE_SHOT_FROZEN_V5',
        'environment': {
            'python': platform.python_version(),
            'platform': platform.platform(),
            'numpy': np.__version__,
            'pandas': pd.__version__,
            'scipy': scipy.__version__,
            'openblas_num_threads': os.environ.get('OPENBLAS_NUM_THREADS', ''),
            'omp_num_threads': os.environ.get('OMP_NUM_THREADS', ''),
        },
        'detector': 'phase30_detector.screen_joint_v5 (GDR4 NSS cf in {0,8192}, n_ccd>=2; frozen v4 thresholds, delta_chi2_min=25.0)',
        'enrolled_stars': len(cohort),
        'qualified_stars_p32': len(qual_sids),
        'sealed_stars_remaining': len(sealed_sids),
        'full_band_curves_scored': len(df_full),
        'full_band_errors': int(df_full['status'].ne('evaluated').sum()),
        'full_band_candidates': int(df_full['candidate'].sum()),
        'window_bands_scored': len(df_win),
        'window_bands_errors': int(df_win['status'].ne('evaluated').sum()),
        'window_bands_candidates': int(df_win['candidate'].sum()),
        'candidate_stars_p32': len(cand_stars_p32),
        'exact_onesided_95_iid_ub_p32': round(ub95_p32, 5) if ub95_p32 is not None else None,
        'exact_onesided_95_iid_ub_p32_pct': round(100.0 * ub95_p32, 2) if ub95_p32 is not None else None,
        'p31_baseline_unique_stars': n_p31_stars,
        'combined_unique_isolated_stars': n_comb,
        'combined_candidate_stars': n_comb_cands,
        'exact_onesided_95_iid_ub_combined': round(ub95_comb, 5) if ub95_comb is not None else None,
        'exact_onesided_95_iid_ub_combined_pct': round(100.0 * ub95_comb, 2) if ub95_comb is not None else None,
        'full_band_reject_stages': df_full['reject_stage'].value_counts().to_dict(),
        'window_band_reject_stages': df_win['reject_stage'].value_counts().to_dict(),
        'full_band_by_band_counts': {b: len(g) for b, g in df_full.groupby('band')},
        'full_band_by_band_candidates': {b: int(g['candidate'].sum()) for b, g in df_full.groupby('band')},
        'ruwe_vs_binary_diag': {
            'stars_checked': len(st_grp),
            'stars_ruwe_gt_1p4': int(st_grp['flag_ruwe'].sum()),
            'stars_nss_flagged': int(st_grp['flag_nss'].sum()),
            'stars_p31_diag_flagged': int(st_grp['flag_p31'].sum()),
            'both_ruwe_and_p31': tp,
            'p31_only': fp,
            'ruwe_only': fn,
            'neither': tn,
            'max_ruwe': round(float(st_grp['ruwe'].max()), 4),
            'max_null_red_chi2_AL': round(float(st_grp['max_null_red_al'].max()), 3),
        },
        'v4_diagnostic_curves': len(diag_rows),
        'v4_diagnostic_candidates': sum(d['v4_candidate'] for d in diag_rows),
        'v4_suppressed_null_chi2_gt10x': sum(
            (d['v5_null_chi2_AL'] > 0 and d['v4_null_chi2_AL'] / d['v5_null_chi2_AL'] >= 10.0)
            for d in diag_rows
        ),
        'survey_ready': bool(n_comb >= 2995),
        'detection_claim': False if n_comb_cands == 0 else 'PENDING_INDEPENDENT_VETTING',
    }
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== PHASE 32 STAGE D REAL-DATA SEARCH COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)
    if diag_rows:
        print('\n--- Top residual / v4 diagnostic comparison ---')
        print(pd.DataFrame(diag_rows).to_string(index=False))
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--p32', type=pathlib.Path, default=pathlib.Path('03_validation/phase32/results'))
    ap.add_argument('--p31', type=pathlib.Path, default=pathlib.Path('03_validation/phase31/results'))
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--max-new-win', type=int, default=None)
    args = ap.parse_args()
    run(args.p32, args.p31, workers=args.workers, max_new_win=args.max_new_win)
