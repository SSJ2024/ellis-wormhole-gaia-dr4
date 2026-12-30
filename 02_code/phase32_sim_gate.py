"""Phase 32 Stage C: Hash-locked synthetic validation gate across ZTF zg & zr (Detector v5).

ZERO real flux/mag/limit/centroid values are read:
  - Uses signal-blind `ztf_times.csv` (mjd, mag_err, band, oid; zero mag) and `raw_gaia/`
    via `usecols=AA_SAFE/PP_SAFE` resolved through `phase32_common.resolve_receipt_path`.
  - Deterministically selects 8 unique (field, band) real-timing witnesses (1 zg + 1 zr per field
    across G040p14, G040m14, G060p14, G060m14, all f_frac_16as >= 0.80), plus 1 ideal control.
  - Hash-locks ALL 176 synthetic .npz injections + draws.csv into SIM_LOCK.sha256 strictly BEFORE scoring.
  - Unchanged pre-registered Detector v5 Go/No-Go gate thresholds (zero weakening).
"""

from __future__ import annotations

import argparse
import hashlib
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
import phase19_blind as B19
import phase19_ephem as E19
import phase19_models as M19
import phase22_detector as D22
import phase28_stage_b as B28
import phase29_sim_gate as S29
import phase30_detector as D30
import phase30_sim_gate as S30
import phase32_common as C32
from prepare import DAY_NS, arr

NS = 'phase32-ztf-dr-ruwe-v5-sim-20261230'
FIELDS = ('G040p14', 'G040m14', 'G060p14', 'G060m14')
P22_CFG = S30.P22_CFG
AA_SAFE = S30.AA_SAFE
PP_SAFE = S30.PP_SAFE
G_ZP_APPROX = S30.G_ZP_APPROX
FLOOR_F_OPT = S30.FLOOR_F_OPT
FLOOR_F_G = S30.FLOOR_F_G
FLOOR_A_G = S30.FLOOR_A_G
assert 'centroid_pos_al' not in AA_SAFE and 'g_flux' not in PP_SAFE


def rng(tag: str) -> np.random.Generator:
    seed = int.from_bytes(hashlib.sha256(f'{NS}:{tag}'.encode()).digest()[:8], 'big')
    return np.random.default_rng(seed)


def pick_witnesses(p32_dir: str | pathlib.Path) -> list[dict]:
    """Deterministically select 8 unique (field, band) real-timing witnesses (1 zg + 1 zr per field)."""
    p32_path = pathlib.Path(p32_dir)
    wb = pd.read_csv(p32_path / 'joint_qualified_window_bands.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})
    cohort = pd.read_csv(p32_path / 'cohort_lock.csv', dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    wb = wb[(wb['f_frac_16as'] >= 0.80) & (wb['band'].isin(['zg', 'zr']))].copy()
    wb['is_te120'] = wb['tE_days'].astype(int) == 120

    # Claim scarcest (field, band) cells first to guarantee 8 unique source_ids
    cell_counts = []
    for field in FIELDS:
        for band in ('zg', 'zr'):
            n_src = int(wb[(wb['field'] == field) & (wb['band'] == band)]['gaia_source_id'].nunique())
            cell_counts.append((n_src, FIELDS.index(field), 0 if band == 'zg' else 1, field, band))
    cell_counts.sort()

    chosen: list[dict] = []
    used: set[str] = set()
    for _, _, _, field, band in cell_counts:
        sub = wb[(wb['field'] == field) & (wb['band'] == band) & (~wb['gaia_source_id'].isin(used))].copy()
        if sub.empty:
            continue
        sub = sub.sort_values(
            ['is_te120', 'al_outside', 'f_frac_16as', 'gaia_g_mag', 'gaia_source_id', 't0_tcb'],
            ascending=[False, False, False, True, True, True],
        )
        r = sub.iloc[0]
        sid = str(r['gaia_source_id'])
        m = cohort.loc[sid]
        chosen.append({
            'witness_type': 'real_timing',
            'field': field,
            'source_id': sid,
            'ztf_oid': str(r['ztf_oid']),
            'ra': float(m['gaia_ra']),
            'dec': float(m['gaia_dec']),
            'gaia_g_mag': float(m['gaia_g_mag']),
            'f_frac_16as': float(r['f_frac_16as']),
            't0_tcb': int(r['t0_tcb']),
            'tE_days': int(r['tE_days']),
            'band': band,
            'role': f'{band}_band_ztf',
        })
        used.add(sid)
    chosen.sort(key=lambda w: (FIELDS.index(w['field']), 0 if w['band'] == 'zg' else 1))
    assert len({w['source_id'] for w in chosen}) == len(chosen), 'Duplicate witness source_id!'
    return chosen


def build_synthetic_base_jd_p32(
    p32_dir: str | pathlib.Path,
    wit: dict,
    apply_v5_filter: bool = True,
    zt_df: pd.DataFrame | None = None,
):
    """Build signal-blind synthetic base JointData using ZTF timing and retry-aware Gaia receipts."""
    if wit.get('witness_type') == 'ideal_control':
        return S29.build_ideal_control_jd()
    p32_path = pathlib.Path(p32_dir)
    sid = wit['source_id']
    field = wit['field']
    ra = float(wit['ra'])
    dec = float(wit['dec'])
    gmag = float(wit['gaia_g_mag'])
    band = str(wit['band'])
    oid = str(wit['ztf_oid'])

    if zt_df is None:
        zt = pd.read_csv(
            p32_path / 'ztf_times.csv',
            usecols=['gaia_source_id', 'oid', 'band', 'mjd', 'mag_err'],
            dtype={'gaia_source_id': str, 'oid': str},
        )
        sub = zt[(zt['gaia_source_id'] == sid) & (zt['band'] == band) & (zt['oid'] == oid)].copy()
    else:
        sub = zt_df.copy()
    assert len(sub) >= 20, f'Too few ZTF {band} epochs for {sid}: {len(sub)}'
    sub = (
        sub.sort_values(['mjd', 'mag_err'])
        .drop_duplicates(subset=['mjd'], keep='first')
        .sort_values('mjd')
        .reset_index(drop=True)
    )
    mjd_raw = sub['mjd'].to_numpy(float)
    sf_raw = np.hypot(E19.LN10_OVER_2P5 * sub['mag_err'].to_numpy(float), FLOOR_F_OPT)
    bins = np.floor(mjd_raw * 2.0).astype(np.int64)
    t_list, sf_list = [], []
    for b_id in np.unique(bins):
        mask = bins == b_id
        w = 1.0 / (sf_raw[mask] ** 2)
        t_list.append(float(np.sum(mjd_raw[mask] * w) / np.sum(w)))
        sf_list.append(float(np.sqrt(1.0 / np.sum(w))))
    mjd_arr = np.asarray(t_list, dtype=float)
    sf_opt = np.asarray(sf_list, dtype=float)
    t_opt = mjd_arr - 55197.0
    pe_o, pn_o = E19.earth_parallax_en(t_opt, ra, dec, observer_au_scale=1.0)
    od = pd.DataFrame({
        'hjd': mjd_arr + 2400000.5,
        't': t_opt,
        'flux': np.ones(len(t_opt)),
        'flux_err': sf_opt,
        'p_e': pe_o,
        'p_n': pn_o,
    })

    aa_path = C32.resolve_receipt_path(p32_path / 'raw_gaia', f'{field}_{sid}_gaia_al')
    pp_path = C32.resolve_receipt_path(p32_path / 'raw_gaia', f'{field}_{sid}_gaia_g')
    aa = pd.read_csv(aa_path, usecols=AA_SAFE, dtype={'source_id': str, 'transit_id': str})
    pp = pd.read_csv(pp_path, usecols=PP_SAFE, dtype={'source_id': str, 'transit_id': str})

    al_rows = []
    for r in aa.itertuples(index=False):
        tf = int(r.transit_proc_flags) & 65535
        corr = float(r.obs_time_bary_corr)
        en = float(r.agis_source_excess_noise)
        if (
            (tf & 32768)
            or ((tf >> 4) & 7) == 0
            or bool(r.multipeak)
            or bool(r.blended)
            or not np.isfinite([corr, en]).all()
            or en < 0
        ):
            continue
        t = arr(r.obs_time_tcb) / DAY_NS + corr / DAY_NS
        phi = np.deg2rad(arr(r.scan_pos_angle))
        sig = arr(r.centroid_pos_error_al)
        fl = arr(r.ccd_proc_flags)
        sel = []
        for i in range(1, 10):
            if not np.isfinite([t[i], phi[i], sig[i], fl[i]]).all() or sig[i] <= 0:
                continue
            cf = int(fl[i]) & 65535
            if apply_v5_filter:
                if not D30.is_clean_ccd_flag_v5(cf):
                    continue
            elif (cf & 15) not in (0, 4, 9) or (cf & (32 | 1024)):
                continue
            sel.append((t[i], phi[i], 1.0 / sig[i] ** 2))
        min_req = D30.MIN_AF_CCDS_V5 if apply_v5_filter else 1
        if len(sel) < min_req:
            continue
        wt = sum(x[2] for x in sel)
        tbar = sum(x[0] * x[2] for x in sel) / wt
        ang = math.atan2(sum(math.sin(x[1]) * x[2] for x in sel), sum(math.cos(x[1]) * x[2] for x in sel))
        al_rows.append({
            'transit_id': str(r.transit_id),
            't': tbar,
            't_native': tbar - corr / DAY_NS,
            'w': 0.0,
            'sigma': math.sqrt(1.0 / wt),
            'sin': math.sin(ang),
            'cos': math.cos(ang),
            'parallax_factor_al': float(r.parallax_factor_al),
            'parallax_factor_ac': float(r.parallax_factor_ac),
            'agis_source_excess_noise': en,
            'n_ccd': len(sel),
        })
    ga = pd.DataFrame(al_rows)
    e_agis = float(np.median(ga['agis_source_excess_noise'])) if len(ga) else 0.0
    gp_map = pp.set_index(pp['transit_id'].astype(str))
    f0_approx = 10.0 ** (-0.4 * (gmag - G_ZP_APPROX))
    g_rows = []
    keep_tids = set()
    for r in ga.itertuples(index=False):
        if r.transit_id not in gp_map.index:
            continue
        gr = gp_map.loc[r.transit_id]
        gt = float(gr['g_obs_time'])
        ge = float(gr['g_flux_error'])
        gn = int(gr['g_n_obs'])
        if not np.isfinite([gt, ge]).all() or ge <= 0 or gn <= 0 or abs(r.t - gt) * 86400 >= 90:
            continue
        keep_tids.add(r.transit_id)
        g_rows.append({'transit_id': r.transit_id, 'g_obs_time': gt, 'g_flux': 1.0, 'g_flux_error': ge / f0_approx})
    ga = ga[ga['transit_id'].isin(keep_tids)].sort_values('t').reset_index(drop=True)
    gp = pd.DataFrame(g_rows).sort_values('g_obs_time').reset_index(drop=True)
    assert len(ga) == len(gp) and len(ga) >= 20, f'Too few paired Gaia transits for {sid}: {len(ga)}'
    pe_ga, pn_ga = E19.earth_parallax_en(ga['t'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    pe_gp, pn_gp = E19.earth_parallax_en(gp['g_obs_time'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    ga['p_e'] = pe_ga
    ga['p_n'] = pn_ga
    gp['p_e'] = pe_gp
    gp['p_n'] = pn_gp

    jd = M19.build_joint_data(
        sid, f'SIM_{field}', od, gp, ga,
        floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
        meta={
            'field': field,
            'agis_source_excess_noise_mas': e_agis,
            'e_agis_mas': e_agis,
            'data_domain': 'SYNTHETIC_ON_REAL_ZTF_DR_AND_GAIA_DR4_TIMING_ONLY',
        },
    )
    jd.streams[0].survey = 'ZTF_DR'
    jd.streams[0].band = band
    jd.ccd_df = pd.DataFrame({
        'transit_id': ga['transit_id'].astype(str).to_numpy(),
        't': ga['t'].to_numpy(float),
        'sigma': ga['sigma'].to_numpy(float),
        'sin': ga['sin'].to_numpy(float),
        'cos': ga['cos'].to_numpy(float),
        'selected': np.ones(len(ga), dtype=bool),
        'agis': np.ones(len(ga), dtype=bool),
        'excess_noise': np.full(len(ga), e_agis, dtype=float),
    })
    return jd, e_agis


def synthesize_trial(jd, e_agis: float, row: dict) -> dict:
    old_ns = S30.NS
    old_ns29 = S29.NS
    try:
        S30.NS = NS
        S29.NS = NS
        return S30.synthesize_trial(jd, e_agis, row)
    finally:
        S30.NS = old_ns
        S29.NS = old_ns29


def build_draws(witnesses: list[dict]) -> pd.DataFrame:
    old_ns = S30.NS
    try:
        S30.NS = NS
        return S30.build_draws(witnesses)
    finally:
        S30.NS = old_ns


_WORKER_BASE: dict = {}
_WORKER_CFG: dict | None = None


def _init_worker(p32_dir_str: str, witnesses_all: list[dict]) -> None:
    global _WORKER_CFG
    p32_path = pathlib.Path(p32_dir_str)
    _WORKER_CFG = json.loads(P22_CFG.read_text())
    sids = {w['source_id'] for w in witnesses_all if w.get('witness_type') != 'ideal_control'}
    zt = pd.read_csv(
        p32_path / 'ztf_times.csv',
        usecols=['gaia_source_id', 'oid', 'band', 'mjd', 'mag_err'],
        dtype={'gaia_source_id': str, 'oid': str},
    )
    zt = zt[zt['gaia_source_id'].isin(sids)]
    for w in witnesses_all:
        sid = w['source_id']
        if w.get('witness_type') == 'ideal_control':
            _WORKER_BASE[sid] = build_synthetic_base_jd_p32(p32_path, w, apply_v5_filter=True)
        else:
            sub = zt[(zt['gaia_source_id'] == sid) & (zt['band'] == w['band']) & (zt['oid'] == w['ztf_oid'])]
            _WORKER_BASE[sid] = build_synthetic_base_jd_p32(p32_path, w, apply_v5_filter=True, zt_df=sub)


def score_one(args: tuple[str, dict, dict]) -> dict:
    sim_dir_str, row, _ = args
    sim_dir = pathlib.Path(sim_dir_str)
    key = f"{row['source_id']}_{row['trial']}"
    jd0, _ = _WORKER_BASE[row['source_id']]
    with np.load(sim_dir / 'injections' / f'{key}.npz', allow_pickle=False) as z:
        wa = z['wa'].copy()
        fluxes = {'OGLE_I': z['f_ZTF'].copy(), 'Gaia_G': z['f_Gaia_G'].copy()}
        glitch_mask = z['glitch_mask'].copy()
    jd = B19._apply_synthetic_to_jd(jd0, {'wa': wa, 'fluxes': fluxes})
    jd.event = row['trial']
    cfg = _WORKER_CFG

    v4_diag_dchi2_al = float('nan')
    v4_diag_cand = False
    if row['truth'] == 'single_nonagis_glitch' and glitch_mask.any():
        t0_d = time.monotonic()
        res_v4 = D22.screen_joint_v4(jd, delta_chi2_min=25.0, cfg=cfg)
        v4_diag_dchi2_al = float(res_v4.get('dchi2_AL_null', float('nan')))
        v4_diag_cand = bool(res_v4.get('candidate', False))
        jd_v5 = S30._subset_jd_drop_mask(jd, glitch_mask)
        res = D30.screen_joint_v5(jd_v5, delta_chi2_min=25.0, cfg=cfg, fit_path=sim_dir / 'fits' / f'{key}.npz')
        dur = time.monotonic() - t0_d
    else:
        t0_d = time.monotonic()
        res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=sim_dir / 'fits' / f'{key}.npz')
        dur = time.monotonic() - t0_d
    return {
        **row,
        **res,
        'v4_diag_glitch_dchi2_AL': v4_diag_dchi2_al,
        'v4_diag_glitch_candidate': v4_diag_cand,
        'runner_seconds': round(dur, 3),
        'data_domain': 'SYNTHETIC_ONLY',
    }


def run(p32_dir: str | pathlib.Path, workers: int = 4, reuse_lock: bool = False) -> dict:
    p32_path = pathlib.Path(p32_dir)
    B28.verify_sha_lock(p32_path, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(p32_path, 'STAGE_B_LOCK.sha256')

    sim_dir = p32_path / 'sim_gate'
    (sim_dir / 'injections').mkdir(parents=True, exist_ok=True)
    (sim_dir / 'fits').mkdir(parents=True, exist_ok=True)

    witnesses = pick_witnesses(p32_path)
    assert len(witnesses) == 8, f'Expected 8 unique (field, band) witnesses, got {len(witnesses)}'
    ideal_wit = {
        'witness_type': 'ideal_control',
        'field': 'ideal',
        'source_id': 'IDEAL_CTRL_0',
        'role': 'ideal_control',
        'band': 'zr',
        'f_frac_16as': 1.0,
        't0_tcb': 3200,
        'tE_days': 120,
    }
    witnesses_all = witnesses + [ideal_wit]
    wmap = {w['source_id']: w for w in witnesses_all}

    if reuse_lock and (sim_dir / 'SIM_LOCK.sha256').exists():
        B28.verify_sha_lock(sim_dir, 'SIM_LOCK.sha256')
        draws = pd.read_csv(sim_dir / 'draws.csv', dtype={'source_id': str})
        print(f'[SIM] Verified existing SIM_LOCK.sha256 ({len(draws)} trials).', flush=True)
    else:
        (sim_dir / 'witnesses.json').write_text(json.dumps(witnesses_all, indent=2) + '\n')
        draws = build_draws(witnesses)
        draws.to_csv(sim_dir / 'draws.csv', index=False)

        sids = {w['source_id'] for w in witnesses}
        zt = pd.read_csv(
            p32_path / 'ztf_times.csv',
            usecols=['gaia_source_id', 'oid', 'band', 'mjd', 'mag_err'],
            dtype={'gaia_source_id': str, 'oid': str},
        )
        zt = zt[zt['gaia_source_id'].isin(sids)]
        base_cache = {}
        for w in witnesses_all:
            sid = w['source_id']
            if w.get('witness_type') == 'ideal_control':
                base_cache[sid] = build_synthetic_base_jd_p32(p32_path, w, apply_v5_filter=True)
            else:
                sub = zt[(zt['gaia_source_id'] == sid) & (zt['band'] == w['band']) & (zt['oid'] == w['ztf_oid'])]
                base_cache[sid] = build_synthetic_base_jd_p32(p32_path, w, apply_v5_filter=True, zt_df=sub)

        lock_lines = []
        for row in draws.to_dict('records'):
            jd0, e_agis = base_cache[row['source_id']]
            syn = synthesize_trial(jd0, e_agis, row)
            key = f"{row['source_id']}_{row['trial']}"
            p_npz = sim_dir / 'injections' / f'{key}.npz'
            np.savez_compressed(
                p_npz,
                wa=syn['wa'],
                al_shift=syn['al_shift'],
                f_ZTF=syn['fluxes']['OGLE_I'],
                ratio_ZTF=syn['ratios']['OGLE_I'],
                f_Gaia_G=syn['fluxes']['Gaia_G'],
                ratio_Gaia_G=syn['ratios']['Gaia_G'],
                glitch_mask=syn['glitch_mask'],
                glitch_g_idx=syn['glitch_g_idx'],
            )
            lock_lines.append(f'{S29.sha_file(p_npz)}  injections/{key}.npz\n')
        lock_lines.append(f'{S29.sha_file(sim_dir / "draws.csv")}  draws.csv\n')
        (sim_dir / 'SIM_LOCK.sha256').write_text(''.join(lock_lines))
        print(f'[SIM] Hash-locked {len(draws)} synthetic trials on 8 unique (field, band) ZTF witnesses + 1 ideal control.', flush=True)
        for w in witnesses:
            print(
                f"  witness {w['field']} {w['band']} {w['source_id']} oid={w['ztf_oid']} "
                f"G={w['gaia_g_mag']:.2f} f16={w['f_frac_16as']:.3f} t0={w['t0_tcb']} tE={w['tE_days']}",
                flush=True,
            )

    rec_dir = sim_dir / 'records'
    rec_dir.mkdir(parents=True, exist_ok=True)
    all_rows = draws.to_dict('records')
    cached_records = []
    todo_jobs = []
    for r in all_rows:
        key = f"{r['source_id']}_{r['trial']}"
        rp = rec_dir / f'{key}.json'
        if reuse_lock and rp.exists():
            cached_records.append(json.loads(rp.read_text()))
        else:
            todo_jobs.append((str(sim_dir), r, wmap[r['source_id']]))
    print(f'[SIM] Cached records: {len(cached_records)}/{len(all_rows)}, running now: {len(todo_jobs)}', flush=True)

    records = list(cached_records)
    t_start = time.monotonic()
    if todo_jobs:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(str(p32_path), witnesses_all)) as ex:
            futs = [ex.submit(score_one, j) for j in todo_jobs]
            for i, f in enumerate(as_completed(futs), 1):
                rec = f.result()
                key = f"{rec['source_id']}_{rec['trial']}"
                (rec_dir / f'{key}.json').write_text(json.dumps(rec) + '\n')
                records.append(rec)
                if i % 16 == 0 or i == len(todo_jobs):
                    print(f'[SIM] Newly scored {i}/{len(todo_jobs)} (total {len(records)}/{len(all_rows)}, {time.monotonic() - t_start:.1f}s)', flush=True)

    df = pd.DataFrame(records).sort_values(['field', 'band', 'source_id', 'suite', 'trial']).reset_index(drop=True)
    df.to_csv(sim_dir / 'scores.csv', index=False)

    summ_rows = []
    for suite, g in df.groupby('suite'):
        n = len(g)
        flags = int(g['candidate'].sum())
        errs = int(g['status'].ne('evaluated').sum())
        summ_rows.append({
            'suite': suite,
            'n': n,
            'flags': flags,
            'rate': round(flags / n, 4),
            'errors': errs,
            'top_reject': g['reject_stage'].value_counts().index[0] if len(g) else '',
        })
    summ_df = pd.DataFrame(summ_rows)
    summ_df.to_csv(sim_dir / 'summary.csv', index=False)

    real_df = df[df['field'] != 'ideal']
    ideal_df = df[df['field'] == 'ideal']
    eb = real_df[real_df['suite'] == 'sim_ellis_bright']
    eb_410 = eb[eb['true_thetaE'].isin([4.0, 10.0])]
    eb_4 = eb[eb['true_thetaE'].eq(4.0)]
    ec = real_df[real_df['suite'] == 'sim_ellis_crowded']
    edw = real_df[real_df['suite'] == 'sim_ellis_dim_wing']
    gl = real_df[real_df['suite'] == 'alt_single_nonagis_glitch']
    neg_real = real_df[real_df['suite'].isin(['null_pure', 'alt_point', 'alt_smooth_bump', 'alt_compound', 'alt_single_nonagis_glitch'])]
    neg_ideal = ideal_df[ideal_df['suite'].isin(['sanity_ideal_null', 'sanity_ideal_point'])]
    pos_ideal = ideal_df[ideal_df['suite'] == 'sanity_ideal_ellis']

    by_band = {}
    for band in ('zg', 'zr'):
        sb_eb = eb_410[eb_410['band'] == band]
        sb_ec = ec[ec['band'] == band]
        sb_dw = edw[edw['band'] == band]
        sb_neg = neg_real[neg_real['band'] == band]
        by_band[band] = {
            'bright_th4_th10': f"{int(sb_eb['candidate'].sum())}/{len(sb_eb)}",
            'crowded_f16_ge_0p80': f"{int(sb_ec['candidate'].sum())}/{len(sb_ec)}",
            'dim_wing': f"{int(sb_dw['candidate'].sum())}/{len(sb_dw)}",
            'neg_fp': f"{int(sb_neg['candidate'].sum())}/{len(sb_neg)}",
        }

    all_errors = int(df['status'].ne('evaluated').sum())
    all_fp = int(neg_real['candidate'].sum()) + int(neg_ideal['candidate'].sum())
    eb_410_rate = float(eb_410['candidate'].sum()) / max(len(eb_410), 1)
    eb_4_rate = float(eb_4['candidate'].sum()) / max(len(eb_4), 1)
    ec_rate = float(ec['candidate'].sum()) / max(len(ec), 1)
    gl_v4_med = float(np.nanmedian(gl['v4_diag_glitch_dchi2_AL'])) if len(gl) else float('nan')
    gl_v5_med = float(np.nanmedian(gl['dchi2_AL_null'])) if len(gl) else float('nan')

    unblended_gate_pass = bool(all_errors == 0 and all_fp == 0 and eb_410_rate >= 0.50 and eb_4_rate >= 0.30)
    crowded_iso_gate_pass = bool(len(ec) > 0 and all_errors == 0 and all_fp == 0 and ec_rate >= 0.50)
    glitch_gate_pass = bool(len(gl) > 0 and int(gl['candidate'].sum()) == 0)
    real_data_unseal_allowed = bool(unblended_gate_pass and crowded_iso_gate_pass and glitch_gate_pass)

    meta = {
        'data_domain': 'SYNTHETIC_VALIDATION_ON_REAL_ZTF_DR_ZG_ZR_AND_GAIA_DR4_TIMING_ZERO_REAL_MAG_OR_CENTROID_READ',
        'environment': {
            'python': platform.python_version(),
            'platform': platform.platform(),
            'numpy': np.__version__,
            'pandas': pd.__version__,
            'scipy': scipy.__version__,
            'openblas_num_threads': os.environ.get('OPENBLAS_NUM_THREADS', ''),
            'omp_num_threads': os.environ.get('OMP_NUM_THREADS', ''),
        },
        'detector': 'phase30_detector.screen_joint_v5 (GDR4 NSS cf in {0,8192}, n_ccd>=2; frozen v4 thresholds)',
        'total_trials': len(df),
        'errors': all_errors,
        'n_real_timing_witnesses': len(witnesses),
        'n_zg_witnesses': sum(w['band'] == 'zg' for w in witnesses),
        'n_zr_witnesses': sum(w['band'] == 'zr' for w in witnesses),
        'witnesses': witnesses,
        'sim_ellis_bright_all': f"{int(eb['candidate'].sum())}/{len(eb)}",
        'sim_ellis_bright_th4_th10': f"{int(eb_410['candidate'].sum())}/{len(eb_410)}",
        'sim_ellis_bright_th4': f"{int(eb_4['candidate'].sum())}/{len(eb_4)}",
        'sim_ellis_crowded_f16_ge_0p80': f"{int(ec['candidate'].sum())}/{len(ec)}",
        'sim_ellis_dim_wing': f"{int(edw['candidate'].sum())}/{len(edw)}",
        'alt_single_nonagis_glitch_v5_fp': f"{int(gl['candidate'].sum())}/{len(gl)}",
        'alt_single_nonagis_glitch_v4_diag_fp': f"{int(gl['v4_diag_glitch_candidate'].sum())}/{len(gl)}",
        'alt_single_nonagis_glitch_median_dchi2_AL_v4_diag': round(gl_v4_med, 3),
        'alt_single_nonagis_glitch_median_dchi2_AL_v5': round(gl_v5_med, 3),
        'real_timing_neg_controls_fp': f"{int(neg_real['candidate'].sum())}/{len(neg_real)}",
        'ideal_sanity_ellis': f"{int(pos_ideal['candidate'].sum())}/{len(pos_ideal)}",
        'ideal_sanity_neg_fp': f"{int(neg_ideal['candidate'].sum())}/{len(neg_ideal)}",
        'by_band': by_band,
        'unblended_gate_pass': unblended_gate_pass,
        'crowded_iso_gate_pass': crowded_iso_gate_pass,
        'glitch_gate_pass': glitch_gate_pass,
        'real_data_unseal_allowed': real_data_unseal_allowed,
        'real_data_search': 'PENDING_UNSEAL' if real_data_unseal_allowed else 'NOT_RUN (blocked by Stage C validation gate)',
    }
    (sim_dir / 'summary.json').write_text(json.dumps(meta, indent=2) + '\n')
    print('\n=== PHASE 32 STAGE C SYNTHETIC VALIDATION (ZTF zg+zr, Detector v5) COMPLETE ===', flush=True)
    print(summ_df.to_string(index=False), flush=True)
    print(json.dumps(meta, indent=2), flush=True)
    return meta


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--p32', type=pathlib.Path, default=pathlib.Path('03_validation/phase32/results'))
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--reuse-lock', action='store_true')
    args = ap.parse_args()
    run(args.p32, workers=args.workers, reuse_lock=args.reuse_lock)
