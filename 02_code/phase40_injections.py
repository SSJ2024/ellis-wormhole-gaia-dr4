"""Phase 40 Stage D (Objectives 5 & 6): Blinded Physical Injections, Matched Point-Lens
Controls, Blending Check, and Paired Within-Star Coverage-Duration Truncation Test.

- Strictly keeps frozen Detector v5 (`phase30_detector.screen_joint_v5`),
  `archives/v0.22.0/phase22_config.json` (`delta_chi2_min = 25.0`), and `lens.py` untouched.
- Draws source distance `D_{S,i}` from EACH star's actual Gaia DR4 EDSD (L=2.5 kpc)
  posterior (NOT fixed 7.5 kpc!).
- Generates & SHA-256-locks the full blinded trial table BEFORE scoring any trial.
- Uses real Gaia DR4 + KMTNet DIAPL (2016..gaia_tmax+180d, multi-site streams) residual
  backgrounds via `B19._background_for_injection`.
- Predefined causal duration test (Objective 6): for every usable giant with joint overlap
  >= 3.0 yr, scores the EXACT SAME injected event on both `full` overlap and KMTNet
  truncated to a `2.11 yr` (`770.7 d`) sub-window matching Phase 39's archived EWS overlap!
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import math
import os
import pathlib
import sys
import time

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import phase19_blind as B19
import phase19_models as M19
import phase30_detector as D30
import phase35_prepare as P35
import phase38_catalog as C38
import phase39_u0_kinematics as O2
import phase40_audit as A40

NS_P40 = 'ellis-p40-kmtnet-bulge-inj-v1'
TRUNC_DAYS = 2.11 * 365.25  # 770.68 days (matching Phase 39 archived bright EWS overlap)
GAIA_POST_PAD_DAYS = 180.0


def _rng(tag: str) -> np.random.Generator:
    digest = hashlib.sha256(f'{NS_P40}:{tag}'.encode('ascii')).digest()[:8]
    return np.random.default_rng(int.from_bytes(digest, 'big'))


def _sample_star_ds_kpc(rng: np.random.Generator, plx: float, plx_err: float, plx_bias: float, L_kpc: float = 2.50) -> float:
    r_grid, w, _ = C38.distance_posterior_quadrature(
        plx, plx_err, scale_length_kpc=L_kpc, parallax_bias_mas=plx_bias,
        r_min_kpc=0.5, r_max_kpc=18.0, n_grid=260,
    )
    w = np.maximum(w, 0.0)
    w /= w.sum()
    idx = int(rng.choice(len(r_grid), p=w))
    return float(np.clip(r_grid[idx], 0.5, 18.0))


def _build_star_joint_data(
    sid: str,
    ra: float,
    dec: float,
    i_est: float,
    lcid: str,
    gaia_al_p: pathlib.Path,
    gaia_g_p: pathlib.Path,
    kmt_csv_p: pathlib.Path,
    trunc_window: tuple[float, float] | None = None,
) -> tuple[M19.JointData, dict]:
    aa = pd.read_csv(gaia_al_p, dtype={'source_id': str, 'transit_id': str})
    pp = pd.read_csv(gaia_g_p, dtype={'source_id': str, 'transit_id': str})
    ga, gp, ccd, e_agis, n_agis, gstats = D30.load_gaia_real_v5(aa, pp, ra, dec)
    g_tmin = float(ga['t'].min())
    g_tmax = float(ga['t'].max())

    streams_dict, kmeta = A40.load_kmtnet_diapl_csv(kmt_csv_p, ra, dec, i_est, lcid)
    if kmeta.get('status') != 'ok':
        raise RuntimeError(f'KMTNet parse failed for {sid}: {kmeta}')

    # Trim KMTNet to Gaia DR4 era (+180 d pad) for faithful DR4 joint feasibility & speed
    # If trunc_window is specified, restrict KMTNet strictly to [t_lo, t_hi]
    trimmed: list[tuple[str, pd.DataFrame]] = []
    for sname, sdf in sorted(streams_dict.items(), key=lambda kv: -len(kv[1])):
        if trunc_window is not None:
            sub = sdf[(sdf['t'] >= trunc_window[0]) & (sdf['t'] <= trunc_window[1])].copy()
        else:
            sub = sdf[(sdf['t'] >= g_tmin - 180.0) & (sdf['t'] <= g_tmax + GAIA_POST_PAD_DAYS)].copy()
        if len(sub) >= 15:
            trimmed.append((sname, sub.reset_index(drop=True)))

    if not trimmed or len(trimmed[0][1]) < 20:
        # Fallback: combine trimmed sites into one if individual site fell just below 20
        all_parts = []
        for _, sdf in streams_dict.items():
            if trunc_window is not None:
                sub = sdf[(sdf['t'] >= trunc_window[0]) & (sdf['t'] <= trunc_window[1])]
            else:
                sub = sdf[(sdf['t'] >= g_tmin - 180.0) & (sdf['t'] <= g_tmax + GAIA_POST_PAD_DAYS)]
            if len(sub):
                all_parts.append(sub)
        if not all_parts:
            raise RuntimeError(f'No KMTNet epochs in window for {sid}')
        comb = pd.concat(all_parts, ignore_index=True).sort_values('t').reset_index(drop=True)
        trimmed = [('KMT_COMB_I', comb)]

    primary_name, primary_df = trimmed[0]
    extra_streams = trimmed[1:] if len(trimmed) > 1 else None
    jd = M19.build_joint_data(
        sid, f'P40_{sid}_{"trunc" if trunc_window else "full"}',
        primary_df, gp, ga, kmt_streams=extra_streams, ccd_df=ccd,
        meta={'e_agis_mas': float(e_agis), 'primary_stream': primary_name, 'data_domain': 'PHASE40_KMTNET_BULGE_PILOT'},
    )
    k_all_t = np.concatenate([df['t'].to_numpy(dtype=float) for _, df in trimmed])
    ov_lo = float(max(g_tmin, float(k_all_t.min())))
    ov_hi = float(min(g_tmax, float(k_all_t.max())))
    info = {
        'n_gaia_al_v5': int(len(ga)),
        'n_kmt_binned_used': int(sum(len(df) for _, df in trimmed)),
        'n_kmt_sites_used': len(trimmed),
        'e_agis_mas': float(e_agis),
        'n_tr_dropped_v5': int(gstats.get('n_tr_dropped_v5_flags_or_single', 0)),
        'g_tmin': g_tmin,
        'g_tmax': g_tmax,
        'ov_lo': ov_lo,
        'ov_hi': ov_hi,
        'ov_days': max(0.0, ov_hi - ov_lo),
    }
    return jd, info


def build_locked_trial_table(
    aud_df: pd.DataFrame,
    cat_df: pd.DataFrame,
    kmt_acq: dict,
    out_dir: pathlib.Path,
) -> pd.DataFrame:
    """Pre-compute and SHA-256-lock every blinded trial BEFORE running Detector v5."""
    kmt_map = {str(x['source_id']): x for x in kmt_acq['targets']}
    cat_map = {str(r['gaia_source_id']): r for r in cat_df.to_dict('records')}
    # Score ALL usable distant bulge giants (no_ruwe set? Primary = unambig 1" + RUWE<=1.4;
    # let's use usable_giant_no_ruwe so we ALSO test whether RUWE>1.4 or missing RUWE hurts recovery!)
    use_df = aud_df[aud_df['usable_giant_no_ruwe']].copy().reset_index(drop=True)
    print(f'[P40-INJ] Building locked trial table for {len(use_df)} usable distant bulge giants '
          f'(primary={int(use_df["usable_giant_primary"].sum())})...', flush=True)

    rows = []
    for arow in use_df.to_dict('records'):
        sid = str(arow['gaia_source_id'])
        crec = cat_map[sid]
        km = kmt_map[sid]
        lcid = str(km['downloaded'][0]['lcid'])
        ra = float(crec['gaia_ra'])
        dec = float(crec['gaia_dec'])
        l_deg = float(crec['gaia_l'])
        b_deg = float(crec['gaia_b'])
        pmra = float(crec['pmra']) if pd.notna(crec['pmra']) else math.nan
        pmdec = float(crec['pmdec']) if pd.notna(crec['pmdec']) else math.nan
        plx = float(crec['parallax']) if pd.notna(crec['parallax']) else math.nan
        plx_err = float(crec['parallax_error']) if pd.notna(crec['parallax_error']) else math.nan
        plx_bias = float(crec['tentative_parallax_bias']) if pd.notna(crec['tentative_parallax_bias']) else 0.0
        g_tmin = float(arow['gaia_t_min_tcb'])
        g_tmax = float(arow['gaia_t_max_tcb'])
        ov_yr = float(arow['joint_overlap_yr'])
        ov_lo = float(arow['joint_ov_lo_tcb']) if pd.notna(arow.get('joint_ov_lo_tcb')) and str(arow.get('joint_ov_lo_tcb')).strip() != '' else max(g_tmin, g_tmax - ov_yr * 365.25)
        ov_hi = float(arow['joint_ov_hi_tcb']) if pd.notna(arow.get('joint_ov_hi_tcb')) and str(arow.get('joint_ov_hi_tcb')).strip() != '' else g_tmax
        t_lo = ov_lo + 30.0
        t_hi = ov_hi - 30.0
        if t_hi <= t_lo:
            t_lo, t_hi = ov_lo, ov_hi

        # Blending proxy from Gaia 4" flux fraction (clipped [0.35, 1.0])
        f_proxy = float(np.clip(float(arow['f_frac_4as']), 0.35, 1.0))
        fg_proxy = float(np.clip(0.5 * (f_proxy + 1.0), 0.50, 1.0))

        def _add_pair(arm: str, draw_idx: int, model: str, throat_km: float, u_lo: float, u_hi: float,
                      f_i: float, f_g: float, t0_lo: float, t0_hi: float,
                      baseline_mode: str, trunc_lo: float | None = None, trunc_hi: float | None = None,
                      fixed_draw: dict | None = None):
            if fixed_draw is None:
                rng = _rng(f'{arm}:{draw_idx}:{sid}')
                d_s = _sample_star_ds_kpc(rng, plx, plx_err, plx_bias, L_kpc=2.50)
                kin = O2.sample_rate_weighted_kinematics(rng, model, throat_km, d_s, l_deg, b_deg, ra, dec, pmra, pmdec)
                t0 = float(rng.uniform(t0_lo, t0_hi))
                u0 = float(rng.uniform(u_lo, u_hi))
                sign = float(rng.choice([-1.0, 1.0]))
                phi = float(rng.uniform(0.0, 2.0 * math.pi))
                draw_d = dict(d_s=d_s, kin=kin, t0=t0, u0=u0, sign=sign, phi=phi)
            else:
                draw_d = fixed_draw
            for truth in ('ellis', 'point'):
                rows.append({
                    'trial_id': f'{arm}_{sid}_d{draw_idx}_{truth}',
                    'pair_id': f'{arm}_{sid}_d{draw_idx}',
                    'arm': arm,
                    'draw_idx': draw_idx,
                    'baseline_mode': baseline_mode,
                    'trunc_lo': '' if trunc_lo is None else round(trunc_lo, 2),
                    'trunc_hi': '' if trunc_hi is None else round(trunc_hi, 2),
                    'truth': truth,
                    'pop_model': model,
                    'throat_radius_km': float(throat_km),
                    'gaia_source_id': sid,
                    'field': str(arow['field']),
                    'cadence_tier': str(arow['cadence_tier']),
                    'lcid': lcid,
                    'usable_giant_primary': bool(arow['usable_giant_primary']),
                    'phot_g_mean_mag': float(arow['phot_g_mean_mag']),
                    'i_est_mag': float(arow['i_est_mag']),
                    'd_s_kpc': round(draw_d['d_s'], 4),
                    'd_l_kpc': round(draw_d['kin']['d_l_kpc'], 4),
                    'v_perp_km_s': round(draw_d['kin']['v_perp_km_s'], 2),
                    'true_t0': round(draw_d['t0'], 4),
                    'true_tE': round(draw_d['kin']['t_e_days'], 4),
                    'true_u0': round(draw_d['u0'], 5),
                    'true_sign': draw_d['sign'],
                    'true_phi': round(draw_d['phi'], 5),
                    'true_piE': round(draw_d['kin']['pi_e'], 6),
                    'true_thetaE': round(draw_d['kin']['theta_e_mas'], 5),
                    'true_frac_I': round(f_i, 4),
                    'true_frac_G': round(f_g, 4),
                    'f_frac_4as': float(arow['f_frac_4as']),
                    'ruwe': arow['ruwe'],
                    'natural_overlap_yr': ov_yr,
                })
            return draw_d

        # Arm 1: Primary halo a=10^6 km, realistic f_proxy blending, 2 draws/star
        d0 = _add_pair('halo_a1M_full_fproxy', 0, 'halo_isothermal', 1.0e6, 0.10, 1.85, f_proxy, fg_proxy, t_lo, t_hi, 'full')
        _add_pair('halo_a1M_full_fproxy', 1, 'halo_isothermal', 1.0e6, 0.10, 1.85, f_proxy, fg_proxy, t_lo, t_hi, 'full')

        # Arm 2: Exact paired unblended check (same draw d0, f_I = f_G = 1.0)
        _add_pair('halo_a1M_full_unblended', 0, 'halo_isothermal', 1.0e6, 0.10, 1.85, 1.0, 1.0, t_lo, t_hi, 'full', fixed_draw=d0)

        # Arm 3: Predefined paired causal truncation test (Objective 6) for stars with overlap >= 3.0 yr!
        if ov_yr >= 3.0:
            # Place truncation window anchored at end of overlap (e.g. final 2.11 yr matching EWS 2017.8-2019.9)
            w_hi = ov_hi
            w_lo = ov_hi - TRUNC_DAYS
            dur_draw = _add_pair('dur_pair_full', 0, 'halo_isothermal', 1.0e6, 0.10, 1.15, f_proxy, fg_proxy,
                                 w_lo + 45.0, w_hi - 45.0, 'full')
            _add_pair('dur_pair_trunc_2p11yr', 0, 'halo_isothermal', 1.0e6, 0.10, 1.15, f_proxy, fg_proxy,
                      w_lo + 45.0, w_hi - 45.0, 'trunc_2p11yr', trunc_lo=w_lo, trunc_hi=w_hi, fixed_draw=dur_draw)

        # Arm 4: Halo a=10^5 km (test collapse hypothesis on independent sample)
        _add_pair('halo_a100k_full_fproxy', 0, 'halo_isothermal', 1.0e5, 0.10, 1.85, f_proxy, fg_proxy, t_lo, t_hi, 'full')

        # Arm 5: Galactic disk a=10^6 km
        _add_pair('disk_a1M_full_fproxy', 0, 'galactic_disk', 1.0e6, 0.10, 1.85, f_proxy, fg_proxy, t_lo, t_hi, 'full')

    tdf = pd.DataFrame(rows)
    lock_p = out_dir / 'objective5_injection_lock.csv'
    tdf.to_csv(lock_p, index=False, lineterminator='\n')
    sha = C38.sha256_file(lock_p)
    (out_dir / 'objective5_injection_lock.sha256').write_text(f'{sha}  objective5_injection_lock.csv\n')
    print(f'[P40-INJ] Locked {len(tdf)} trials ({len(tdf)//2} paired Ellis+Point), sha256={sha[:16]}...', flush=True)
    return tdf


_W_CFG: dict | None = None
_W_PRIV: pathlib.Path | None = None
_W_COORDS: dict[str, tuple[float, float]] | None = None


def _init_worker(priv_str: str, coords: dict[str, tuple[float, float]]) -> None:
    global _W_CFG, _W_PRIV, _W_COORDS
    _W_CFG = json.loads(P35.P22_CFG.read_text())
    _W_PRIV = pathlib.Path(priv_str)
    _W_COORDS = coords


def _score_one_star(sid: str, trials_list: list[dict]) -> list[dict]:
    ra, dec = _W_COORDS[sid]
    gaia_al_p = _W_PRIV / 'gaia_epochs/per_star' / f'{sid}_gaia_al.csv'
    gaia_g_p = _W_PRIV / 'gaia_epochs/per_star' / f'{sid}_gaia_g.csv'
    lcid = trials_list[0]['lcid']
    i_est = float(trials_list[0]['i_est_mag'])
    kmt_csv_p = _W_PRIV / 'kmtnet/csv' / f'{sid}__{lcid}.csv'

    # Cache JointData + background separately for 'full' vs 'trunc_2p11yr'
    cache: dict[str, tuple[M19.JointData, dict, dict]] = {}
    results = []
    for tr in trials_list:
        bmode = str(tr['baseline_mode'])
        if bmode not in cache:
            tw = None if bmode == 'full' else (float(tr['trunc_lo']), float(tr['trunc_hi']))
            jd_raw, sinfo = _build_star_joint_data(sid, ra, dec, i_est, lcid, gaia_al_p, gaia_g_p, kmt_csv_p, trunc_window=tw)
            bg = B19._background_for_injection(jd_raw)
            cache[bmode] = (jd_raw, bg, sinfo)
        jd_raw, bg, sinfo = cache[bmode]

        ts = time.monotonic()
        try:
            draw = {
                'truth': str(tr['truth']),
                'true_t0': float(tr['true_t0']),
                'true_tE': float(tr['true_tE']),
                'true_u0': float(tr['true_sign']) * float(tr['true_u0']),
                'true_phi': float(tr['true_phi']),
                'true_piE': float(tr['true_piE']),
                'true_thetaE': float(tr['true_thetaE']),
                'true_frac_I': float(tr['true_frac_I']),
                'true_frac_K': float(tr['true_frac_I']),
                'true_frac_G': float(tr['true_frac_G']),
            }
            syn = B19._synthesize_trial(jd_raw, bg, draw)
            jd_inj = B19._apply_synthetic_to_jd(jd_raw, syn)
            res = D30.screen_joint_v5(jd_inj, delta_chi2_min=25.0, cfg=_W_CFG)
            dt_t0 = abs(float(res.get('ellis_t0', math.nan)) - float(tr['true_t0'])) / max(float(tr['true_tE']), 1e-6)
            results.append({
                'trial_id': tr['trial_id'],
                'pair_id': tr['pair_id'],
                'arm': tr['arm'],
                'draw_idx': tr['draw_idx'],
                'baseline_mode': bmode,
                'truth': tr['truth'],
                'pop_model': tr['pop_model'],
                'throat_radius_km': tr['throat_radius_km'],
                'gaia_source_id': sid,
                'field': tr['field'],
                'cadence_tier': tr['cadence_tier'],
                'usable_giant_primary': tr['usable_giant_primary'],
                'phot_g_mean_mag': tr['phot_g_mean_mag'],
                'd_s_kpc': tr['d_s_kpc'],
                'd_l_kpc': tr['d_l_kpc'],
                'v_perp_km_s': tr['v_perp_km_s'],
                'true_t0': tr['true_t0'],
                'true_tE': tr['true_tE'],
                'true_u0': tr['true_u0'],
                'true_thetaE': tr['true_thetaE'],
                'true_frac_I': tr['true_frac_I'],
                'true_frac_G': tr['true_frac_G'],
                'natural_overlap_yr': tr['natural_overlap_yr'],
                'used_overlap_d': round(sinfo['ov_days'], 1),
                'n_gaia_al_v5': sinfo['n_gaia_al_v5'],
                'n_kmt_binned_used': sinfo['n_kmt_binned_used'],
                'n_kmt_sites_used': sinfo['n_kmt_sites_used'],
                'e_agis_mas': round(sinfo['e_agis_mas'], 4),
                'ruwe': tr['ruwe'],
                'status': 'evaluated',
                'candidate': bool(res.get('candidate', False)),
                'reject_stage': str(res.get('reject_stage', '')),
                'dchi2_joint_point': round(float(res.get('dchi2_joint_point', math.nan)), 3),
                'dchi2_phot_null': round(float(res.get('dchi2_phot_null', math.nan)), 3),
                'dchi2_al_null': round(float(res.get('dchi2_AL_null', math.nan)), 3),
                'ellis_t0': round(float(res.get('ellis_t0', math.nan)), 3) if math.isfinite(float(res.get('ellis_t0', math.nan))) else '',
                't0_err_over_tE': round(dt_t0, 4) if math.isfinite(dt_t0) else '',
                'seconds': round(time.monotonic() - ts, 3),
                'error': '',
            })
        except Exception as exc:
            results.append({
                'trial_id': tr['trial_id'],
                'pair_id': tr['pair_id'],
                'arm': tr['arm'],
                'draw_idx': tr['draw_idx'],
                'baseline_mode': bmode,
                'truth': tr['truth'],
                'pop_model': tr['pop_model'],
                'throat_radius_km': tr['throat_radius_km'],
                'gaia_source_id': sid,
                'field': tr['field'],
                'cadence_tier': tr['cadence_tier'],
                'usable_giant_primary': tr['usable_giant_primary'],
                'phot_g_mean_mag': tr['phot_g_mean_mag'],
                'd_s_kpc': tr['d_s_kpc'],
                'd_l_kpc': tr['d_l_kpc'],
                'v_perp_km_s': tr['v_perp_km_s'],
                'true_t0': tr['true_t0'],
                'true_tE': tr['true_tE'],
                'true_u0': tr['true_u0'],
                'true_thetaE': tr['true_thetaE'],
                'true_frac_I': tr['true_frac_I'],
                'true_frac_G': tr['true_frac_G'],
                'natural_overlap_yr': tr['natural_overlap_yr'],
                'used_overlap_d': round(sinfo['ov_days'], 1),
                'n_gaia_al_v5': sinfo['n_gaia_al_v5'],
                'n_kmt_binned_used': sinfo['n_kmt_binned_used'],
                'n_kmt_sites_used': sinfo['n_kmt_sites_used'],
                'e_agis_mas': round(sinfo['e_agis_mas'], 4),
                'ruwe': tr['ruwe'],
                'status': 'error',
                'candidate': False,
                'reject_stage': 'error',
                'dchi2_joint_point': '',
                'dchi2_phot_null': '',
                'dchi2_al_null': '',
                'ellis_t0': '',
                't0_err_over_tE': '',
                'seconds': round(time.monotonic() - ts, 3),
                'error': repr(exc),
            })
    return results


def _mcnemar_exact_p(b: int, c: int) -> float:
    """Two-sided exact McNemar p-value from discordant pair counts (b, c)."""
    n = b + c
    if n == 0:
        return 1.0
    from scipy.stats import binomtest
    return float(binomtest(b, n, 0.5).pvalue)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--lock-only', action='store_true')
    args = ap.parse_args()

    out_dir = ROOT / '03_validation/phase40/results'
    priv_dir = ROOT / '03_validation/phase40/raw_private'
    aud = pd.read_csv(out_dir / 'objective4_audit_100stars.csv', dtype={'gaia_source_id': str})
    cat = pd.read_csv(out_dir / 'cohort_100_catalog.csv', dtype={'gaia_source_id': str})
    kmt_acq = json.loads((out_dir / 'kmtnet_acquisition_summary.json').read_text())

    tdf = build_locked_trial_table(aud, cat, kmt_acq, out_dir)
    if args.lock_only:
        return

    coords = {str(r['gaia_source_id']): (float(r['gaia_ra']), float(r['gaia_dec'])) for r in cat.to_dict('records')}
    by_star: dict[str, list[dict]] = {}
    for tr in tdf.to_dict('records'):
        by_star.setdefault(str(tr['gaia_source_id']), []).append(tr)

    cache_dir = out_dir / 'injections_cache'
    cache_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    all_res = []
    todo = {}
    for sid, trs in sorted(by_star.items()):
        cp = cache_dir / f'{sid}.json'
        if cp.exists():
            cached = json.loads(cp.read_text())
            if len(cached) == len(trs):
                all_res.extend(cached)
                continue
        todo[sid] = trs
    print(f'[P40-INJ] Resuming: {len(by_star) - len(todo)}/{len(by_star)} stars cached, {len(todo)} to score.', flush=True)
    if todo:
        with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker, initargs=(str(priv_dir), coords)) as ex:
            futs = {ex.submit(_score_one_star, sid, trs): sid for sid, trs in todo.items()}
            for idx, fut in enumerate(as_completed(futs), 1):
                sid = futs[fut]
                rs = fut.result()
                (cache_dir / f'{sid}.json').write_text(json.dumps(rs) + '\n')
                all_res.extend(rs)
                n_err = sum(x['status'] != 'evaluated' for x in rs)
                n_el = sum(x['truth'] == 'ellis' and x['candidate'] for x in rs)
                n_el_tot = sum(x['truth'] == 'ellis' for x in rs)
                n_fp = sum(x['truth'] == 'point' and x['candidate'] for x in rs)
                print(f'[P40-INJ] Star {idx}/{len(todo)} ({sid}): Ellis={n_el}/{n_el_tot}, ptFP={n_fp}, err={n_err}, elapsed={time.time()-t0:.1f}s', flush=True)

    rdf = pd.DataFrame(all_res).sort_values(['arm', 'gaia_source_id', 'draw_idx', 'truth']).reset_index(drop=True)
    rdf_path = out_dir / 'objective5_trials.csv'
    rdf.to_csv(rdf_path, index=False, lineterminator='\n')

    # Summaries (Objective 5 + Objective 6)
    from scipy.stats import beta as beta_dist, fisher_exact

    def cp95(k, n):
        if n <= 0:
            return [0.0, 1.0]
        lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
        hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
        return [round(lo, 4), round(hi, 4)]

    arms_sum = {}
    for arm, sub in rdf.groupby('arm', sort=True):
        el = sub[sub['truth'] == 'ellis']
        pt = sub[sub['truth'] == 'point']
        el_p = el[el['usable_giant_primary']]
        pt_p = pt[pt['usable_giant_primary']]
        k_e, n_e = int(el['candidate'].sum()), int(len(el))
        k_p, n_p = int(pt['candidate'].sum()), int(len(pt))
        k_ep, n_ep = int(el_p['candidate'].sum()), int(len(el_p))
        k_pp, n_pp = int(pt_p['candidate'].sum()), int(len(pt_p))
        arms_sum[arm] = {
            'n_stars': int(el['gaia_source_id'].nunique()),
            'ellis_k': k_e, 'ellis_n': n_e, 'ellis_rate': round(k_e / n_e, 4) if n_e else None,
            'ellis_ci95': cp95(k_e, n_e),
            'point_fp_k': k_p, 'point_fp_n': n_p,
            'primary_only_ellis_k': k_ep, 'primary_only_ellis_n': n_ep,
            'primary_only_ellis_rate': round(k_ep / n_ep, 4) if n_ep else None,
            'primary_only_point_fp_k': k_pp,
            'n_errors': int((sub['status'] != 'evaluated').sum()),
        }

    # Objective 6A: Controlled paired truncation test (full vs trunc_2p11yr)
    pf = rdf[(rdf['arm'] == 'dur_pair_full') & (rdf['truth'] == 'ellis')].set_index('gaia_source_id')
    pt_t = rdf[(rdf['arm'] == 'dur_pair_trunc_2p11yr') & (rdf['truth'] == 'ellis')].set_index('gaia_source_id')
    common = sorted(set(pf.index) & set(pt_t.index))
    full_only = sum(bool(pf.loc[s, 'candidate']) and (not bool(pt_t.loc[s, 'candidate'])) for s in common)
    trunc_only = sum((not bool(pf.loc[s, 'candidate'])) and bool(pt_t.loc[s, 'candidate']) for s in common)
    both_det = sum(bool(pf.loc[s, 'candidate']) and bool(pt_t.loc[s, 'candidate']) for s in common)
    neither = sum((not bool(pf.loc[s, 'candidate'])) and (not bool(pt_t.loc[s, 'candidate'])) for s in common)
    dur_trunc = {
        'n_paired_stars': len(common),
        'full_det': int(both_det + full_only),
        'trunc_2p11yr_det': int(both_det + trunc_only),
        'full_only': int(full_only),
        'trunc_only': int(trunc_only),
        'both_det': int(both_det),
        'neither': int(neither),
        'mcnemar_exact_p': round(_mcnemar_exact_p(full_only, trunc_only), 5),
        'med_full_overlap_d': round(float(pf.loc[common, 'used_overlap_d'].median()), 1) if common else None,
        'med_trunc_overlap_d': round(float(pt_t.loc[common, 'used_overlap_d'].median()), 1) if common else None,
    }

    # Objective 6B: Blending paired test (f_proxy vs unblended f=1.0)
    bl0 = rdf[(rdf['arm'] == 'halo_a1M_full_fproxy') & (rdf['draw_idx'] == 0) & (rdf['truth'] == 'ellis')].set_index('gaia_source_id')
    ub0 = rdf[(rdf['arm'] == 'halo_a1M_full_unblended') & (rdf['truth'] == 'ellis')].set_index('gaia_source_id')
    cb = sorted(set(bl0.index) & set(ub0.index))
    ub_only = sum(bool(ub0.loc[s, 'candidate']) and (not bool(bl0.loc[s, 'candidate'])) for s in cb)
    bl_only = sum((not bool(ub0.loc[s, 'candidate'])) and bool(bl0.loc[s, 'candidate']) for s in cb)
    blend_test = {
        'n_paired_stars': len(cb),
        'unblended_det': int(ub0.loc[cb, 'candidate'].sum()) if cb else 0,
        'fproxy_det': int(bl0.loc[cb, 'candidate'].sum()) if cb else 0,
        'unblended_only': int(ub_only),
        'fproxy_only': int(bl_only),
        'mcnemar_exact_p': round(_mcnemar_exact_p(ub_only, bl_only), 5),
        'med_f_proxy': round(float(bl0.loc[cb, 'true_frac_I'].median()), 3) if cb else None,
    }

    # Objective 6C: Between-star natural overlap comparison on primary halo a=1M arm
    main_el = rdf[(rdf['arm'] == 'halo_a1M_full_fproxy') & (rdf['truth'] == 'ellis')].copy()
    ov_med = float(main_el['used_overlap_d'].median()) if len(main_el) else 0.0
    hi_ov = main_el[main_el['used_overlap_d'] >= ov_med]
    lo_ov = main_el[main_el['used_overlap_d'] < ov_med]
    _, p_fish = fisher_exact([
        [int(hi_ov['candidate'].sum()), int((~hi_ov['candidate']).sum())],
        [int(lo_ov['candidate'].sum()), int((~lo_ov['candidate']).sum())],
    ]) if (len(hi_ov) and len(lo_ov)) else (1.0, 1.0)
    nat_ov_cmp = {
        'split_days': round(ov_med, 1),
        'high_ov_det': int(hi_ov['candidate'].sum()), 'high_ov_n': int(len(hi_ov)),
        'low_ov_det': int(lo_ov['candidate'].sum()), 'low_ov_n': int(len(lo_ov)),
        'fisher_exact_p': round(float(p_fish), 5),
    }

    summary = {
        'namespace': NS_P40,
        'total_trials': int(len(rdf)),
        'total_errors': int((rdf['status'] != 'evaluated').sum()),
        'total_point_lens_fp': int(rdf[rdf['truth'] == 'point']['candidate'].sum()),
        'total_point_lens_n': int((rdf['truth'] == 'point').sum()),
        'elapsed_s': round(time.time() - t0, 1),
        'arms': arms_sum,
        'objective6_paired_truncation': dur_trunc,
        'objective6_paired_blending': blend_test,
        'objective6_natural_overlap_split': nat_ov_cmp,
    }
    (out_dir / 'objective5_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== P40 OBJECTIVES 5 & 6 COMPLETE ===')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
