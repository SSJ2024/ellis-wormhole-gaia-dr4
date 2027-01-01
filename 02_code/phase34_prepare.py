"""Phase 34: Signal-blind preparation, archive extraction, synthesis, and cryptographic lock split.

Zero measured fluxes, magnitudes, centroids, residuals, or sealed records are read or emitted.
Outputs are split into two disjoint directories so scoring workers never see hidden truths:
  - blind_inputs/  (BLIND_INPUT_LOCK.sha256): opaque trial IDs, observables, job table only.
  - truth/         (TRUTH_LOCK.sha256): hidden trial_kind and true physical parameters only.
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import os
import pathlib
import platform
import shutil
import sys
import zipfile

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
import pandas as pd
import scipy

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dev_fit as F
import phase19_ephem as E19
import phase19_models as M19
import phase30_detector as D30
import phase30_sim_gate as S30
import phase32_common as C32
from prepare import DAY_NS, arr

NS = 'ellis-p34-sim-v1'
COHORT_RANK_NS = 'ellis-p34-cadence-v1'
COHORT_KEY_SHA256 = 'e2381f757e66e7e993c2c3a2a29ff867e746e2aaf7abf85d63febd760c1909cc'
P22_CFG = pathlib.Path('03_validation/phase22/phase22_config.json')
P34_DIR = pathlib.Path('03_validation/phase34')

G_ZP_APPROX = S30.G_ZP_APPROX
FLOOR_F_OPT = 0.005
FLOOR_F_G = S30.FLOOR_F_G
FLOOR_A_G = S30.FLOOR_A_G
AA_SAFE = tuple(S30.AA_SAFE)
PP_SAFE = tuple(S30.PP_SAFE)
ZTF_SAFE = ('gaia_source_id', 'oid', 'band', 'mjd', 'mag_err')

assert 'centroid_pos_al' not in AA_SAFE and 'g_flux' not in PP_SAFE
assert 'mag' not in ZTF_SAFE and 'flux' not in ZTF_SAFE

TRIAL_KINDS = (
    'bright_ref_120',
    'bright_late_30',
    'bright_late_60',
    'bright_late_120',
    'bright_early_120',
    'dim_wing_late_120',
    'pure_null',
    'point_late_120',
    'compound_late_120',
)
ELLIS_KINDS = (
    'bright_ref_120',
    'bright_late_30',
    'bright_late_60',
    'bright_late_120',
    'bright_early_120',
    'dim_wing_late_120',
)
CONTROL_KINDS = ('pure_null', 'point_late_120', 'compound_late_120')
FORBIDDEN_BLIND_KEYS = frozenset({
    'trial_kind', 'true_t0', 'true_tE', 'true_u0', 'true_phi', 'true_piE',
    'true_thetaE', 'sign', 'fs_ground', 'anchor_window_t0', 'al_shift',
    'ratio_ztf', 'ratio_gaia_g', 'suite', 'truth',
})


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: str | pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def parse_sha_lock(path: str | pathlib.Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for ln in pathlib.Path(path).read_text().splitlines():
        ln = ln.strip()
        if not ln:
            continue
        dig, name = ln.split(None, 1)
        out[name.strip().lstrip('./')] = dig.strip()
    return out


def rng_for(tag: str) -> np.random.Generator:
    seed = int.from_bytes(hashlib.sha256(f'{NS}:{tag}'.encode('ascii')).digest()[:8], 'big')
    return np.random.default_rng(seed)


def make_opaque_trial_id(sid: str, trial_kind: str) -> str:
    dig = hashlib.sha256(f'{NS}:opaque:{sid}:{trial_kind}'.encode('ascii')).hexdigest()[:16]
    return f'T_{dig}'


def bin_ztf_raw(
    mjd_raw: np.ndarray,
    f_raw: np.ndarray,
    fe_raw: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """0.5-day inverse-variance binning matching phase32_real_search.load_ztf_real_band verbatim."""
    mjd_raw = np.asarray(mjd_raw, dtype=float)
    f_raw = np.asarray(f_raw, dtype=float)
    fe_raw = np.asarray(fe_raw, dtype=float)
    bins = np.floor(mjd_raw * 2.0).astype(np.int64)
    mjd_b, f_b, fe_b = [], [], []
    for b_id in np.unique(bins):
        m = bins == b_id
        w = 1.0 / (fe_raw[m] ** 2)
        wsum = float(np.sum(w))
        mjd_b.append(float(np.sum(mjd_raw[m] * w) / wsum))
        f_b.append(float(np.sum(f_raw[m] * w) / wsum))
        fe_b.append(float(np.sqrt(1.0 / wsum)))
    return (
        np.asarray(mjd_b, dtype=float),
        np.asarray(f_b, dtype=float),
        np.asarray(fe_b, dtype=float),
    )


def normalize_and_calibrate_ztf_binned(
    mjd_arr: np.ndarray,
    f_arr: np.ndarray,
    fe_arr: np.ndarray,
    ra: float,
    dec: float,
    t0_ref: int | float | None = None,
    tE_ref: int | float | None = None,
    floor_f_opt: float = FLOOR_F_OPT,
) -> tuple[pd.DataFrame, dict]:
    """Exact post-bin normalization, floor, P2P-MAD calibration, and parallax from load_ztf_real_band."""
    mjd_arr = np.asarray(mjd_arr, dtype=float)
    f_arr = np.asarray(f_arr, dtype=float)
    fe_arr = np.asarray(fe_arr, dtype=float)
    t_arr = mjd_arr - 55197.0

    if t0_ref is not None and tE_ref is not None:
        out_m = np.abs(t_arr - float(t0_ref)) > float(tE_ref)
        f_ref = float(np.median(f_arr[out_m])) if int(out_m.sum()) >= 20 else float(np.median(f_arr))
    else:
        f_ref = float(np.median(f_arr))
    if not (math.isfinite(f_ref) and f_ref > 0.0):
        raise ValueError(f'nonpositive/nonfinite ZTF f_ref: {f_ref}')
    f_rel = f_arr / f_ref
    fe_rel = np.hypot(fe_arr / f_ref, floor_f_opt * np.maximum(f_rel, 1.0))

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
        'n_binned': len(od),
        'f_ref': f_ref,
        'k_p2p': float(k_p2p) if np.isfinite(k_p2p) else float('nan'),
        'n_p2p_pairs': int(n_pairs),
        'mad_scale': mad_scale,
    }


def preprocess_ztf_from_raw_flux(
    mjd_raw: np.ndarray,
    f_raw: np.ndarray,
    fe_raw: np.ndarray,
    ra: float,
    dec: float,
    t0_ref: int | float | None = None,
    tE_ref: int | float | None = None,
    floor_f_opt: float = FLOOR_F_OPT,
) -> tuple[pd.DataFrame, dict]:
    mjd_b, f_b, fe_b = bin_ztf_raw(mjd_raw, f_raw, fe_raw)
    od, info = normalize_and_calibrate_ztf_binned(
        mjd_b, f_b, fe_b, ra, dec, t0_ref=t0_ref, tE_ref=tE_ref, floor_f_opt=floor_f_opt,
    )
    info['n_raw_clean'] = int(len(mjd_raw))
    return od, info


def load_gaia_timing_v5(
    aa_path: pathlib.Path,
    pp_path: pathlib.Path,
    ra: float,
    dec: float,
    gmag: float,
) -> tuple[pd.DataFrame, pd.DataFrame, float, dict]:
    """Signal-blind Gaia DR4 v5 timing/geometry loader matching load_gaia_real_v5 CCD filtering.

    Reads strictly usecols=AA_SAFE / PP_SAFE (never centroid_pos_al or g_flux).
    Omits centroid residual 5-sigma clip because real centroids remain sealed.
    """
    aa = pd.read_csv(aa_path, usecols=list(AA_SAFE), dtype={'source_id': str, 'transit_id': str})
    pp = pd.read_csv(pp_path, usecols=list(PP_SAFE), dtype={'source_id': str, 'transit_id': str})

    al_rows = []
    n_tr_clean_header = 0
    n_tr_dropped_v5 = 0
    for r in aa.itertuples(index=False):
        tf = int(r.transit_proc_flags) & 65535
        corr = float(r.obs_time_bary_corr)
        en = float(r.agis_source_excess_noise)
        pf_al = float(r.parallax_factor_al)
        pf_ac = float(r.parallax_factor_ac)
        clean_tr = not (
            bool(tf & 32768)
            or ((tf >> 4) & 7) == 0
            or bool(r.multipeak)
            or bool(r.blended)
            or not np.isfinite([corr, en]).all()
            or en < 0.0
        )
        if clean_tr:
            n_tr_clean_header += 1
        else:
            continue
        t = arr(r.obs_time_tcb) / DAY_NS + corr / DAY_NS
        phi = np.deg2rad(arr(r.scan_pos_angle))
        sig = arr(r.centroid_pos_error_al)
        fl = arr(r.ccd_proc_flags)
        sel = []
        for i in range(1, 10):
            if not np.isfinite([t[i], phi[i], sig[i], fl[i], pf_al, pf_ac]).all() or sig[i] <= 0.0:
                continue
            cf = int(fl[i]) & 65535
            if not D30.is_clean_ccd_flag_v5(cf):
                continue
            sel.append((t[i], math.sin(phi[i]), math.cos(phi[i]), 1.0 / (sig[i] ** 2)))
        if len(sel) < D30.MIN_AF_CCDS_V5:
            n_tr_dropped_v5 += 1
            continue
        wt = sum(x[3] for x in sel)
        tbar = sum(x[0] * x[3] for x in sel) / wt
        # Matches load_gaia_real_v5 weighted dot product for sin/cos
        s_bar = sum(x[1] * x[3] for x in sel) / wt
        c_bar = sum(x[2] * x[3] for x in sel) / wt
        al_rows.append({
            'transit_id': str(r.transit_id),
            't': tbar,
            't_native': tbar - corr / DAY_NS,
            'sigma': math.sqrt(1.0 / wt),
            'sin': s_bar,
            'cos': c_bar,
            'parallax_factor_al': pf_al,
            'parallax_factor_ac': pf_ac,
            'agis_source_excess_noise': en,
            'n_ccd': len(sel),
        })
    ga = pd.DataFrame(al_rows)
    if ga.empty:
        raise ValueError('No clean Gaia AL transits after v5 filter')
    e_agis = float(np.median(ga['agis_source_excess_noise']))
    gp_map = pp.set_index(pp['transit_id'].astype(str))
    f0_approx = 10.0 ** (-0.4 * (gmag - G_ZP_APPROX))
    g_rows = []
    keep_tids = set()
    for r in ga.itertuples(index=False):
        if r.transit_id not in gp_map.index:
            continue
        gr = gp_map.loc[r.transit_id]
        if isinstance(gr, pd.DataFrame):
            raise ValueError(f'Duplicate transit_id in Gaia G response: {r.transit_id}')
        gt = float(gr['g_obs_time'])
        ge = float(gr['g_flux_error'])
        gn = int(gr['g_n_obs'])
        if not np.isfinite([gt, ge]).all() or ge <= 0.0 or gn <= 0 or abs(r.t - gt) * 86400.0 >= 90.0:
            continue
        keep_tids.add(r.transit_id)
        g_rows.append({
            'transit_id': r.transit_id,
            'g_obs_time': gt,
            'g_flux_error': ge / f0_approx,
        })
    ga = ga[ga['transit_id'].isin(keep_tids)].sort_values('t').reset_index(drop=True)
    gp = pd.DataFrame(g_rows).sort_values('g_obs_time').reset_index(drop=True)
    if len(ga) != len(gp) or len(ga) < 20:
        raise ValueError(f'Too few paired Gaia transits: {len(ga)}')
    pe_ga, pn_ga = E19.earth_parallax_en(ga['t'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    pe_gp, pn_gp = E19.earth_parallax_en(gp['g_obs_time'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    ga['p_e'] = pe_ga
    ga['p_n'] = pn_ga
    gp['p_e'] = pe_gp
    gp['p_n'] = pn_gp
    stats = {
        'n_tr_clean_header': n_tr_clean_header,
        'n_tr_dropped_v5_flags_or_single': n_tr_dropped_v5,
        'n_ga_paired': len(ga),
        'e_agis_mas': e_agis,
    }
    return ga, gp, e_agis, stats


def build_ztf_clean_timing(zt_sub: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Deduplicate ZTF timing rows identically to phase32_real_search.load_ztf_real_band."""
    sub = (
        zt_sub[['mjd', 'mag_err']].astype(float)
        .sort_values(['mjd', 'mag_err'])
        .drop_duplicates(subset=['mjd'], keep='first')
        .sort_values('mjd')
        .reset_index(drop=True)
    )
    mjd_raw = sub['mjd'].to_numpy(float)
    me_raw = sub['mag_err'].to_numpy(float)
    mask = np.isfinite(mjd_raw) & np.isfinite(me_raw) & (me_raw > 0.0) & (me_raw < 1.0)
    mjd_raw = mjd_raw[mask]
    me_raw = me_raw[mask]
    if len(mjd_raw) < 20:
        raise ValueError(f'Too few clean ZTF timing rows: {len(mjd_raw)}')
    fe_raw = E19.LN10_OVER_2P5 * me_raw
    return mjd_raw, fe_raw


def draw_star_spec(
    sid: str,
    qual_120_t0s: list[int],
    n_ga: int,
    n_gp: int,
    ztf_raw_lens: dict[str, int],
    ztf_bin_lens: dict[str, int],
) -> tuple[dict, dict]:
    """Draw independent reproducible geometry and shared underlying noise vectors for one star."""
    if not qual_120_t0s:
        raise ValueError(f'Star {sid} has no qualifying 120-day window')
    u_geo = rng_for(f'geo:{sid}')
    u_noise = rng_for(f'noise:{sid}')
    sorted_t0s = sorted(int(x) for x in qual_120_t0s)
    anchor_c = int(u_geo.choice(sorted_t0s))
    anchor_jitter = float(u_geo.uniform(-8.0, 8.0))
    params = {
        'anchor_window_t0': anchor_c,
        'anchor_jitter_d': anchor_jitter,
        't0_anchor': float(anchor_c + anchor_jitter),
        't0_late': float(u_geo.uniform(3050.0, 3500.0)),
        't0_early': float(u_geo.uniform(1900.0, 3050.0)),
        'u0': float(u_geo.uniform(0.10, 0.35)),
        'phi': float(u_geo.uniform(0.0, 2.0 * math.pi)),
        'piE': float(u_geo.uniform(0.05, 0.35)),
        'sign': float(u_geo.choice([1.0, -1.0])),
        'u0_dim': float(u_geo.uniform(1.15, 1.85)),
    }
    noise = {
        'z_al': u_noise.standard_normal(n_ga),
        'z_g': u_noise.standard_normal(n_gp),
        'z_ztf_raw': {b: u_noise.standard_normal(ztf_raw_lens[b]) for b in sorted(ztf_raw_lens)},
        'z_ztf_floor': {b: u_noise.standard_normal(ztf_bin_lens[b]) for b in sorted(ztf_bin_lens)},
    }
    return params, noise


def trial_truth_row(field: str, sid: str, opaque_id: str, params: dict, trial_kind: str) -> dict:
    base = {
        'opaque_trial_id': opaque_id,
        'field': field,
        'gaia_source_id': sid,
        'trial_kind': trial_kind,
        'anchor_window_t0': params['anchor_window_t0'],
        'fs_ground': 1.0,
    }
    if trial_kind == 'bright_ref_120':
        return {**base, 'true_t0': params['t0_anchor'], 'true_tE': 120.0, 'true_u0': params['u0'],
                'true_phi': params['phi'], 'true_piE': params['piE'], 'true_thetaE': 4.0, 'sign': params['sign']}
    if trial_kind == 'bright_late_30':
        return {**base, 'true_t0': params['t0_late'], 'true_tE': 30.0, 'true_u0': params['u0'],
                'true_phi': params['phi'], 'true_piE': params['piE'], 'true_thetaE': 4.0, 'sign': params['sign']}
    if trial_kind == 'bright_late_60':
        return {**base, 'true_t0': params['t0_late'], 'true_tE': 60.0, 'true_u0': params['u0'],
                'true_phi': params['phi'], 'true_piE': params['piE'], 'true_thetaE': 4.0, 'sign': params['sign']}
    if trial_kind == 'bright_late_120':
        return {**base, 'true_t0': params['t0_late'], 'true_tE': 120.0, 'true_u0': params['u0'],
                'true_phi': params['phi'], 'true_piE': params['piE'], 'true_thetaE': 4.0, 'sign': params['sign']}
    if trial_kind == 'bright_early_120':
        return {**base, 'true_t0': params['t0_early'], 'true_tE': 120.0, 'true_u0': params['u0'],
                'true_phi': params['phi'], 'true_piE': params['piE'], 'true_thetaE': 4.0, 'sign': params['sign']}
    if trial_kind == 'dim_wing_late_120':
        return {**base, 'true_t0': params['t0_late'], 'true_tE': 120.0, 'true_u0': params['u0_dim'],
                'true_phi': params['phi'], 'true_piE': params['piE'], 'true_thetaE': 4.0, 'sign': params['sign']}
    if trial_kind == 'pure_null':
        return {**base, 'true_t0': params['t0_late'], 'true_tE': 120.0, 'true_u0': 0.2,
                'true_phi': 0.0, 'true_piE': 0.0, 'true_thetaE': 0.0, 'sign': 1.0}
    if trial_kind in ('point_late_120', 'compound_late_120'):
        return {**base, 'true_t0': params['t0_late'], 'true_tE': 120.0, 'true_u0': params['u0'],
                'true_phi': params['phi'], 'true_piE': params['piE'], 'true_thetaE': 4.0, 'sign': params['sign']}
    raise ValueError(f'Unknown trial_kind: {trial_kind}')


def synthesize_coherent_trial(
    ga: pd.DataFrame,
    gp: pd.DataFrame,
    e_agis: float,
    ztf_raw: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    noise: dict,
    truth_row: dict,
) -> dict:
    """Synthesize one coherent event across Gaia AL, Gaia G, and all qualified ZTF bands.

    ztf_raw[band] = (mjd_raw, fe_raw, pe_raw, pn_raw).
    """
    kind = truth_row['trial_kind']
    t0 = float(truth_row['true_t0'])
    tE = float(truth_row['true_tE'])
    u0 = float(truth_row['true_u0'])
    phi = float(truth_row['true_phi'])
    piE = float(truth_row['true_piE'])
    th = float(truth_row['true_thetaE'])
    sgn = float(truth_row['sign'])
    par = np.array([t0, math.log(tE), math.log(abs(u0)), phi, piE], dtype=float)

    ta = ga['t'].to_numpy(float)
    sin_a = ga['sin'].to_numpy(float)
    cos_a = ga['cos'].to_numpy(float)
    ae = ga['p_e'].to_numpy(float)
    an = ga['p_n'].to_numpy(float)
    psi = np.arctan2(sin_a, cos_a)
    swa = np.hypot(ga['sigma'].to_numpy(float), FLOOR_A_G)
    swa_eff = np.hypot(swa, e_agis)

    tg = gp['g_obs_time'].to_numpy(float)
    ge = gp['g_flux_error'].to_numpy(float)
    gpe = gp['p_e'].to_numpy(float)
    gpn = gp['p_n'].to_numpy(float)
    sfg = np.hypot(ge, FLOOR_F_G)

    if kind in ELLIS_KINDS or kind == 'point_late_120':
        mkey = 'point' if kind == 'point_late_120' else 'ellis'
        _, _, ug = F.track(tg, gpe, gpn, par, sgn)
        rat_g, _ = F.MODELS[mkey](ug)
        ue, un, ua = F.track(ta, ae, an, par, sgn)
        _, sc = F.MODELS[mkey](ua)
        al_shift = th * sc * (ue * sin_a + un * cos_a)
        ztf_rats = {}
        for b, (mjd_r, _, pe_r, pn_r) in sorted(ztf_raw.items()):
            t_r = mjd_r - 55197.0
            _, _, uz = F.track(t_r, pe_r, pn_r, par, sgn)
            rz, _ = F.MODELS[mkey](uz)
            ztf_rats[b] = rz
    elif kind == 'pure_null':
        rat_g = np.ones_like(tg)
        al_shift = np.zeros_like(ta)
        ztf_rats = {b: np.ones_like(v[0]) for b, v in sorted(ztf_raw.items())}
    elif kind == 'compound_late_120':
        # Matches phase29_sim_gate.synthesize lines 327-339 verbatim
        _, _, ug = F.track(tg, gpe, gpn, par, sgn)
        mg, _ = F.MODELS['point'](ug)
        tn_g = (tg - tg.mean()) / max(0.5 * float(np.ptp(tg)), 1.0)
        rat_g = np.maximum(mg + 1.6 * (0.04 * tn_g + 0.05 * tn_g ** 2), 0.1)
        ue, un, ua = F.track(ta, ae, an, par, sgn)
        _, sc = F.MODELS['point'](ua)
        al_shift = th * sc * (ue * sin_a + un * cos_a) + 0.45 * np.sin(3.0 * psi) - 0.30 * np.cos(3.0 * psi)
        ztf_rats = {}
        for b, (mjd_r, _, pe_r, pn_r) in sorted(ztf_raw.items()):
            t_r = mjd_r - 55197.0
            _, _, uz = F.track(t_r, pe_r, pn_r, par, sgn)
            mz, _ = F.MODELS['point'](uz)
            tn_z = (t_r - t_r.mean()) / max(0.5 * float(np.ptp(t_r)), 1.0)
            ztf_rats[b] = np.maximum(mz + 1.0 * (0.04 * tn_z + 0.05 * tn_z ** 2), 0.1)
    else:
        raise ValueError(f'Unknown trial_kind: {kind}')

    if kind == 'dim_wing_late_120':
        # Safety check: physical Ellis dimming wing must actually produce mu < 1
        if float(np.min(rat_g)) >= 1.0 and all(float(np.min(r)) >= 1.0 for r in ztf_rats.values()):
            # Still possible if all epochs miss |u| in (1.15, 2.3), so verify model curve directly
            u_check = np.linspace(1.15, 2.0, 50)
            m_check, _ = F.MODELS['ellis'](u_check)
            assert float(np.min(m_check)) < 1.0, 'lens.ellis dimming wing invariant violated!'

    wa = al_shift + noise['z_al'] * swa_eff
    gp_f = rat_g + noise['z_g'] * sfg
    ztf_binned = {}
    for b, (mjd_r, fe_r, _, _) in sorted(ztf_raw.items()):
        f_r = ztf_rats[b] + noise['z_ztf_raw'][b] * fe_r
        mjd_b, f_b, fe_b = bin_ztf_raw(mjd_r, f_r, fe_r)
        # Post-bin baseline systematic floor noise matched to load_ztf_real_band FLOOR_F_OPT
        f_b = f_b + noise['z_ztf_floor'][b] * FLOOR_F_OPT
        ztf_binned[b] = (mjd_b, f_b, fe_b)
    return {'wa': wa, 'gp_f': gp_f, 'ztf_binned': ztf_binned}


def verify_cohort_and_locks(p34_dir: pathlib.Path = P34_DIR) -> tuple[pd.DataFrame, pd.DataFrame, list[dict]]:
    key_bytes = (p34_dir / 'cohort_100_key.csv').read_bytes()
    actual_sha = sha256_bytes(key_bytes)
    if actual_sha != COHORT_KEY_SHA256:
        raise RuntimeError(f'cohort_100_key.csv SHA mismatch: {actual_sha} != {COHORT_KEY_SHA256}')
    cohort = pd.read_csv(p34_dir / 'cohort_100.csv', dtype={'gaia_source_id': str})
    jobs = pd.read_csv(
        p34_dir / 'job_lock.csv',
        dtype={'gaia_source_id': str, 'ztf_oid': str, 't0_tcb': str, 'tE_days': str},
    )
    batches = json.loads((p34_dir / 'BATCH_SOURCES.json').read_text())

    # Verify exact key payload matches cohort_100.csv order
    rebuilt = ''.join(f'{r.field},{r.gaia_source_id}\n' for r in cohort.itertuples(index=False)).encode('ascii')
    if sha256_bytes(rebuilt) != COHORT_KEY_SHA256:
        raise RuntimeError('cohort_100.csv order/keys do not match locked SHA-256')
    assert len(cohort) == 100 and cohort['gaia_source_id'].is_unique
    full = jobs[jobs['mode'].eq('FULL_BAND_CURVE')]
    win = jobs[jobs['mode'].eq('WINDOW_3TE')]
    assert len(full) == 224 and full['band'].value_counts().to_dict() == {'zr': 99, 'zg': 97, 'zi': 28}
    assert len(win) == 1842
    dist_w = win[['gaia_source_id', 't0_tcb', 'tE_days']].drop_duplicates()
    assert len(dist_w) == 897
    assert dist_w['tE_days'].value_counts().to_dict() == {'120': 875, '60': 22}
    return cohort, jobs, batches


def _extract_batch_signal_blind(
    bs: dict,
    selected_rows: pd.DataFrame,
    dest_dir: pathlib.Path,
    artifact_root: pathlib.Path | None,
) -> dict[str, dict]:
    """Extract strictly signal-blind ztf_times.csv subset and raw_gaia AA/PP receipts for one batch."""
    batch_name = bs['batch']
    if bs['full_archive_committed']:
        tmp_zip = dest_dir / '_tmp_arc.zip'
        with tmp_zip.open('wb') as out_f:
            for part in bs['full_archive_parts']:
                with open(part, 'rb') as in_f:
                    shutil.copyfileobj(in_f, out_f, 1 << 20)
        got_sha = sha256_file(tmp_zip)
        if got_sha != bs['full_archive_sha256']:
            raise RuntimeError(f'Archive SHA mismatch for {batch_name}: {got_sha} != {bs["full_archive_sha256"]}')
        with zipfile.ZipFile(tmp_zip) as zf:
            names = set(zf.namelist())
            sb_lock_bytes = zf.read('STAGE_B_LOCK.sha256')
            sa_lock_bytes = zf.read('STAGE_A_LOCK.sha256')
            raw_lock_bytes = zf.read('RAW_RECEIPTS.sha256')
            reader = zf.read
            result = _process_batch_reader(bs, selected_rows, dest_dir, names, sa_lock_bytes, sb_lock_bytes, raw_lock_bytes, reader)
        tmp_zip.unlink()
        return result

    if artifact_root is None:
        raise FileNotFoundError(f'Batch {batch_name} requires --artifact-root containing {bs["artifact_name"]}')
    bdir = artifact_root / f"wave{bs['wave']}_{bs['batch_name']}"
    if not bdir.is_dir():
        raise FileNotFoundError(f'Missing extracted artifact dir: {bdir}')
    names = {str(p.relative_to(bdir)) for p in bdir.rglob('*') if p.is_file()}
    sa_lock_bytes = (bdir / 'STAGE_A_LOCK.sha256').read_bytes()
    sb_lock_bytes = (bdir / 'STAGE_B_LOCK.sha256').read_bytes()
    raw_lock_bytes = (bdir / 'RAW_RECEIPTS.sha256').read_bytes()
    return _process_batch_reader(bs, selected_rows, dest_dir, names, sa_lock_bytes, sb_lock_bytes, raw_lock_bytes, lambda n: (bdir / n).read_bytes())


def _process_batch_reader(
    bs: dict,
    selected_rows: pd.DataFrame,
    dest_dir: pathlib.Path,
    names: set[str],
    sa_lock_bytes: bytes,
    sb_lock_bytes: bytes,
    raw_lock_bytes: bytes,
    reader,
) -> dict[str, dict]:
    batch_name = bs['batch']
    assert sha256_bytes(sa_lock_bytes) == bs['stage_a_lock_sha256'], f'STAGE_A_LOCK mismatch in {batch_name}'
    assert sha256_bytes(sb_lock_bytes) == bs['stage_b_lock_sha256'], f'STAGE_B_LOCK mismatch in {batch_name}'

    sb_map = {}
    for ln in sb_lock_bytes.decode().splitlines():
        if ln.strip():
            d, n = ln.split(None, 1)
            sb_map[n.strip().lstrip('./')] = d.strip()
    assert sha256_bytes(raw_lock_bytes) == sb_map['RAW_RECEIPTS.sha256'], f'RAW_RECEIPTS mismatch in {batch_name}'

    raw_map = {}
    for ln in raw_lock_bytes.decode().splitlines():
        if ln.strip():
            d, n = ln.split(None, 1)
            raw_map[n.strip().lstrip('./')] = d.strip()

    # Verify and extract ONLY allowlisted columns of ztf_times.csv for selected stars
    zt_bytes = reader('ztf_times.csv')
    assert sha256_bytes(zt_bytes) == sb_map['ztf_times.csv'], f'ztf_times.csv SHA mismatch in {batch_name}'
    zt_header = zt_bytes.splitlines()[0].decode('utf-8-sig').split(',')
    zt_header = [h.strip() for h in zt_header]
    assert 'mag' not in zt_header and 'flux' not in zt_header, f'Forbidden column in ztf_times.csv: {zt_header}'

    sel_sids = set(selected_rows['gaia_source_id'].astype(str))
    zt_dir = dest_dir / 'ztf_times'
    zt_dir.mkdir(parents=True, exist_ok=True)
    zt_out = zt_dir / f"wave{bs['wave']}_{bs['batch_name']}.csv"
    idx = {c: zt_header.index(c) for c in ZTF_SAFE}
    with zt_out.open('w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(ZTF_SAFE)
        for line in zt_bytes.decode('utf-8-sig').splitlines()[1:]:
            if not line:
                continue
            vals = next(csv.reader([line]))
            if vals[idx['gaia_source_id']].strip() in sel_sids:
                w.writerow([vals[idx[c]].strip() for c in ZTF_SAFE])

    # Extract ONLY selected stars' raw_gaia AA/PP receipts and verify every single SHA
    rg_dir = dest_dir / 'raw_gaia'
    rg_dir.mkdir(parents=True, exist_ok=True)
    out_meta: dict[str, dict] = {}
    for r in selected_rows.itertuples(index=False):
        field = str(r.field)
        sid = str(r.gaia_source_id)
        for tag in ('gaia_al', 'gaia_g'):
            stem = f'{field}_{sid}_{tag}'
            cands = [f'raw_gaia/{stem}.response'] + [f'raw_gaia/{stem}_r{i}.response' for i in range(1, 6)]
            for resp_rel in cands:
                if resp_rel not in names:
                    continue
                meta_rel = resp_rel[:-len('.response')] + '.json'
                assert meta_rel in names, f'Unpaired receipt {resp_rel} in {batch_name}'
                rb = reader(resp_rel)
                mb = reader(meta_rel)
                assert sha256_bytes(rb) == raw_map[resp_rel], f'SHA mismatch for {resp_rel}'
                assert sha256_bytes(mb) == raw_map[meta_rel], f'SHA mismatch for {meta_rel}'
                info = json.loads(mb.decode())
                assert info.get('sha256') == sha256_bytes(rb) and info.get('bytes') == len(rb)
                if info.get('derived_from_bulk'):
                    parent_rel = f"raw_gaia_bulk/{info['derived_from_bulk']}.response"
                    if parent_rel in names:
                        assert sha256_bytes(reader(parent_rel)) == info['parent_sha256'], f'Bulk parent mismatch: {parent_rel}'
                (rg_dir / pathlib.Path(resp_rel).name).write_bytes(rb)
                (rg_dir / pathlib.Path(meta_rel).name).write_bytes(mb)
        aa_path = C32.resolve_receipt_path(rg_dir, f'{field}_{sid}_gaia_al')
        pp_path = C32.resolve_receipt_path(rg_dir, f'{field}_{sid}_gaia_g')
        out_meta[sid] = {'aa_path': aa_path, 'pp_path': pp_path, 'ztf_csv': zt_out}
    return out_meta


def prepare(
    out_root: str | pathlib.Path,
    p34_dir: str | pathlib.Path = P34_DIR,
    artifact_root: str | pathlib.Path | None = None,
) -> dict:
    out_root = pathlib.Path(out_root)
    p34_dir = pathlib.Path(p34_dir)
    art_root = pathlib.Path(artifact_root) if artifact_root else None
    cohort, base_jobs, batches = verify_cohort_and_locks(p34_dir)

    blind_dir = out_root / 'blind_inputs'
    truth_dir = out_root / 'truth'
    stage_dir = out_root / '_staging_blind'
    for d in (blind_dir / 'stars', blind_dir / 'arrays', truth_dir, stage_dir):
        d.mkdir(parents=True, exist_ok=True)

    batch_map = {b['batch']: b for b in batches}
    source_files: dict[str, dict] = {}
    for batch_name, grp in cohort.groupby('batch', sort=True):
        print(f'[PREP] Extracting signal-blind inputs from {batch_name} ({len(grp)} stars)...', flush=True)
        got = _extract_batch_signal_blind(batch_map[batch_name], grp, stage_dir, art_root)
        source_files.update(got)
    assert set(source_files) == set(cohort['gaia_source_id'])

    # Cache loaded ZTF timing CSVs per batch file
    zt_cache: dict[pathlib.Path, pd.DataFrame] = {}
    for p in {v['ztf_csv'] for v in source_files.values()}:
        zt_cache[p] = pd.read_csv(p, usecols=list(ZTF_SAFE), dtype={'gaia_source_id': str, 'oid': str})

    jobs_by_sid = {sid: grp.copy() for sid, grp in base_jobs.groupby('gaia_source_id')}
    blind_job_rows = []
    truth_rows = []
    star_files = []
    array_files = []
    seen_opaque = set()
    parity_checks = []

    for r in cohort.itertuples(index=False):
        sid = str(r.gaia_source_id)
        field = str(r.field)
        ra = float(r.gaia_ra)
        dec = float(r.gaia_dec)
        gmag = float(r.gaia_g_mag)
        f16 = float(r.f_frac_16as)
        ruwe = float(r.gaia_ruwe) if pd.notna(r.gaia_ruwe) and str(r.gaia_ruwe) != '' else float('nan')
        aen = float(r.gaia_aen_mas) if pd.notna(r.gaia_aen_mas) and str(r.gaia_aen_mas) != '' else float('nan')
        nss = str(r.nss_multiplicity_flag).lower() in ('true', '1')
        qual_120_t0s = [int(x) for x in str(r.qualifying_120d_t0_list).split(';') if x]

        sf = source_files[sid]
        ga, gp, e_agis, gstats = load_gaia_timing_v5(sf['aa_path'], sf['pp_path'], ra, dec, gmag)
        sjobs = jobs_by_sid[sid]
        full_jobs = sjobs[sjobs['mode'].eq('FULL_BAND_CURVE')]
        win_jobs = sjobs[sjobs['mode'].eq('WINDOW_3TE')]

        zt_df = zt_cache[sf['ztf_csv']]
        ztf_raw = {}
        ztf_raw_lens = {}
        ztf_bin_lens = {}
        for fr in full_jobs.itertuples(index=False):
            band = str(fr.band)
            oid = str(fr.ztf_oid)
            sub = zt_df[zt_df['gaia_source_id'].eq(sid) & zt_df['band'].eq(band) & zt_df['oid'].eq(oid)]
            mjd_r, fe_r = build_ztf_clean_timing(sub)
            pe_r, pn_r = E19.earth_parallax_en(mjd_r - 55197.0, ra, dec, observer_au_scale=1.0)
            ztf_raw[band] = (mjd_r, fe_r, pe_r, pn_r)
            ztf_raw_lens[band] = len(mjd_r)
            mjd_b, _, _ = bin_ztf_raw(mjd_r, np.ones_like(mjd_r), fe_r)
            ztf_bin_lens[band] = len(mjd_b)
            # Check window job epoch parity on timing-only data
            for wr in win_jobs[win_jobs['band'].eq(band)].itertuples(index=False):
                t0c = int(wr.t0_tcb)
                te = int(wr.tE_days)
                n_in = int((np.abs((mjd_b - 55197.0) - t0c) <= 3.0 * te).sum())
                if n_in < 20:
                    raise RuntimeError(f'Parity failure: {field} {sid} {band} t0={t0c} tE={te} has {n_in}<20 binned epochs')

        # Save shared star geometry (zero truth, zero measured flux/centroid)
        star_rel = f'stars/{sid}.npz'
        ga_tid_arr = np.asarray([str(x) for x in ga['transit_id']], dtype=str)
        assert ga_tid_arr.dtype.kind == 'U'
        star_payload = dict(
            ta=ga['t'].to_numpy(float),
            ga_t_native=ga['t_native'].to_numpy(float),
            ga_sigma=ga['sigma'].to_numpy(float),
            ga_sin=ga['sin'].to_numpy(float),
            ga_cos=ga['cos'].to_numpy(float),
            ga_pf_al=ga['parallax_factor_al'].to_numpy(float),
            ga_pf_ac=ga['parallax_factor_ac'].to_numpy(float),
            ga_pe=ga['p_e'].to_numpy(float),
            ga_pn=ga['p_n'].to_numpy(float),
            ga_tid=ga_tid_arr,
            e_agis=np.asarray([e_agis], dtype=float),
            gp_t=gp['g_obs_time'].to_numpy(float),
            gp_fe=gp['g_flux_error'].to_numpy(float),
            gp_pe=gp['p_e'].to_numpy(float),
            gp_pn=gp['p_n'].to_numpy(float),
        )
        assert all(v.dtype.kind != 'O' for v in star_payload.values()), 'Object dtype forbidden in star npz!'
        np.savez_compressed(blind_dir / star_rel, **star_payload)
        star_files.append(star_rel)

        params, noise = draw_star_spec(sid, qual_120_t0s, len(ga), len(gp), ztf_raw_lens, ztf_bin_lens)
        for tk in TRIAL_KINDS:
            oid_opaque = make_opaque_trial_id(sid, tk)
            assert oid_opaque not in seen_opaque
            seen_opaque.add(oid_opaque)
            trow = trial_truth_row(field, sid, oid_opaque, params, tk)
            truth_rows.append(trow)
            syn = synthesize_coherent_trial(ga, gp, e_agis, ztf_raw, noise, trow)

            arr_payload = {
                'wa': syn['wa'],
                'gp_f': syn['gp_f'],
            }
            for band, (mjd_b, f_b, fe_b) in sorted(syn['ztf_binned'].items()):
                arr_payload[f'ztf_{band}_mjd'] = mjd_b
                arr_payload[f'ztf_{band}_f'] = f_b
                arr_payload[f'ztf_{band}_fe'] = fe_b
            assert not (set(arr_payload) & FORBIDDEN_BLIND_KEYS)
            assert all(np.asarray(v).dtype.kind != 'O' for v in arr_payload.values()), 'Object dtype forbidden in array npz!'
            arr_rel = f'arrays/{oid_opaque}.npz'
            np.savez_compressed(blind_dir / arr_rel, **arr_payload)
            array_files.append(arr_rel)

            for jr in sjobs.itertuples(index=False):
                blind_job_rows.append({
                    'job_key': f'{oid_opaque}_{jr.base_job_key}',
                    'base_job_key': str(jr.base_job_key),
                    'opaque_trial_id': oid_opaque,
                    'field': field,
                    'gaia_source_id': sid,
                    'ztf_oid': str(jr.ztf_oid),
                    'band': str(jr.band),
                    'mode': str(jr.mode),
                    't0_tcb': '' if pd.isna(jr.t0_tcb) or str(jr.t0_tcb) == '' else int(float(jr.t0_tcb)),
                    'tE_days': '' if pd.isna(jr.tE_days) or str(jr.tE_days) == '' else int(float(jr.tE_days)),
                    'f_frac_16as': f16,
                    'gaia_ra': ra,
                    'gaia_dec': dec,
                    'gaia_g_mag': gmag,
                    'gaia_ruwe': ruwe,
                    'gaia_aen_mas': aen,
                    'nss_multiplicity_flag': nss,
                })
        parity_checks.append({
            'field': field,
            'gaia_source_id': sid,
            'n_ga_paired': gstats['n_ga_paired'],
            'n_tr_dropped_v5': gstats['n_tr_dropped_v5_flags_or_single'],
            'e_agis_mas': gstats['e_agis_mas'],
            'n_bands': len(ztf_raw),
            'n_jobs_per_trial': len(sjobs),
        })

    # Clean up staging raw files immediately after generating synthetic arrays
    shutil.rmtree(stage_dir, ignore_errors=True)

    # Sort blind jobs strictly by opaque ID (never trial kind!)
    blind_df = pd.DataFrame(blind_job_rows).sort_values(
        ['field', 'opaque_trial_id', 'band', 'mode', 't0_tcb', 'tE_days'],
        key=lambda col: col.astype(str),
    ).reset_index(drop=True)
    assert len(blind_df) == 18594
    assert blind_df['job_key'].is_unique
    assert not (set(blind_df.columns) & FORBIDDEN_BLIND_KEYS)
    blind_df.to_csv(blind_dir / 'blind_jobs.csv', index=False)

    env = {
        'python': platform.python_version(),
        'platform': platform.platform(),
        'numpy': np.__version__,
        'pandas': pd.__version__,
        'scipy': scipy.__version__,
        'openblas_num_threads': os.environ.get('OPENBLAS_NUM_THREADS', ''),
        'omp_num_threads': os.environ.get('OMP_NUM_THREADS', ''),
    }
    manifest = {
        'namespace': NS,
        'cohort_rank_namespace': COHORT_RANK_NS,
        'cohort_key_sha256': COHORT_KEY_SHA256,
        'detector_config_sha256': sha256_file(P22_CFG),
        'detector_code_sha256': sha256_file(pathlib.Path(__file__).with_name('phase30_detector.py')),
        'detector_v4_code_sha256': sha256_file(pathlib.Path(__file__).with_name('phase22_detector.py')),
        'prepare_code_sha256': sha256_file(__file__),
        'n_stars': len(cohort),
        'n_trials': len(truth_rows),
        'n_jobs': len(blind_df),
        'n_full_jobs': int(blind_df['mode'].eq('FULL_BAND_CURVE').sum()),
        'n_win_jobs': int(blind_df['mode'].eq('WINDOW_3TE').sum()),
        'parity_checks_summary': {
            'min_ga_paired': min(x['n_ga_paired'] for x in parity_checks),
            'max_ga_paired': max(x['n_ga_paired'] for x in parity_checks),
            'total_tr_dropped_v5': sum(x['n_tr_dropped_v5'] for x in parity_checks),
        },
        'environment': env,
    }
    (blind_dir / 'blind_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    pd.DataFrame(parity_checks).to_csv(blind_dir / 'parity_checks.csv', index=False)

    blind_lock_files = sorted(star_files) + sorted(array_files) + [
        'blind_jobs.csv', 'blind_manifest.json', 'parity_checks.csv',
    ]
    blind_lock_text = ''.join(f'{sha256_file(blind_dir / f)}  {f}\n' for f in blind_lock_files)
    (blind_dir / 'BLIND_INPUT_LOCK.sha256').write_text(blind_lock_text)
    blind_lock_sha = sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')

    # Write truth strictly in separate directory
    truth_df = pd.DataFrame(truth_rows).sort_values(['field', 'gaia_source_id', 'trial_kind']).reset_index(drop=True)
    assert len(truth_df) == 900
    assert set(truth_df['opaque_trial_id']) == set(blind_df['opaque_trial_id'])
    truth_df.to_csv(truth_dir / 'truth_hidden.csv', index=False)
    truth_manifest = {
        'namespace': NS,
        'blind_input_lock_sha256': blind_lock_sha,
        'n_trials': len(truth_df),
        'trial_counts': truth_df['trial_kind'].value_counts().sort_index().to_dict(),
    }
    (truth_dir / 'truth_manifest.json').write_text(json.dumps(truth_manifest, indent=2) + '\n')
    truth_lock_text = ''.join(
        f'{sha256_file(truth_dir / f)}  {f}\n' for f in ('truth_hidden.csv', 'truth_manifest.json')
    )
    (truth_dir / 'TRUTH_LOCK.sha256').write_text(truth_lock_text)

    print(
        f'[PREP] DONE: locked {len(cohort)} stars, {len(truth_df)} opaque trials, '
        f'{len(blind_df)} jobs | BLIND_INPUT_LOCK sha256={blind_lock_sha}',
        flush=True,
    )
    return manifest


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True, type=pathlib.Path)
    ap.add_argument('--p34-dir', default=P34_DIR, type=pathlib.Path)
    ap.add_argument('--artifact-root', default=None, type=pathlib.Path)
    args = ap.parse_args()
    prepare(args.out, p34_dir=args.p34_dir, artifact_root=args.artifact_root)
