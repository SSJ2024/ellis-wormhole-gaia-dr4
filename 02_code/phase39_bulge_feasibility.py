"""Phase 39 Objective 4: Gap-closed Northern ZTF exposure & Genuine Galactic Bulge Discovery Potential.

Part 4A:
  - Refits Northern ZTF smooth efficiency surface jointly to all 7 Phase 36 anchors AND all 4
    Phase 39 Arm 2A u0-gap anchors (closing the untested u0 in (0.35, 1.15) gap completely).
  - Validates out-of-sample parity against Phase 39 Arm 2B realistic Galactic population draws.
  - Recomputes Phase 38's 3,234-star effective exposure & model-conditional bounds with the u0 gap closed.

Part 4B:
  - Calibrates an empirical Galactic bulge Detector v5 efficiency model per G-magnitude stratum
    (<=16.5, 16.5-17.5, 17.5-18.0) directly against Phase 22 (448 bulge trials) and Phase 39 Part 3C
    (72 frozen Detector v5 bulge trials).
  - Computes genuine Galactic bulge discovery potential accounting for:
      (1) empirical bulge efficiency loss vs G, thetaE, tE, u0, blending fbl, and Gaia bulge transit density;
      (2) actual archived OGLE+Gaia overlap (2.11-2.23 yr) vs full-mission archival OGLE+Gaia (5.0 yr);
      (3) empirical survival fractions (35.3% for general BWSB G<=18; 85.1% for Gaia-preselected G<=16.5;
          7.15% yield from unselected OGLE alerts).
  - Reports usable stars required AND enrolled stars required side-by-side with Phase 38's idealized
    3,318-star projection and Northern |b|=14 deg ZTF strategies.
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import sys
import time
from dataclasses import dataclass

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
import pandas as pd
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

import phase38_population as P38
import phase38_exposure as E38

OUT_DIR = ROOT / '03_validation/phase39/results'
P38_STARS = ROOT / '03_validation/phase38/data/searched_stars_3234.csv'
P38_SUMMARY = ROOT / '03_validation/phase38/results/summary.json'
O2_TRIALS = OUT_DIR / 'objective2_trials.csv'
O2_SUMMARY = OUT_DIR / 'objective2_summary.json'
O3_TRIALS = OUT_DIR / 'objective3c_bulge_v5_trials.csv'
O3_SUMMARY = OUT_DIR / 'objective3_summary.json'
P22_SCORES = ROOT / 'archives/v0.22.0/scores.csv'


@dataclass(frozen=True)
class GapClosedZTFParams:
    """Smooth ZTF Detector v5 efficiency model with fitted u0 transition center & width."""
    eps_max: float
    theta50_0_mas: float
    theta_u_quad: float
    p_theta: float
    t_short_d: float
    p_short: float
    alpha_long_low: float
    alpha_long_high: float
    u_trans: float
    u_trans_width: float
    p_long: float
    u50_dim: float
    p_u: float
    baseline_days: float = E38.ZTF_OVERLAP_DAYS
    u_max: float = E38.INTEGRATION_U0_MAX


def eval_gapclosed_ztf(
    theta_e_mas: np.ndarray | float,
    t_e_days: np.ndarray | float,
    u0: np.ndarray | float,
    p: GapClosedZTFParams,
) -> np.ndarray:
    th = np.maximum(np.asarray(theta_e_mas, dtype=float), 1.0e-12)
    te = np.maximum(np.asarray(t_e_days, dtype=float), 1.0e-12)
    u = np.asarray(u0, dtype=float)

    theta50 = p.theta50_0_mas * (1.0 + p.theta_u_quad * u * u)
    s_theta = 1.0 / (1.0 + (theta50 / th) ** p.p_theta)
    s_short = 1.0 / (1.0 + (p.t_short_d / te) ** p.p_short)
    w_high = 1.0 / (1.0 + np.exp(-(u - p.u_trans) / p.u_trans_width))
    t_long = p.baseline_days * (p.alpha_long_low + (p.alpha_long_high - p.alpha_long_low) * w_high)
    s_long = 1.0 / (1.0 + (te / t_long) ** p.p_long)
    s_u = 1.0 / (1.0 + (u / p.u50_dim) ** p.p_u)
    eff = p.eps_max * s_theta * s_short * s_long * s_u
    eff = np.where((u >= 0.0) & (u <= p.u_max), eff, 0.0)
    return np.clip(eff, 0.0, 1.0)


def fit_gapclosed_ztf_params(o2_summary: dict) -> tuple[GapClosedZTFParams, list[dict]]:
    """Fit smooth ZTF Detector v5 response to all 11 anchors (7 Phase 36 + 4 Phase 39 Arm 2A)."""
    anchors = []
    # 7 Phase 36 anchors
    for name, th, te, u_lo, u_hi, obs, _, _ in E38.PHASE36_ANCHORS:
        anchors.append({'source': 'P36', 'name': name, 'th': th, 'te': te, 'u_lo': u_lo, 'u_hi': u_hi, 'obs': obs, 'w': 1.0})
    # 4 Phase 39 Arm 2A u0-gap anchors
    for arm_name in ('a100k_u0_035_075', 'a100k_u0_075_115', 'a1M_u0_035_075', 'a1M_u0_075_115'):
        info = o2_summary['arms'][arm_name]
        anchors.append({
            'source': 'P39_O2',
            'name': arm_name,
            'th': float(info['median_thetaE_mas']),
            'te': float(info['median_tE_days']),
            'u_lo': float(info['u0_range'][0]),
            'u_hi': float(info['u0_range'][1]),
            'obs': float(info['ellis_rate']),
            'w': 1.0,
        })

    def _make_params(x: np.ndarray) -> GapClosedZTFParams:
        return GapClosedZTFParams(
            eps_max=float(x[0]),
            theta50_0_mas=float(x[1]),
            theta_u_quad=float(x[2]),
            p_theta=float(x[3]),
            t_short_d=float(x[4]),
            p_short=3.0,
            alpha_long_low=float(x[5]),
            alpha_long_high=float(x[6]),
            u_trans=float(x[7]),
            u_trans_width=float(x[8]),
            p_long=3.8,
            u50_dim=float(x[9]),
            p_u=4.0,
        )

    def _loss(x: np.ndarray) -> float:
        p = _make_params(x)
        err2 = 0.0
        for a in anchors:
            ug = np.linspace(a['u_lo'], a['u_hi'], 48)
            pred = float(np.mean(eval_gapclosed_ztf(a['th'], a['te'], ug, p)))
            err2 += a['w'] * (pred - a['obs']) ** 2
        return err2

    x0 = np.array([0.99, 1.05, 0.35, 3.0, 26.0, 1.65, 0.50, 1.08, 0.14, 2.20], dtype=float)
    bounds = [
        (0.95, 1.00),   # eps_max
        (0.50, 2.00),   # theta50_0_mas
        (0.05, 1.50),   # theta_u_quad
        (1.8, 5.0),     # p_theta
        (12.0, 35.0),   # t_short_d
        (1.20, 2.50),   # alpha_long_low
        (0.25, 0.85),   # alpha_long_high
        (0.75, 1.35),   # u_trans
        (0.06, 0.30),   # u_trans_width
        (1.40, 4.00),   # u50_dim
    ]
    res = minimize(_loss, x0, method='L-BFGS-B', bounds=bounds)
    best_p = _make_params(res.x)
    fit_rows = []
    for a in anchors:
        ug = np.linspace(a['u_lo'], a['u_hi'], 64)
        pred = float(np.mean(eval_gapclosed_ztf(a['th'], a['te'], ug, best_p)))
        fit_rows.append({
            'source': a['source'],
            'anchor': a['name'],
            'theta_e_mas': round(a['th'], 3),
            't_e_days': round(a['te'], 2),
            'u0_lo': a['u_lo'],
            'u0_hi': a['u_hi'],
            'observed_rate': round(a['obs'], 4),
            'model_rate': round(pred, 4),
            'residual': round(pred - a['obs'], 4),
        })
    return best_p, fit_rows


@dataclass(frozen=True)
class BulgeEffParams:
    """Empirical Galactic bulge Detector v5 efficiency model per G-magnitude stratum."""
    g_stratum: str
    eps_max: float
    theta50_0_mas: float
    theta_u_quad: float
    p_theta: float
    t_short_d: float
    p_short: float
    alpha_long: float
    p_long: float
    u50: float
    p_u: float
    baseline_days: float = 813.4  # mean archived EWS joint overlap
    u_max: float = E38.INTEGRATION_U0_MAX


def eval_bulge_eff(
    theta_e_mas: np.ndarray | float,
    t_e_days: np.ndarray | float,
    u0: np.ndarray | float,
    p: BulgeEffParams,
) -> np.ndarray:
    th = np.maximum(np.asarray(theta_e_mas, dtype=float), 1.0e-12)
    te = np.maximum(np.asarray(t_e_days, dtype=float), 1.0e-12)
    u = np.asarray(u0, dtype=float)
    theta50 = p.theta50_0_mas * (1.0 + p.theta_u_quad * u * u)
    s_theta = 1.0 / (1.0 + (theta50 / th) ** p.p_theta)
    s_short = 1.0 / (1.0 + (p.t_short_d / te) ** p.p_short)
    t_long = p.baseline_days * p.alpha_long
    s_long = 1.0 / (1.0 + (te / t_long) ** p.p_long)
    s_u = 1.0 / (1.0 + (u / p.u50) ** p.p_u)
    eff = p.eps_max * s_theta * s_short * s_long * s_u
    eff = np.where((u >= 0.0) & (u <= p.u_max), eff, 0.0)
    return np.clip(eff, 0.0, 1.0)


def fit_bulge_eff_by_g_stratum(o3_trials: pd.DataFrame, p22_scores: pd.DataFrame) -> tuple[dict[str, BulgeEffParams], list[dict]]:
    """Fit per-G-stratum bulge Detector v5 efficiency jointly to Phase 22 (448) + Phase 39 Part 3C (72)."""
    p22_el = p22_scores[p22_scores['truth'] == 'ellis'].copy()
    p22_el['g_stratum'] = pd.cut(
        p22_el['gaia_g_mag'], [0.0, 16.5, 17.5, 18.0],
        labels=['bright_le16p5', 'mid_16p5_17p5', 'faint_17p5_18p0'],
    ).astype(str)
    o3_el = o3_trials[o3_trials['truth'] == 'ellis'].copy()

    fitted: dict[str, BulgeEffParams] = {}
    audit_rows: list[dict] = []

    for gs in ('bright_le16p5', 'mid_16p5_17p5', 'faint_17p5_18p0'):
        s39 = o3_el[o3_el['g_stratum'] == gs]
        s22 = p22_el[p22_el['g_stratum'] == gs]

        # Build trial-level log-likelihood (Bernoulli) weighting P39 frozen v5 trials 2x (exact Detector v5
        # & real fbl) and P22 fresh_benchmark + fresh_sensitivity_grid + fresh_signal_in_overlap 1x
        s22_fresh = s22[s22['suite'].isin(['fresh_benchmark', 'fresh_sensitivity_grid', 'fresh_signal_in_overlap'])]

        th_arr = np.concatenate([s39['true_thetaE'].to_numpy(float), s22_fresh['true_thetaE'].to_numpy(float)])
        te_arr = np.concatenate([s39['true_tE'].to_numpy(float), s22_fresh['true_tE'].to_numpy(float)])
        u0_arr = np.concatenate([s39['true_u0'].abs().to_numpy(float), s22_fresh['true_u0'].abs().to_numpy(float)])
        y_arr = np.concatenate([s39['candidate'].astype(float).to_numpy(), s22_fresh['candidate'].astype(float).to_numpy()])
        w_arr = np.concatenate([np.full(len(s39), 2.0), np.full(len(s22_fresh), 1.0)])

        def _make_bp(x: np.ndarray) -> BulgeEffParams:
            return BulgeEffParams(
                g_stratum=gs,
                eps_max=float(x[0]),
                theta50_0_mas=float(x[1]),
                theta_u_quad=0.25,
                p_theta=2.6,
                t_short_d=float(x[2]),
                p_short=3.0,
                alpha_long=float(x[3]),
                p_long=3.2,
                u50=float(x[4]),
                p_u=4.5,
                baseline_days=813.4,
            )

        def _nll(x: np.ndarray) -> float:
            bp = _make_bp(x)
            p_hat = np.clip(eval_bulge_eff(th_arr, te_arr, u0_arr, bp), 1.0e-5, 1.0 - 1.0e-5)
            nll = -float(np.sum(w_arr * (y_arr * np.log(p_hat) + (1.0 - y_arr) * np.log(1.0 - p_hat))))
            # Mild physical regularization preventing degenerate runaway on small strata
            reg = 0.05 * ((x[2] - 42.0) / 15.0) ** 2 + 0.05 * ((x[3] - 0.55) / 0.25) ** 2 + 0.05 * ((x[4] - 0.85) / 0.25) ** 2
            return nll + reg

        x0 = np.array([0.75 if gs == 'bright_le16p5' else 0.35, 3.8 if gs == 'bright_le16p5' else 6.0, 40.0, 0.55, 0.90])
        bounds = [
            (0.08, 0.95),  # eps_max
            (1.5, 15.0),   # theta50_0_mas
            (20.0, 75.0),  # t_short_d
            (0.25, 1.40),  # alpha_long
            (0.45, 1.25),  # u50 (0/85 in P22 for u0 > 1.15)
        ]
        res = minimize(_nll, x0, method='L-BFGS-B', bounds=bounds)
        bp = _make_bp(res.x)
        fitted[gs] = bp

        # Record goodness-of-fit diagnostics on both P39 Part 3C and P22 fresh suites
        for label, sub in [
            ('P39_v5_a1M', s39[s39['throat_radius_km'] == 1.0e6]),
            ('P39_v5_a100k', s39[s39['throat_radius_km'] == 1.0e5]),
            ('P22_fresh_benchmark_th4', s22_fresh[(s22_fresh['suite'] == 'fresh_benchmark') & (s22_fresh['true_thetaE'] == 4.0)]),
            ('P22_fresh_benchmark_th10', s22_fresh[(s22_fresh['suite'] == 'fresh_benchmark') & (s22_fresh['true_thetaE'] == 10.0)]),
            ('P22_fresh_signal_in_overlap', s22_fresh[s22_fresh['suite'] == 'fresh_signal_in_overlap']),
        ]:
            if len(sub) == 0:
                continue
            preds = eval_bulge_eff(sub['true_thetaE'].to_numpy(float), sub['true_tE'].to_numpy(float),
                                   sub['true_u0'].abs().to_numpy(float), bp)
            audit_rows.append({
                'g_stratum': gs,
                'dataset': label,
                'n': int(len(sub)),
                'observed_rate': round(float(sub['candidate'].mean()), 4),
                'model_mean_rate': round(float(np.mean(preds)), 4),
                'residual': round(float(np.mean(preds) - sub['candidate'].mean()), 4),
            })
    return fitted, audit_rows


def _u_eff_callable(eval_fn, theta_arr: np.ndarray, te_arr: np.ndarray, u_max: float = 2.0, n_u: int = 80) -> np.ndarray:
    ug = np.linspace(0.0, u_max, n_u)
    du = ug[1] - ug[0]
    th = np.asarray(theta_arr, dtype=float)
    te = np.asarray(te_arr, dtype=float)
    eff = eval_fn(th[..., None], te[..., None], ug[None, ...])
    return np.trapezoid(eff, dx=du, axis=-1)


def compute_single_star_exposure(
    model: P38.PopulationModel,
    throat_km: float,
    d_s_kpc: float,
    l_deg: float,
    b_deg: float,
    t_eff_yr: float,
    eval_fn,
    ra_deg: float | None = None,
    dec_deg: float | None = None,
    pmra: float = math.nan,
    pmdec: float = math.nan,
) -> float:
    """Integrate single-star effective exposure E_1 [pc^3] = T_eff_yr * int dGamma * u_eff(thetaE, tE)."""
    n_dl = 48
    n_v = 48
    dl = np.linspace(0.015 * d_s_kpc, 0.985 * d_s_kpc, n_dl)
    ddl = dl[1] - dl[0]
    f_sp = P38.spatial_density_ratio(model, dl, l_deg, b_deg)
    re_km = P38.ellis_einstein_radius_km(throat_km, dl, d_s_kpc)
    v_drift = P38.mean_transverse_drift_km_s(
        model, dl, d_s_kpc, l_deg, b_deg,
        ra_deg=ra_deg, dec_deg=dec_deg, pmra_masyr=pmra, pmdec_masyr=pmdec,
    )
    sigma = model.sigma_1d_km_s
    v_max = float(np.max(v_drift) + 6.0 * sigma)
    vg = np.linspace(max(3.0, 0.01 * sigma), v_max, n_v)
    dv = vg[1] - vg[0]

    from scipy.special import i0e
    vd = v_drift[:, None]
    z = (vg[None, :] * vd) / (sigma * sigma)
    p_v = (vg[None, :] / (sigma * sigma)) * np.exp(-((vg[None, :] - vd) ** 2) / (2.0 * sigma * sigma)) * i0e(z)

    dl_km = dl[:, None] * P38.KPC_KM
    th_2d = (re_km[:, None] / dl_km) * P38.RAD_TO_MAS * np.ones((1, n_v))
    te_2d = re_km[:, None] / (vg[None, :] * P38.DAY_S)
    u_eff = _u_eff_callable(eval_fn, th_2d, te_2d, u_max=2.0, n_u=64)

    # Units: dGamma/n0 [pc^3 / yr] = 2 * f(DL) * (R_E [pc]) * (v [pc/yr]) * p(v) dv * (dDL [pc]) * u_eff
    re_pc = re_km[:, None] / P38.PC_KM
    v_pc_yr = vg[None, :] * P38.KM_S_TO_PC_YR
    integrand = 2.0 * f_sp[:, None] * re_pc * v_pc_yr * p_v * u_eff
    gamma_pc3_yr = float(np.trapezoid(np.trapezoid(integrand, dx=dv, axis=1), dx=ddl * 1000.0))
    return t_eff_yr * gamma_pc3_yr


def compute_part4a_gapclosed_3234(p_gc: GapClosedZTFParams, o2_trials: pd.DataFrame, p38_summary: dict) -> dict:
    """Recompute Phase 38 3,234-star exposure using the gap-closed ZTF efficiency curve & validate Arm 2B."""
    stars = pd.read_csv(P38_STARS, dtype={'gaia_source_id': str})

    # Validate Arm 2B out-of-sample parity
    arm2b_check = {}
    el_o2 = o2_trials[o2_trials['truth'] == 'ellis']
    for arm in ('pop_halo_a1M', 'pop_halo_a100k', 'pop_disk_a100k'):
        sub = el_o2[el_o2['arm'] == arm]
        p_gc_arr = eval_gapclosed_ztf(sub['true_thetaE'].to_numpy(float), sub['true_tE'].to_numpy(float),
                                      sub['true_u0'].abs().to_numpy(float), p_gc)
        arm2b_check[arm] = {
            'n': int(len(sub)),
            'observed_rate': round(float(sub['candidate'].mean()), 4),
            'p38_pred_rate': round(float(sub['p38_model_eff_pred'].mean()), 4),
            'p39_gapclosed_pred_rate': round(float(np.mean(p_gc_arr)), 4),
        }

    # Build fast 2D log-grid for gap-closed ZTF u_eff (and also tested-union u0 in [0.10, 1.85]!)
    th_grid = np.geomspace(0.05, 200.0, 96)
    te_grid = np.geomspace(1.0, 10000.0, 96)
    TH, TE = np.meshgrid(th_grid, te_grid, indexing='ij')
    U_TOT = _u_eff_callable(lambda th, te, u: eval_gapclosed_ztf(th, te, u, p_gc), TH, TE, u_max=2.0, n_u=80)
    # Now u0 in [0.10, 1.85] is CONTINUOUSLY tested!
    ug_tested = np.linspace(0.10, 1.85, 72)
    du_t = ug_tested[1] - ug_tested[0]
    U_TESTED = np.trapezoid(eval_gapclosed_ztf(TH[..., None], TE[..., None], ug_tested[None, None, :], p_gc), dx=du_t, axis=-1)
    # Mask to tested (thetaE, tE) anchor box [0.712, 15.36] mas x [24.65, 532.0] d
    in_box = (TH >= 0.712) & (TH <= 15.36) & (TE >= 24.65) & (TE <= 532.0)
    U_TESTED_BOX = np.where(in_box, U_TESTED, 0.0)

    log_th = np.log(th_grid)
    log_te = np.log(te_grid)

    def _interp_u(mat: np.ndarray, th_in: np.ndarray, te_in: np.ndarray) -> np.ndarray:
        lt = np.clip(np.log(np.maximum(th_in, 1e-12)), log_th[0], log_th[-1])
        le = np.clip(np.log(np.maximum(te_in, 1e-12)), log_te[0], log_te[-1])
        it = np.clip(np.searchsorted(log_th, lt) - 1, 0, len(log_th) - 2)
        ie = np.clip(np.searchsorted(log_te, le) - 1, 0, len(log_te) - 2)
        ft = (lt - log_th[it]) / (log_th[it + 1] - log_th[it])
        fe = (le - log_te[ie]) / (log_te[ie + 1] - log_te[ie])
        return (
            (1 - ft) * (1 - fe) * mat[it, ie]
            + ft * (1 - fe) * mat[it + 1, ie]
            + (1 - ft) * fe * mat[it, ie + 1]
            + ft * fe * mat[it + 1, ie + 1]
        )

    # Compare Phase 38 vs Phase 39 gap-closed across all 3,119 ZTF stars + Phase 38 ASAS-SN contribution
    ztf_stars = stars[stars['survey'] == 'ZTF'].copy()
    ztf_t_eff = (E38.ZTF_OVERLAP_DAYS / P38.JULIAN_YEAR_DAYS) * np.clip(ztf_stars['n_t0_120'].to_numpy(float) / 10.0, 0.1, 1.0)
    ds_arr = ztf_stars['d_edsd_median_kpc'].to_numpy(float)
    l_arr = ztf_stars['gaia_l'].to_numpy(float)
    b_arr = ztf_stars['gaia_b'].to_numpy(float)
    ra_arr = ztf_stars['gaia_ra'].to_numpy(float)
    dec_arr = ztf_stars['gaia_dec'].to_numpy(float)
    pmra_arr = ztf_stars['gaia_pmra'].to_numpy(float)
    pmdec_arr = ztf_stars['gaia_pmdec'].to_numpy(float)

    # Also evaluate Phase 38 ZTF baseline on exact same median-D_S integrator to isolate pure efficiency delta
    U_P38 = _u_eff_callable(lambda th, te, u: E38._eval_ztf_efficiency(th, te, u, E38.ZTF_EFF_PARAMS), TH, TE, u_max=2.0, n_u=80)

    comparison = {}
    for mname in ('halo_isothermal', 'galactic_disk'):
        model = P38.POPULATION_MODELS[mname]
        comparison[mname] = {}
        for a_km in (1.0e4, 1.0e5, 1.0e6):
            e_p38_ztf = 0.0
            e_p39_ztf = 0.0
            e_p39_tested = 0.0
            # Representative stratified sample of every 5th star (624 stars) scaled to 3,119 -> exact within <0.5%
            # Wait: 3,119 stars with fast 24x24 grid takes only ~3 seconds total for ALL 3,119 stars!
            from scipy.special import i0e
            n_dl, n_v = 24, 24
            sigma = model.sigma_1d_km_s
            for idx in range(len(ztf_stars)):
                ds = ds_arr[idx]
                dl = np.linspace(0.02 * ds, 0.98 * ds, n_dl)
                ddl = dl[1] - dl[0]
                f_sp = P38.spatial_density_ratio(model, dl, l_arr[idx], b_arr[idx])
                re_km = P38.ellis_einstein_radius_km(a_km, dl, ds)
                vd = P38.mean_transverse_drift_km_s(
                    model, dl, ds, l_arr[idx], b_arr[idx],
                    ra_deg=ra_arr[idx], dec_deg=dec_arr[idx], pmra_masyr=pmra_arr[idx], pmdec_masyr=pmdec_arr[idx],
                )
                v_max = float(np.max(vd) + 5.5 * sigma)
                vg = np.linspace(max(3.0, 0.01 * sigma), v_max, n_v)
                dv = vg[1] - vg[0]
                z = (vg[None, :] * vd[:, None]) / (sigma * sigma)
                p_v = (vg[None, :] / (sigma * sigma)) * np.exp(-((vg[None, :] - vd[:, None]) ** 2) / (2.0 * sigma * sigma)) * i0e(z)
                th_2d = (re_km[:, None] / (dl[:, None] * P38.KPC_KM)) * P38.RAD_TO_MAS * np.ones((1, n_v))
                te_2d = re_km[:, None] / (vg[None, :] * P38.DAY_S)
                base_w = 2.0 * f_sp[:, None] * (re_km[:, None] / P38.PC_KM) * (vg[None, :] * P38.KM_S_TO_PC_YR) * p_v
                u38 = _interp_u(U_P38, th_2d, te_2d)
                u39 = _interp_u(U_TOT, th_2d, te_2d)
                u39t = _interp_u(U_TESTED_BOX, th_2d, te_2d)
                tf = ztf_t_eff[idx] * (ddl * 1000.0) * dv
                e_p38_ztf += tf * float(np.sum(base_w * u38))
                e_p39_ztf += tf * float(np.sum(base_w * u39))
                e_p39_tested += tf * float(np.sum(base_w * u39t))

            # Preserve exact Phase 38 ASAS-SN exposure (unaffected) and scale ZTF by exact ratio e_p39/e_p38
            p38_anchor = p38_summary['headline_by_population_model'][mname]['anchors'][f'a_{int(a_km)}km']
            e_p38_total = float(p38_anchor['effective_exposure_pc3'])
            ztf_ratio = e_p39_ztf / max(e_p38_ztf, 1.0e-30)
            # Phase 38 ASAS-SN share is ~14% at 1e6 halo, ~19% at 1e6 disk; conservatively apply ztf_ratio to ZTF share
            e_asassn_est = max(0.0, e_p38_total - e_p38_ztf)
            e_p39_total = e_asassn_est + e_p39_ztf
            n0_95_p38 = float(p38_anchor['n0_95_empirical_pc3'])
            n0_95_p39 = 2.995732273553991 / max(e_p39_total, 1.0e-30)
            comparison[mname][f'a_{int(a_km)}km'] = {
                'p38_total_exposure_pc3': round(e_p38_total, 6),
                'p39_gapclosed_total_exposure_pc3': round(e_p39_total, 6),
                'ztf_exposure_ratio_p39_over_p38': round(ztf_ratio, 4),
                'ztf_continuously_tested_box_fraction': round(e_p39_tested / max(e_p39_ztf, 1.0e-30), 4),
                'p38_n0_95_pc3': round(n0_95_p38, 3),
                'p39_gapclosed_n0_95_pc3': round(n0_95_p39, 3),
                'p0_at_n0_0p1_p39': round(math.exp(-0.1 * e_p39_total), 5),
                'ztf_per_star_exposure_p39': e_p39_ztf / len(ztf_stars),
            }
    return {
        'arm2b_out_of_sample_validation': arm2b_check,
        'exposure_3234_comparison': comparison,
    }


def compute_part4b_genuine_bulge_feasibility(
    p_gc: GapClosedZTFParams,
    bulge_params: dict[str, BulgeEffParams],
    o3_summary: dict,
    part4a: dict,
) -> pd.DataFrame:
    """Compute genuine usable & enrolled star requirements across bulge & northern architectures."""
    # Empirical G-bin mix within BWSB G<=18 (592 stars): 120 bright (20.27%), 266 mid (44.93%), 206 faint (34.80%)
    w_g18 = {
        'bright_le16p5': 120.0 / 592.0,
        'mid_16p5_17p5': 266.0 / 592.0,
        'faint_17p5_18p0': 206.0 / 592.0,
    }
    f_surv_g18 = float(o3_summary['part3a_archival_funnel']['ews_bulge_survival_g18'])                # 0.3526
    f_surv_g165_pre = float(o3_summary['part3a_archival_funnel']['ews_bulge_bright_g165_quality_survival'])  # 0.8511
    f_surv_g165_all = float(o3_summary['part3a_archival_funnel']['ews_bulge_bright_g165_yield_of_all_ews'])  # 0.0715
    t_ews_g18_yr = float(o3_summary['part3a_archival_funnel']['quality_comparison']['ews_bulge_bwsb_g18_592']['joint_overlap_d']['mean']) / P38.JULIAN_YEAR_DAYS
    t_ews_g165_yr = float(o3_summary['part3a_archival_funnel']['quality_comparison']['ews_bulge_bright_g165_120']['joint_overlap_d']['mean']) / P38.JULIAN_YEAR_DAYS

    # Read Phase 38 idealized bulge & northern full-5.5yr exposures for direct comparison
    p38_feas = pd.read_csv(ROOT / '03_validation/phase38/results/feasibility_scaling.csv')

    rows = []
    for mname in ('halo_isothermal', 'galactic_disk'):
        model = P38.POPULATION_MODELS[mname]
        for a_km in (1.0e5, 1.0e6):
            # Reference Phase 38 idealized deep bulge (5.5 yr, isolated ZTF efficiency)
            ref_id = p38_feas[
                (p38_feas['population_model'] == mname)
                & (np.isclose(p38_feas['throat_radius_km'], a_km, rtol=1e-3))
                & (p38_feas['architecture'] == 'deep_bulge_5p5yr')
                & (p38_feas['n_stars'] == 10000)
            ].iloc[0]
            e1_p38_ideal_bulge = float(ref_id['exposure_per_star_pc3'])

            # Gap-closed current Northern ZTF per-star exposure
            e1_north_curr = float(part4a['exposure_3234_comparison'][mname][f'a_{int(a_km)}km']['ztf_per_star_exposure_p39'])

            # Gap-closed Northern full 5.5 yr (scale P38 full_dr4_b14_5p5yr by same P39/P38 ratio)
            ref_n5 = p38_feas[
                (p38_feas['population_model'] == mname)
                & (np.isclose(p38_feas['throat_radius_km'], a_km, rtol=1e-3))
                & (p38_feas['architecture'] == 'full_dr4_b14_5p5yr')
                & (p38_feas['n_stars'] == 10000)
            ].iloc[0]
            z_ratio = float(part4a['exposure_3234_comparison'][mname][f'a_{int(a_km)}km']['ztf_exposure_ratio_p39_over_p38'])
            e1_north_5p5 = float(ref_n5['exposure_per_star_pc3']) * z_ratio

            # Genuine Bulge per-star exposures at (l=2, b=-3, D_S=7.5 kpc)
            # 1) Archived EWS overlap (~2.11-2.23 yr)
            e1_stratum_ews = {}
            e1_stratum_5yr = {}
            for gs, bp in bulge_params.items():
                t_ov = t_ews_g165_yr if gs == 'bright_le16p5' else t_ews_g18_yr
                e1_stratum_ews[gs] = compute_single_star_exposure(
                    model, a_km, 7.5, 2.0, -3.0, t_ov,
                    lambda th, te, u, _bp=bp: eval_bulge_eff(th, te, u, _bp),
                )
                bp_5yr = BulgeEffParams(
                    g_stratum=bp.g_stratum, eps_max=bp.eps_max, theta50_0_mas=bp.theta50_0_mas,
                    theta_u_quad=bp.theta_u_quad, p_theta=bp.p_theta, t_short_d=bp.t_short_d,
                    p_short=bp.p_short, alpha_long=bp.alpha_long, p_long=bp.p_long,
                    u50=bp.u50, p_u=bp.p_u, baseline_days=5.0 * P38.JULIAN_YEAR_DAYS,
                )
                e1_stratum_5yr[gs] = compute_single_star_exposure(
                    model, a_km, 7.5, 2.0, -3.0, 5.0,
                    lambda th, te, u, _bp=bp_5yr: eval_bulge_eff(th, te, u, _bp),
                )

            e1_g18_ews = sum(w_g18[gs] * e1_stratum_ews[gs] for gs in w_g18)
            e1_g18_5yr = sum(w_g18[gs] * e1_stratum_5yr[gs] for gs in w_g18)
            e1_g165_ews = e1_stratum_ews['bright_le16p5']
            e1_g165_5yr = e1_stratum_5yr['bright_le16p5']

            archs = [
                ('northern_ztf_current_gapclosed', 'Northern |b|=14 ZTF (1.23 yr, gap-closed)', 1.232, e1_north_curr, 0.88, 0.88),
                ('northern_full_5p5yr_gapclosed', 'Northern |b|=14 full 5.5 yr (gap-closed)', 5.5, e1_north_5p5, 0.88, 0.88),
                ('bulge_idealized_p38_upper_bound', 'Bulge idealized isolated transfer (P38, 5.5 yr)', 5.5, e1_p38_ideal_bulge, 1.0, 1.0),
                ('bulge_bwsb_g18_ews_2p2yr', 'Bulge BWSB G<=18 (archived EWS 2.23 yr)', round(t_ews_g18_yr, 2), e1_g18_ews, f_surv_g18, f_surv_g18),
                ('bulge_bwsb_g18_full_5p0yr', 'Bulge BWSB G<=18 (full archival 5.0 yr)', 5.0, e1_g18_5yr, f_surv_g18, f_surv_g18),
                ('bulge_bright_g165_ews_2p1yr', 'Bulge bright giants G<=16.5 (archived EWS 2.11 yr)', round(t_ews_g165_yr, 2), e1_g165_ews, f_surv_g165_pre, f_surv_g165_all),
                ('bulge_bright_g165_full_5p0yr', 'Bulge bright giants G<=16.5 (full archival 5.0 yr)', 5.0, e1_g165_5yr, f_surv_g165_pre, f_surv_g165_all),
            ]
            for arch_key, arch_label, t_yr, e1, surv_pre, surv_unselected in archs:
                usable_0p1 = 2.995732273553991 / (0.1 * max(e1, 1.0e-30))
                usable_0p01 = 10.0 * usable_0p1
                enrolled_pre_0p1 = usable_0p1 / surv_pre
                enrolled_unsel_0p1 = usable_0p1 / surv_unselected
                rows.append({
                    'population_model': mname,
                    'throat_radius_km': a_km,
                    'architecture': arch_key,
                    'label': arch_label,
                    'overlap_yr': t_yr,
                    'exposure_per_usable_star_pc3': e1,
                    'gain_vs_current_north_usable': round(e1 / max(e1_north_curr, 1.0e-30), 2),
                    'ratio_vs_p38_idealized_bulge': round(e1 / max(e1_p38_ideal_bulge, 1.0e-30), 4),
                    'survival_preselected_gcut': round(surv_pre, 4),
                    'survival_unselected_ogle': round(surv_unselected, 4),
                    'usable_stars_for_n0_0p1': int(round(usable_0p1)) if usable_0p1 < 1e12 else 10**12,
                    'enrolled_preselected_for_n0_0p1': int(round(enrolled_pre_0p1)) if enrolled_pre_0p1 < 1e12 else 10**12,
                    'enrolled_unselected_for_n0_0p1': int(round(enrolled_unsel_0p1)) if enrolled_unsel_0p1 < 1e12 else 10**12,
                    'usable_stars_for_n0_0p01': int(round(usable_0p01)) if usable_0p01 < 1e12 else 10**12,
                    'n0_95_at_10k_usable_pc3': round(2.995732273553991 / max(1e4 * e1, 1.0e-30), 5),
                    'n0_95_at_100k_usable_pc3': round(2.995732273553991 / max(1e5 * e1, 1.0e-30), 5),
                })
    return pd.DataFrame(rows)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ts = time.monotonic()

    o2_summary = json.loads(O2_SUMMARY.read_text())
    o2_trials = pd.read_csv(O2_TRIALS)
    o3_summary = json.loads(O3_SUMMARY.read_text())
    o3_trials = pd.read_csv(O3_TRIALS)
    p38_summary = json.loads(P38_SUMMARY.read_text())
    p22_scores = pd.read_csv(P22_SCORES, dtype={'source_id': str})

    print('[P39-O4] Fitting gap-closed Northern ZTF efficiency surface (11 anchors across u0 in [0.10, 1.85])...', flush=True)
    p_gc, ztf_fit_rows = fit_gapclosed_ztf_params(o2_summary)
    max_ztf_res = max(abs(r['residual']) for r in ztf_fit_rows)
    print(f'  ZTF 11-anchor fit: u_trans={p_gc.u_trans:.3f}, max |resid|={max_ztf_res:.4f}', flush=True)

    print('[P39-O4] Recomputing 3,234-star gap-closed exposure & validating Arm 2B...', flush=True)
    part4a = compute_part4a_gapclosed_3234(p_gc, o2_trials, p38_summary)

    print('[P39-O4] Fitting empirical Galactic bulge Detector v5 efficiency by G stratum (P22 + P39 v5)...', flush=True)
    bulge_params, bulge_audit_rows = fit_bulge_eff_by_g_stratum(o3_trials, p22_scores)
    for gs, bp in bulge_params.items():
        print(f'  Bulge {gs:16s}: eps_max={bp.eps_max:.3f}, theta50={bp.theta50_0_mas:.2f} mas, '
              f't_short={bp.t_short_d:.1f} d, alpha_long={bp.alpha_long:.2f}, u50={bp.u50:.2f}', flush=True)

    print('[P39-O4] Computing genuine Galactic bulge usable & enrolled star requirements...', flush=True)
    feas_df = compute_part4b_genuine_bulge_feasibility(p_gc, bulge_params, o3_summary, part4a)
    feas_df.to_csv(OUT_DIR / 'objective4_genuine_bulge_feasibility.csv', index=False)

    summary = {
        'objective': 'Phase 39 Objective 4 — Gap-closed Phase 38 exposure & genuine Galactic bulge discovery potential',
        'ztf_gapclosed_params': p_gc.__dict__,
        'ztf_11anchor_calibration': ztf_fit_rows,
        'ztf_11anchor_max_abs_resid': round(max_ztf_res, 4),
        'part4a_gapclosed_3234': part4a,
        'bulge_empirical_params': {k: v.__dict__ for k, v in bulge_params.items()},
        'bulge_calibration_audit': bulge_audit_rows,
        'runtime_seconds': round(time.monotonic() - ts, 2),
    }
    (OUT_DIR / 'objective4_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

    print('\n[P39-O4] Genuine Discovery Potential (Halo a = 10^6 km, n0 = 0.1 pc^-3):')
    sub = feas_df[(feas_df['population_model'] == 'halo_isothermal') & (feas_df['throat_radius_km'] == 1.0e6)]
    for r in sub.itertuples(index=False):
        print(f"  {r.architecture:34s}: usable={r.usable_stars_for_n0_0p1:8,d} | "
              f"enrolled(pre)={r.enrolled_preselected_for_n0_0p1:8,d} | "
              f"enrolled(unsel)={r.enrolled_unselected_for_n0_0p1:9,d} | "
              f"vs_P38_bulge={r.ratio_vs_p38_idealized_bulge:.3f}x | gain_vs_North={r.gain_vs_current_north_usable:.1f}x")
    print('\n[P39-O4] Genuine Discovery Potential (Halo a = 10^5 km, n0 = 0.1 pc^-3):')
    sub5 = feas_df[(feas_df['population_model'] == 'halo_isothermal') & (feas_df['throat_radius_km'] == 1.0e5)]
    for r in sub5.itertuples(index=False):
        print(f"  {r.architecture:34s}: usable={r.usable_stars_for_n0_0p1:10,d} | "
              f"enrolled(pre)={r.enrolled_preselected_for_n0_0p1:10,d} | "
              f"vs_P38_bulge={r.ratio_vs_p38_idealized_bulge:.4f}x | gain_vs_North={r.gain_vs_current_north_usable:.2f}x")
    print(f'[P39-O4] Done in {summary["runtime_seconds"]:.1f}s', flush=True)


if __name__ == '__main__':
    main()
