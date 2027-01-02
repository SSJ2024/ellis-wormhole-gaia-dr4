"""Phase 38 Objectives 3 & 4: Effective observational exposure, exclusion limits, and feasibility scaling.

Integrates the physical Galactic Ellis wormhole microlensing rate (`phase38_population.py`)
over all 3,234 searched stars (`searched_stars_3234.csv`), accounting for:
  - Per-star Gaia DR4 EDSD distance posteriors (plus sensitivity checks against
    `distance_gspphot`, fixed prior scale lengths L in {0.75, 2.50} kpc, and D_S = 2 kpc),
  - Actual survey time-coverage baselines and qualifying window fractions
    (ZTF: TCB [3050, 3500] = 450 d; ASAS-SN: early/mid/late = 1,600 d split by g-band eligibility),
  - Three bracketing detector efficiency models calibrated to Phase 36 (ZTF) and Phase 37 (ASAS-SN):
      1. `empirical_anchored`       — smooth physical response calibrated to all Phase 36/37 cells
      2. `conservative_anchor_ci_lo`— strictly zero outside Phase 36/37 tested box, lower 95% CI inside
      3. `idealized_ceiling`        — epsilon = 1 for u0 <= 1.85 over full joint baseline
  - Exact Poisson 95% CL upper limits n_{0,95}(a) = -ln(0.05) / E_eff(a) with shared-field
    correlation sensitivity (Kish N_eff(rho) for rho in {0, 0.01, 0.05, 0.10}),
  - Discovery feasibility scaling for N = 10^4, 10^5, 10^6 stars across three survey architectures.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import sys
from dataclasses import dataclass

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import phase38_catalog as C38
import phase38_population as P38

POISSON_95_ZERO = -math.log(0.05)  # 2.995732273553991
LOCAL_STELLAR_DENSITY_PC3 = 0.10   # Local solar-neighborhood stellar density ~0.1 pc^-3

# Survey joint-overlap intervals (TCB days) matching Phase 36 and Phase 37 protocols
ZTF_OVERLAP_DAYS = 450.0           # TCB [3050, 3500]
ZTF_OVERLAP_YR = ZTF_OVERLAP_DAYS / P38.JULIAN_YEAR_DAYS
ASASSN_EPOCHS_DAYS = {
    'early': 600.0,   # [1900, 2500)
    'middle': 550.0,  # [2500, 3050)
    'late': 450.0,    # [3050, 3500)
}
ASASSN_TOTAL_YR = sum(ASASSN_EPOCHS_DAYS.values()) / P38.JULIAN_YEAR_DAYS

# Empirical anchor bounds tested directly by Phase 36 (ZTF) and Phase 37 (ASAS-SN).
# IMPORTANT: Phase 36 and Phase 37 tested ONLY two disjoint u0 intervals:
#   low_u0  in [0.10, 0.35]
#   high_u0 in [1.15, 1.85]
# The interior interval u0 in (0.35, 1.15) was NOT injected in Phase 36/37 and is tracked separately.
ANCHOR_TE_MIN_D = 24.65
ANCHOR_TE_MAX_D = 532.0
ANCHOR_THETA_MIN_MAS = 0.712
ANCHOR_THETA_MAX_MAS = 15.36
TESTED_U0_LOW = (0.10, 0.35)
TESTED_U0_HIGH = (1.15, 1.85)
UNTESTED_U0_GAP = (0.35, 1.15)
INTEGRATION_U0_MAX = 2.0  # Shared identical [0, u_max] domain for empirical AND idealized ceiling

# Exact Phase 36 ZTF benchmark measurements (from 03_validation/phase36/results/recovery_by_radius_impact.csv)
PHASE36_ANCHORS = (
    # (name, theta_E_mas, t_E_days, u0_lo, u0_hi, rate, ci_lo, ci_hi)
    ('a10000_low', 0.712653, 24.6786, 0.10, 0.35, 0.05, 0.00, 0.15),
    ('a10000_high', 0.712653, 24.6786, 1.15, 1.85, 0.00, 0.00, 0.00),
    ('a100000_low', 3.307842, 114.5477, 0.10, 0.35, 1.00, 1.00, 1.00),
    ('a100000_high', 3.307842, 114.5477, 1.15, 1.85, 0.75, 0.55, 0.90),
    ('a1000000_low', 15.353642, 531.6834, 0.10, 0.35, 0.75, 0.55, 0.90),
    ('a1000000_high', 15.353642, 531.6834, 1.15, 1.85, 0.05, 0.00, 0.15),
    ('pos_ref', 4.000000, 120.0000, 0.10, 0.35, 0.975, 0.925, 1.00),
)

# Exact Phase 37 ASAS-SN measurements split by V+g (m14 fields, 20 stars) vs V-only (p14 fields, 20 stars)
# From 03_validation/phase37/results/field_recovery.csv
PHASE37_ASASSN_RATES = {
    ('Vg', 'early'): {'a10k': 0.00, 'a100k': 0.50, 'a1M': 0.20, 'ref': 0.95},
    ('Vg', 'middle'): {'a10k': 0.00, 'a100k': 0.65, 'a1M': 0.30, 'ref': 0.95},
    ('Vg', 'late'): {'a10k': 0.00, 'a100k': 0.70, 'a1M': 0.55, 'ref': 0.90},
    ('V', 'early'): {'a10k': 0.00, 'a100k': 0.35, 'a1M': 0.00, 'ref': 0.70},
    ('V', 'middle'): {'a10k': 0.00, 'a100k': 0.35, 'a1M': 0.00, 'ref': 0.55},
    ('V', 'late'): {'a10k': 0.00, 'a100k': 0.10, 'a1M': 0.00, 'ref': 0.30},
}

# Exact Phase 37 4-field cluster bootstrap lower 95% CIs (from 03_validation/phase37/results/recovery_by_radius_epoch.csv)
PHASE37_CI_LO_BY_EPOCH = {
    'early': (0.00, 0.275, 0.00),   # (10k, 100k, 1M)
    'middle': (0.00, 0.300, 0.00),
    'late': (0.00, 0.100, 0.00),
}

RHO_GRID = (0.0, 0.01, 0.05, 0.10)
DENSITY_BENCHMARKS_PC3 = (1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2, 1.0e-1, 1.0, 10.0, 100.0)


@dataclass(frozen=True)
class EfficiencyParams:
    """Smooth physical detector efficiency parameterization calibrated to Phase 36/37."""
    eps_max: float
    theta50_0_mas: float
    theta_u_quad: float
    p_theta: float
    t_short_d: float
    p_short: float
    alpha_long_low: float   # t_long(low u0) = alpha_long_low * baseline_days
    alpha_long_high: float  # t_long(high u0) = alpha_long_high * baseline_days
    p_long: float
    u50_dim: float
    p_u: float
    baseline_days: float
    u_max: float = INTEGRATION_U0_MAX


# Calibrated ZTF Detector v5 response matching all 7 Phase 36 anchor measurements within <= 0.020
ZTF_EFF_PARAMS = EfficiencyParams(
    eps_max=1.000,
    theta50_0_mas=1.0406,
    theta_u_quad=0.4972,
    p_theta=4.2,
    t_short_d=29.8907,
    p_short=3.4,
    alpha_long_low=1.6145,   # t_long(low u0) ~ 726 d for 450 d baseline -> 0.750 at 532 d
    alpha_long_high=0.4933,  # t_long(high u0) ~ 222 d for 450 d baseline -> 0.050 at 532 d
    p_long=3.8,
    u50_dim=3.50,
    p_u=4.0,
    baseline_days=ZTF_OVERLAP_DAYS,
    u_max=INTEGRATION_U0_MAX,
)

# Calibrated ASAS-SN (band_class, epoch) parameters matching all 24 Phase 37 cells within <= 0.040
ASASSN_EFF_TABLE: dict[tuple[str, str], tuple[float, float, float, float]] = {
    # (band_class, epoch): (eps_max, alpha_long_low, alpha_long_high, u50_dim)
    ('Vg', 'early'): (0.9989, 0.8642, 0.6068, 0.7695),
    ('Vg', 'middle'): (0.9852, 0.9961, 0.6503, 1.3920),
    ('Vg', 'late'): (0.9289, 2.0503, 0.7813, 1.7691),
    ('V', 'early'): (0.9648, 0.3245, 0.1000, 0.5000),
    ('V', 'middle'): (0.8969, 0.2559, 0.1963, 1.2655),
    ('V', 'late'): (0.3333, 0.4450, 0.1000, 0.5000),
}


def _eval_ztf_efficiency(
    theta_e_mas: np.ndarray,
    t_e_days: np.ndarray,
    u0: np.ndarray,
    params: EfficiencyParams = ZTF_EFF_PARAMS,
) -> np.ndarray:
    """Evaluate smooth physical efficiency epsilon(theta_E, t_E, u_0) in [0, 1]."""
    th = np.maximum(np.asarray(theta_e_mas, dtype=float), 1.0e-12)
    te = np.maximum(np.asarray(t_e_days, dtype=float), 1.0e-12)
    u = np.asarray(u0, dtype=float)

    theta50 = params.theta50_0_mas * (1.0 + params.theta_u_quad * u * u)
    s_theta = 1.0 / (1.0 + (theta50 / th) ** params.p_theta)
    s_short = 1.0 / (1.0 + (params.t_short_d / te) ** params.p_short)

    # Smooth transition between brightening-core (u0 < 0.85) and dimming-wing (u0 > 0.85)
    w_high = 1.0 / (1.0 + np.exp(-(u - 0.85) / 0.18))
    t_long = params.baseline_days * (
        params.alpha_long_low + (params.alpha_long_high - params.alpha_long_low) * w_high
    )
    s_long = 1.0 / (1.0 + (te / t_long) ** params.p_long)
    s_u = 1.0 / (1.0 + (u / params.u50_dim) ** params.p_u)

    eff = params.eps_max * s_theta * s_short * s_long * s_u
    eff = np.where((u >= 0.0) & (u <= params.u_max), eff, 0.0)
    return np.clip(eff, 0.0, 1.0)


def _eval_asassn_epoch_efficiency(
    theta_e_mas: np.ndarray,
    t_e_days: np.ndarray,
    u0: np.ndarray,
    band_class: str,
    epoch: str,
) -> np.ndarray:
    """ASAS-SN efficiency calibrated to Phase 37 (Vg vs V-only across early/middle/late)."""
    eps_max, al_lo, al_hi, u50 = ASASSN_EFF_TABLE[(band_class, epoch)]
    p = EfficiencyParams(
        eps_max=eps_max,
        theta50_0_mas=1.35,
        theta_u_quad=0.25,
        p_theta=4.2,
        t_short_d=38.0,
        p_short=3.4,
        alpha_long_low=al_lo,
        alpha_long_high=al_hi,
        p_long=3.6,
        u50_dim=u50,
        p_u=4.0,
        baseline_days=550.0,
        u_max=INTEGRATION_U0_MAX,
    )
    return _eval_ztf_efficiency(theta_e_mas, t_e_days, u0, params=p)


def _piecewise_log_ci_lo(
    theta_e_mas: np.ndarray,
    t_e_days: np.ndarray,
    ci_lo_triple: tuple[float, float, float],
) -> np.ndarray:
    """Data-driven piecewise-linear lower envelope in log(theta_E) and log(t_E) from 3 anchor CI-lo values.

    Uses the minimum of the log(theta_E) and log(t_E) interpolants between the exact Phase 36/37
    anchor coordinates (10k, 100k, 1M km) and returns 0 strictly outside the anchor interval.
    """
    th_nodes = np.log(np.array([ANCHOR_THETA_MIN_MAS, 3.307842, ANCHOR_THETA_MAX_MAS], dtype=float))
    te_nodes = np.log(np.array([ANCHOR_TE_MIN_D, 114.5477, ANCHOR_TE_MAX_D], dtype=float))
    y_nodes = np.array(ci_lo_triple, dtype=float)
    lth = np.log(np.maximum(theta_e_mas, 1.0e-30))
    lte = np.log(np.maximum(t_e_days, 1.0e-30))
    v_th = np.interp(lth, th_nodes, y_nodes, left=0.0, right=0.0)
    v_te = np.interp(lte, te_nodes, y_nodes, left=0.0, right=0.0)
    return np.minimum(v_th, v_te)


def _integrate_u_interval(
    th: np.ndarray,
    te: np.ndarray,
    u_lo: float,
    u_hi: float,
    eval_fn,
    n_u: int = 16,
) -> np.ndarray:
    nodes, weights = np.polynomial.legendre.leggauss(n_u)
    u_grid = 0.5 * (nodes + 1.0) * (u_hi - u_lo) + u_lo
    wu = 0.5 * weights * (u_hi - u_lo)
    th_b = th[..., None]
    te_b = te[..., None]
    u_b = u_grid.reshape((1,) * th.ndim + (n_u,))
    return np.sum(eval_fn(th_b, te_b, u_b) * wu, axis=-1)


def u_eff_decomposed(
    theta_e_mas: np.ndarray,
    t_e_days: np.ndarray,
    survey: str = 'ZTF',
    band_class: str = 'ZTF',
    epoch: str = 'late',
    baseline_days_override: float | None = None,
    n_u: int = 16,
) -> dict[str, np.ndarray]:
    """Compute exact decomposed impact-parameter widths on shared [0, 2.0] domain.

    Integrates piecewise over exact disjoint u0 sub-intervals:
      - [0.00, 0.10): untested inner edge
      - [0.10, 0.35]: Phase 36/37 tested low-u0 stratum
      - (0.35, 1.15): Phase 36/37 UNTESTED interior gap
      - [1.15, 1.85]: Phase 36/37 tested high-u0 stratum
      - (1.85, 2.00]: untested outer edge

    Returns dict of arrays matching `theta_e_mas.shape`:
      - `u_emp`: empirical calibrated U_eff over [0, 2.0]
      - `u_emp_1p85`: empirical calibrated U_eff over [0, 1.85]
      - `u_tested_box`: empirical U_eff strictly inside tested (tE, thetaE) AND tested u0 union
      - `u_untested_gap`: empirical U_eff inside tested (tE, thetaE) AND untested u0 in (0.35, 1.15)
      - `u_cons_tested`: data-driven Phase 36/37 CI-lo lower sensitivity bracket, strictly zero in
                         untested (0.35, 1.15) gap and outside tested (tE, thetaE) bounds
      - `u_ceiling_2p0`: idealized epsilon=1 width over [0, 2.0] (exact match to u_emp domain)
      - `u_ceiling_1p85`: idealized epsilon=1 width over [0, 1.85] (exact match to u_emp_1p85 domain)
    """
    th = np.asarray(theta_e_mas, dtype=float)
    te = np.asarray(t_e_days, dtype=float)
    in_box_kin = (
        (te >= ANCHOR_TE_MIN_D) & (te <= ANCHOR_TE_MAX_D)
        & (th >= ANCHOR_THETA_MIN_MAS) & (th <= ANCHOR_THETA_MAX_MAS)
    )

    if survey == 'ZTF':
        params = ZTF_EFF_PARAMS
        if baseline_days_override is not None:
            params = EfficiencyParams(
                eps_max=params.eps_max,
                theta50_0_mas=params.theta50_0_mas,
                theta_u_quad=params.theta_u_quad,
                p_theta=params.p_theta,
                t_short_d=params.t_short_d,
                p_short=params.p_short,
                alpha_long_low=params.alpha_long_low,
                alpha_long_high=params.alpha_long_high,
                p_long=params.p_long,
                u50_dim=params.u50_dim,
                p_u=params.p_u,
                baseline_days=float(baseline_days_override),
                u_max=params.u_max,
            )
        eval_fn = lambda a, b, u: _eval_ztf_efficiency(a, b, u, params=params)
    elif survey == 'ASAS-SN':
        eval_fn = lambda a, b, u: _eval_asassn_epoch_efficiency(a, b, u, band_class=band_class, epoch=epoch)
    else:
        raise ValueError(f'Unknown survey: {survey}')

    u_inner = _integrate_u_interval(th, te, 0.0, TESTED_U0_LOW[0], eval_fn, n_u=8)
    u_low = _integrate_u_interval(th, te, TESTED_U0_LOW[0], TESTED_U0_LOW[1], eval_fn, n_u=n_u)
    u_gap = _integrate_u_interval(th, te, UNTESTED_U0_GAP[0], UNTESTED_U0_GAP[1], eval_fn, n_u=n_u)
    u_high = _integrate_u_interval(th, te, TESTED_U0_HIGH[0], TESTED_U0_HIGH[1], eval_fn, n_u=n_u)
    u_outer = _integrate_u_interval(th, te, TESTED_U0_HIGH[1], INTEGRATION_U0_MAX, eval_fn, n_u=8)

    u_emp = u_inner + u_low + u_gap + u_high + u_outer
    u_emp_1p85 = u_inner + u_low + u_gap + u_high
    u_tested_box = np.where(in_box_kin, u_low + u_high, 0.0)
    u_untested_gap = np.where(in_box_kin, u_gap, 0.0)

    # Exact data-driven conservative lower sensitivity bracket strictly on tested u0 strata
    w_low = TESTED_U0_LOW[1] - TESTED_U0_LOW[0]    # 0.25
    w_high = TESTED_U0_HIGH[1] - TESTED_U0_HIGH[0]  # 0.70
    if survey == 'ZTF':
        ci_lo_low = _piecewise_log_ci_lo(th, te, (0.00, 1.00, 0.55))
        ci_lo_high = _piecewise_log_ci_lo(th, te, (0.00, 0.55, 0.00))
        u_cons_tested = np.where(
            in_box_kin,
            np.minimum(u_low, ci_lo_low * w_low) + np.minimum(u_high, ci_lo_high * w_high),
            0.0,
        )
    else:
        # Phase 37 pooled 4-field cluster CI-lo applied strictly on tested u0 union (zero in gap)
        ci_lo_pool = _piecewise_log_ci_lo(th, te, PHASE37_CI_LO_BY_EPOCH[epoch])
        u_cons_tested = np.where(
            in_box_kin,
            np.minimum(u_low + u_high, ci_lo_pool * (w_low + w_high)),
            0.0,
        )

    return {
        'u_emp': u_emp,
        'u_emp_1p85': u_emp_1p85,
        'u_low_raw': u_low,
        'u_high_raw': u_high,
        'u_tested_raw': u_low + u_high,
        'u_gap_raw': u_gap,
        'u_tested_box': u_tested_box,
        'u_untested_gap': u_untested_gap,
        'u_cons_tested': u_cons_tested,
        'u_ceiling_2p0': np.full(th.shape, INTEGRATION_U0_MAX, dtype=float),
        'u_ceiling_1p85': np.full(th.shape, TESTED_U0_HIGH[1], dtype=float),
    }


def u_eff_width(
    theta_e_mas: np.ndarray,
    t_e_days: np.ndarray,
    mode: str,
    survey: str = 'ZTF',
    band_class: str = 'ZTF',
    epoch: str = 'late',
    baseline_days_override: float | None = None,
    n_u: int = 16,
) -> tuple[np.ndarray, np.ndarray]:
    """Compatibility wrapper returning (u_eff, u_tested_box) for a single efficiency mode."""
    dec = u_eff_decomposed(
        theta_e_mas, t_e_days, survey=survey, band_class=band_class,
        epoch=epoch, baseline_days_override=baseline_days_override, n_u=n_u,
    )
    if mode == 'empirical_anchored':
        return dec['u_emp'], dec['u_tested_box']
    if mode == 'conservative_anchor_ci_lo':
        return dec['u_cons_tested'], dec['u_cons_tested']
    if mode == 'idealized_ceiling':
        return dec['u_ceiling_2p0'], dec['u_tested_box']
    raise ValueError(f'Unknown efficiency mode: {mode}')


def verify_efficiency_calibration() -> dict:
    """Check how closely the calibrated ZTF and ASAS-SN efficiency curves reproduce Phase 36/37."""
    u_low = np.linspace(0.10, 0.35, 25)
    u_high = np.linspace(1.15, 1.85, 25)
    p36_rows = []
    for name, th, te, ulo, uhi, obs, ci_lo, ci_hi in PHASE36_ANCHORS:
        ug = np.linspace(ulo, uhi, 25)
        pred = float(np.mean(_eval_ztf_efficiency(np.full_like(ug, th), np.full_like(ug, te), ug)))
        p36_rows.append({
            'scenario': name,
            'theta_e_mas': th,
            't_e_days': te,
            'observed_rate': obs,
            'ci_lo': ci_lo,
            'ci_hi': ci_hi,
            'model_rate': round(pred, 4),
            'residual': round(pred - obs, 4),
        })

    p37_rows = []
    # Phase 37 pooled over 50% low_u0 + 50% high_u0 at fixed (10k, 100k, 1M) and low_u0 for ref
    geom = {
        'a10k': (0.712653, 24.6786, False),
        'a100k': (3.307842, 114.5477, False),
        'a1M': (15.353642, 531.6834, False),
        'ref': (4.000000, 120.0000, True),
    }
    for (bcls, ep), obs_map in PHASE37_ASASSN_RATES.items():
        for sc, (th, te, low_only) in geom.items():
            if low_only:
                pred = float(np.mean(_eval_asassn_epoch_efficiency(np.full_like(u_low, th), np.full_like(u_low, te), u_low, bcls, ep)))
            else:
                p_lo = float(np.mean(_eval_asassn_epoch_efficiency(np.full_like(u_low, th), np.full_like(u_low, te), u_low, bcls, ep)))
                p_hi = float(np.mean(_eval_asassn_epoch_efficiency(np.full_like(u_high, th), np.full_like(u_high, te), u_high, bcls, ep)))
                pred = 0.5 * (p_lo + p_hi)
            obs = obs_map[sc]
            p37_rows.append({
                'band_class': bcls,
                'epoch': ep,
                'scenario': sc,
                'observed_rate': obs,
                'model_rate': round(pred, 4),
                'residual': round(pred - obs, 4),
            })

    return {
        'phase36_ztf_fit': p36_rows,
        'phase36_max_abs_residual': float(max(abs(r['residual']) for r in p36_rows)),
        'phase37_asassn_fit': p37_rows,
        'phase37_max_abs_residual': float(max(abs(r['residual']) for r in p37_rows)),
    }


def _star_distance_nodes(
    row,
    distance_mode: str = 'edsd_posterior',
    n_nodes: int = 7,
) -> tuple[np.ndarray, np.ndarray]:
    """Return quadrature nodes and weights (d_s_kpc, w_ds) for a single star."""
    if distance_mode == 'fixed_2kpc':
        return np.array([2.0], dtype=float), np.array([1.0], dtype=float)
    if distance_mode == 'gspphot':
        d = float(row.d_gspphot_kpc)
        if not math.isfinite(d) or d <= 0.05:
            d = float(row.d_edsd_median_kpc)
        return np.array([d], dtype=float), np.array([1.0], dtype=float)
    if distance_mode == 'edsd_median':
        return np.array([float(row.d_edsd_median_kpc)], dtype=float), np.array([1.0], dtype=float)

    if distance_mode == 'edsd_posterior':
        l_kpc = float(row.edsd_scale_kpc)
    elif distance_mode == 'edsd_L0p75':
        l_kpc = 0.75
    elif distance_mode == 'edsd_L2p50':
        l_kpc = 2.50
    else:
        raise ValueError(f'Unknown distance_mode: {distance_mode}')

    r_grid, weights, _ = C38.distance_posterior_quadrature(
        row.parallax,
        row.parallax_error,
        scale_length_kpc=l_kpc,
        parallax_bias_mas=row.tentative_parallax_bias,
    )
    # Compress 240-point posterior to n_nodes equal-probability quantile midpoints
    cdf = np.cumsum(weights)
    q_edges = (np.arange(n_nodes, dtype=float) + 0.5) / float(n_nodes)
    d_nodes = np.interp(q_edges, cdf, r_grid)
    w_nodes = np.full(n_nodes, 1.0 / float(n_nodes), dtype=float)
    return d_nodes, w_nodes


class _UEffGrid:
    """Fast 2D bilinear lookup in (log theta_E, log t_E) for exact u_eff_decomposed."""

    def __init__(
        self,
        survey: str,
        band_class: str,
        epoch: str,
        baseline_days_override: float | None = None,
        n_th: int = 128,
        n_te: int = 128,
    ) -> None:
        self.lth_min = math.log(1.0e-3)
        self.lth_max = math.log(1.0e3)
        self.lte_min = math.log(0.5)
        self.lte_max = math.log(5.0e4)
        self.n_th = n_th
        self.n_te = n_te
        lth = np.linspace(self.lth_min, self.lth_max, n_th)
        lte = np.linspace(self.lte_min, self.lte_max, n_te)
        self.inv_dth = (n_th - 1) / (self.lth_max - self.lth_min)
        self.inv_dte = (n_te - 1) / (self.lte_max - self.lte_min)
        th_2d, te_2d = np.meshgrid(np.exp(lth), np.exp(lte), indexing='ij')
        dec = u_eff_decomposed(
            th_2d, te_2d, survey=survey, band_class=band_class,
            epoch=epoch, baseline_days_override=baseline_days_override,
        )
        self.survey = survey
        self.epoch = epoch
        self.u_emp = dec['u_emp']
        self.u_emp_1p85 = dec['u_emp_1p85']
        self.u_low_raw = dec['u_low_raw']
        self.u_high_raw = dec['u_high_raw']
        self.u_gap_raw = dec['u_gap_raw']

    def _interp(self, grid: np.ndarray, lth: np.ndarray, lte: np.ndarray) -> np.ndarray:
        fx = np.clip((lth - self.lth_min) * self.inv_dth, 0.0, self.n_th - 1.000001)
        fy = np.clip((lte - self.lte_min) * self.inv_dte, 0.0, self.n_te - 1.000001)
        ix = fx.astype(np.int32)
        iy = fy.astype(np.int32)
        tx = fx - ix
        ty = fy - iy
        return (
            (1.0 - tx) * (1.0 - ty) * grid[ix, iy]
            + tx * (1.0 - ty) * grid[ix + 1, iy]
            + (1.0 - tx) * ty * grid[ix, iy + 1]
            + tx * ty * grid[ix + 1, iy + 1]
        )

    def evaluate(self, th: np.ndarray, te: np.ndarray) -> dict[str, np.ndarray]:
        """Return decomposed U_eff lookup matching exact u_eff_decomposed."""
        lth = np.log(np.maximum(th, 1.0e-30))
        lte = np.log(np.maximum(te, 1.0e-30))
        in_box = (
            (te >= ANCHOR_TE_MIN_D) & (te <= ANCHOR_TE_MAX_D)
            & (th >= ANCHOR_THETA_MIN_MAS) & (th <= ANCHOR_THETA_MAX_MAS)
        )
        u_low = self._interp(self.u_low_raw, lth, lte)
        u_high = self._interp(self.u_high_raw, lth, lte)
        w_low = TESTED_U0_LOW[1] - TESTED_U0_LOW[0]
        w_high = TESTED_U0_HIGH[1] - TESTED_U0_HIGH[0]
        if self.survey == 'ZTF':
            ci_lo_low = _piecewise_log_ci_lo(th, te, (0.00, 1.00, 0.55))
            ci_lo_high = _piecewise_log_ci_lo(th, te, (0.00, 0.55, 0.00))
            u_cons = np.where(
                in_box,
                np.minimum(u_low, ci_lo_low * w_low) + np.minimum(u_high, ci_lo_high * w_high),
                0.0,
            )
        else:
            ci_lo_pool = _piecewise_log_ci_lo(th, te, PHASE37_CI_LO_BY_EPOCH[self.epoch])
            u_cons = np.where(in_box, np.minimum(u_low + u_high, ci_lo_pool * (w_low + w_high)), 0.0)
        return {
            'u_emp': self._interp(self.u_emp, lth, lte),
            'u_emp_1p85': self._interp(self.u_emp_1p85, lth, lte),
            'u_tested_box': np.where(in_box, u_low + u_high, 0.0),
            'u_untested_gap': np.where(in_box, self._interp(self.u_gap_raw, lth, lte), 0.0),
            'u_cons_tested': u_cons,
        }


_UEFF_CACHE: dict[tuple, _UEffGrid] = {}


def _get_ueff_grid(
    survey: str,
    band_class: str,
    epoch: str,
    baseline_days_override: float | None = None,
) -> _UEffGrid:
    key = (survey, band_class, epoch, baseline_days_override)
    if key not in _UEFF_CACHE:
        _UEFF_CACHE[key] = _UEffGrid(survey, band_class, epoch, baseline_days_override)
    return _UEFF_CACHE[key]


def compute_star_exposure_all_modes(
    star_row,
    model: P38.PopulationModel,
    radii_km: np.ndarray,
    d_nodes: np.ndarray,
    w_ds: np.ndarray,
    weight_ztf_windows: bool = True,
    n_x: int = 20,
    n_v: int = 20,
) -> dict[str, np.ndarray]:
    """Single-pass per-star exposure for empirical, conservative tested-only, and matched ceilings."""
    nodes_x, weights_x = np.polynomial.legendre.leggauss(n_x)
    x_grid = 0.5 * (nodes_x + 1.0)
    wx = 0.5 * weights_x

    l_deg = float(star_row.gaia_l)
    b_deg = float(star_row.gaia_b)
    ra_deg = float(star_row.gaia_ra)
    dec_deg = float(star_row.gaia_dec)
    pmra = float(star_row.gaia_pmra)
    pmdec = float(star_row.gaia_pmdec)
    survey = str(star_row.survey)

    radii = np.asarray(radii_km, dtype=float)
    n_r = len(radii)
    e_emp = np.zeros(n_r, dtype=float)
    e_emp_1p85 = np.zeros(n_r, dtype=float)
    e_tested = np.zeros(n_r, dtype=float)
    e_gap = np.zeros(n_r, dtype=float)
    e_cons = np.zeros(n_r, dtype=float)
    e_ceil_2p0 = np.zeros(n_r, dtype=float)
    e_ceil_1p85 = np.zeros(n_r, dtype=float)
    e_ceil_tested = np.zeros(n_r, dtype=float)
    e_ceil_gap = np.zeros(n_r, dtype=float)
    tau_total = np.zeros(n_r, dtype=float)

    if survey == 'ZTF':
        win_frac = float(star_row.n_t0_120_late) / 10.0 if weight_ztf_windows else 1.0
        win_frac = max(0.1, min(1.0, win_frac))
        epochs = [(ZTF_OVERLAP_YR * win_frac, 'ZTF', 'late')]
    else:
        bcls = 'Vg' if bool(star_row.has_g_band) else 'V'
        epochs = [
            (ASASSN_EPOCHS_DAYS['early'] / P38.JULIAN_YEAR_DAYS, bcls, 'early'),
            (ASASSN_EPOCHS_DAYS['middle'] / P38.JULIAN_YEAR_DAYS, bcls, 'middle'),
            (ASASSN_EPOCHS_DAYS['late'] / P38.JULIAN_YEAR_DAYS, bcls, 'late'),
        ]

    a_ref = 1.0e5
    a_scale = (radii / a_ref) ** (2.0 / 3.0)
    w_tested_u = (TESTED_U0_LOW[1] - TESTED_U0_LOW[0]) + (TESTED_U0_HIGH[1] - TESTED_U0_HIGH[0])  # 0.95
    w_gap_u = UNTESTED_U0_GAP[1] - UNTESTED_U0_GAP[0]  # 0.80

    for ds_kpc, w_d in zip(d_nodes, w_ds):
        dl_kpc = x_grid * ds_kpc
        ds_pc = ds_kpc * 1000.0
        f_sp = P38.spatial_density_ratio(model, dl_kpc, l_deg, b_deg)
        re_ref_km = P38.ellis_einstein_radius_km(a_ref, dl_kpc, ds_kpc)
        re_ref_pc = re_ref_km / P38.PC_KM
        th_ref_mas = (re_ref_km / (dl_kpc * P38.KPC_KM)) * P38.RAD_TO_MAS

        tau_ref = float(np.sum(wx * f_sp * math.pi * (re_ref_pc ** 2) * ds_pc))
        tau_total += w_d * tau_ref * (a_scale ** 2)

        drift = P38.mean_transverse_drift_km_s(
            model, dl_kpc, ds_kpc, l_deg, b_deg, ra_deg, dec_deg, pmra, pmdec,
        )
        sig = float(model.sigma_1d_km_s)
        v_hi = float(np.max(drift)) + 7.0 * sig
        v_grid = np.linspace(0.5, v_hi, n_v)
        dv = float(v_grid[1] - v_grid[0])

        pdf = P38.rice_pdf(v_grid[None, :], drift[:, None], sig)
        pdf /= np.maximum(np.sum(pdf, axis=1, keepdims=True) * dv, 1.0e-300)

        base_rate_ref = (
            (wx[:, None] * dv) * 2.0 * f_sp[:, None] * re_ref_pc[:, None]
            * (v_grid[None, :] * P38.KM_S_TO_PC_YR) * pdf * ds_pc
        )
        te_ref_d = re_ref_km[:, None] / (v_grid[None, :] * P38.DAY_S)

        th_all = a_scale[:, None, None] * th_ref_mas[None, :, None]
        te_all = a_scale[:, None, None] * te_ref_d[None, :, :]
        w_rate_all = a_scale[:, None, None] * base_rate_ref[None, :, :]
        in_box = (
            (te_all >= ANCHOR_TE_MIN_D) & (te_all <= ANCHOR_TE_MAX_D)
            & (th_all >= ANCHOR_THETA_MIN_MAS) & (th_all <= ANCHOR_THETA_MAX_MAS)
        )
        raw_sum = np.sum(w_rate_all, axis=(1, 2))
        raw_box_sum = np.sum(np.where(in_box, w_rate_all, 0.0), axis=(1, 2))

        for dt_yr, bcls, ep in epochs:
            grid = _get_ueff_grid(survey, bcls, ep)
            ev = grid.evaluate(th_all, te_all)
            fac = w_d * dt_yr
            e_emp += fac * np.sum(w_rate_all * ev['u_emp'], axis=(1, 2))
            e_emp_1p85 += fac * np.sum(w_rate_all * ev['u_emp_1p85'], axis=(1, 2))
            e_tested += fac * np.sum(w_rate_all * ev['u_tested_box'], axis=(1, 2))
            e_gap += fac * np.sum(w_rate_all * ev['u_untested_gap'], axis=(1, 2))
            e_cons += fac * np.sum(w_rate_all * ev['u_cons_tested'], axis=(1, 2))
            e_ceil_2p0 += fac * INTEGRATION_U0_MAX * raw_sum
            e_ceil_1p85 += fac * TESTED_U0_HIGH[1] * raw_sum
            e_ceil_tested += fac * w_tested_u * raw_box_sum
            e_ceil_gap += fac * w_gap_u * raw_box_sum

    return {
        'empirical_anchored': (e_emp, e_tested, e_gap, e_emp_1p85),
        'conservative_tested_only': (e_cons, e_cons, np.zeros_like(e_cons), e_cons),
        'idealized_ceiling': (e_ceil_2p0, e_ceil_tested, e_ceil_gap, e_ceil_1p85),
        'tau': tau_total,
    }


def compute_star_exposure_profile(
    star_row,
    model: P38.PopulationModel,
    radii_km: np.ndarray,
    eff_mode: str = 'empirical_anchored',
    distance_mode: str = 'edsd_posterior',
    weight_ztf_windows: bool = True,
    n_ds_nodes: int = 7,
    n_x: int = 20,
    n_v: int = 20,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute per-star effective exposure E_i(a) [pc^3], tested-box E_i(a) [pc^3], and raw tau_i(a) [pc^3]."""
    d_nodes, w_ds = _star_distance_nodes(star_row, distance_mode=distance_mode, n_nodes=n_ds_nodes)
    res = compute_star_exposure_all_modes(
        star_row, model, radii_km, d_nodes, w_ds,
        weight_ztf_windows=weight_ztf_windows, n_x=n_x, n_v=n_v,
    )
    mode_key = 'conservative_tested_only' if eff_mode == 'conservative_anchor_ci_lo' else eff_mode
    e_tot, e_tested, _, _ = res[mode_key]
    return e_tot, e_tested, res['tau']


def kish_design_effect(field_counts: dict[str, int], rho: float) -> tuple[float, float]:
    """Return (DEFF, N_eff / N) for clustered field counts under intraclass correlation rho."""
    ms = [int(v) for v in field_counts.values() if int(v) > 0]
    n_tot = sum(ms)
    if n_tot <= 0 or rho <= 0.0:
        return 1.0, 1.0
    m_w = sum(m * m for m in ms) / n_tot
    deff = 1.0 + (m_w - 1.0) * float(rho)
    return deff, 1.0 / deff


def compute_survey_architecture_exposure_per_star(
    radii_km: np.ndarray,
    model: P38.PopulationModel,
    cat_df: pd.DataFrame,
) -> pd.DataFrame:
    """Compare per-star effective exposure E_per_star(a) across three survey architectures:

    1. `current_ztf_b14_1p23yr`: Actual Northern |b|=14° Gaia DR4 + ZTF (450 d overlap, real distances).
    2. `full_dr4_b14_5p5yr`:     Same |b|=14° stars with full 5.5-yr Gaia DR4 + ground overlap (2,000 d).
    3. `deep_bulge_5p5yr_idealized_transfer`: Galactic bulge/inner-disk sightline (l=2°, b=-3°, D_S=7.5 kpc,
       2,000 d) assuming isolated-star efficiency transfers without crowding loss (upper-bound projection;
       empirical transfer tested in Phase 39).
    """
    radii = np.asarray(radii_km, dtype=float)
    ztf_df = cat_df[cat_df['population_group'] == 'primary_ztf_20cones'].sort_values('gaia_source_id').reset_index(drop=True)
    idx = np.linspace(0, len(ztf_df) - 1, min(150, len(ztf_df)), dtype=int)
    sub = ztf_df.iloc[idx]

    e_curr = np.zeros(len(radii), dtype=float)
    e_full55 = np.zeros(len(radii), dtype=float)
    for row in sub.itertuples(index=False):
        e1, _, _ = compute_star_exposure_profile(row, model, radii, eff_mode='empirical_anchored', distance_mode='edsd_median')
        e_curr += e1 / len(sub)

    nodes_x, weights_x = np.polynomial.legendre.leggauss(24)
    x_grid = 0.5 * (nodes_x + 1.0)
    wx = 0.5 * weights_x
    a_ref = 1.0e5
    a_scale = (radii / a_ref) ** (2.0 / 3.0)
    dt_55_yr = 2000.0 / P38.JULIAN_YEAR_DAYS
    grid_55 = _get_ueff_grid('ZTF', 'ZTF', 'late', baseline_days_override=2000.0)

    for row in sub.itertuples(index=False):
        ds_kpc = float(row.d_edsd_median_kpc)
        dl_kpc = x_grid * ds_kpc
        ds_pc = ds_kpc * 1000.0
        f_sp = P38.spatial_density_ratio(model, dl_kpc, float(row.gaia_l), float(row.gaia_b))
        re_ref_km = P38.ellis_einstein_radius_km(a_ref, dl_kpc, ds_kpc)
        re_ref_pc = re_ref_km / P38.PC_KM
        th_ref_mas = (re_ref_km / (dl_kpc * P38.KPC_KM)) * P38.RAD_TO_MAS
        drift = P38.mean_transverse_drift_km_s(
            model, dl_kpc, ds_kpc, float(row.gaia_l), float(row.gaia_b),
            float(row.gaia_ra), float(row.gaia_dec), float(row.gaia_pmra), float(row.gaia_pmdec),
        )
        sig = float(model.sigma_1d_km_s)
        v_grid = np.linspace(0.5, float(np.max(drift)) + 7.0 * sig, 24)
        dv = float(v_grid[1] - v_grid[0])
        pdf = P38.rice_pdf(v_grid[None, :], drift[:, None], sig)
        pdf /= np.maximum(np.sum(pdf, axis=1, keepdims=True) * dv, 1.0e-300)
        base_rate_ref = (wx[:, None] * dv) * 2.0 * f_sp[:, None] * re_ref_pc[:, None] * (v_grid[None, :] * P38.KM_S_TO_PC_YR) * pdf * ds_pc
        te_ref_d = re_ref_km[:, None] / (v_grid[None, :] * P38.DAY_S)
        th_all = a_scale[:, None, None] * th_ref_mas[None, :, None]
        te_all = a_scale[:, None, None] * te_ref_d[None, :, :]
        w_rate_all = a_scale[:, None, None] * base_rate_ref[None, :, :]
        ev = grid_55.evaluate(th_all, te_all)
        e_full55 += (dt_55_yr * np.sum(w_rate_all * ev['u_emp'], axis=(1, 2))) / len(sub)

    ds_bulge = 7.5
    dl_b = x_grid * ds_bulge
    f_b = P38.spatial_density_ratio(model, dl_b, 2.0, -3.0)
    re_b_km = P38.ellis_einstein_radius_km(a_ref, dl_b, ds_bulge)
    re_b_pc = re_b_km / P38.PC_KM
    th_b_mas = (re_b_km / (dl_b * P38.KPC_KM)) * P38.RAD_TO_MAS
    drift_b = P38.mean_transverse_drift_km_s(model, dl_b, ds_bulge, 2.0, -3.0)
    sig = float(model.sigma_1d_km_s)
    v_grid = np.linspace(0.5, float(np.max(drift_b)) + 7.0 * sig, 24)
    dv = float(v_grid[1] - v_grid[0])
    pdf_b = P38.rice_pdf(v_grid[None, :], drift_b[:, None], sig)
    pdf_b /= np.maximum(np.sum(pdf_b, axis=1, keepdims=True) * dv, 1.0e-300)
    base_rate_b = (wx[:, None] * dv) * 2.0 * f_b[:, None] * re_b_pc[:, None] * (v_grid[None, :] * P38.KM_S_TO_PC_YR) * pdf_b * (ds_bulge * 1000.0)
    te_b_d = re_b_km[:, None] / (v_grid[None, :] * P38.DAY_S)
    th_all = a_scale[:, None, None] * th_b_mas[None, :, None]
    te_all = a_scale[:, None, None] * te_b_d[None, :, :]
    w_rate_all = a_scale[:, None, None] * base_rate_b[None, :, :]
    ev_b = grid_55.evaluate(th_all, te_all)
    e_bulge = dt_55_yr * np.sum(w_rate_all * ev_b['u_emp'], axis=(1, 2))

    rows = []
    for i, a_km in enumerate(radii):
        for arch_name, e_star in (
            ('current_ztf_b14_1p23yr', e_curr[i]),
            ('full_dr4_b14_5p5yr', e_full55[i]),
            ('deep_bulge_5p5yr', e_bulge[i]),
        ):
            for n_stars in (3234, 10_000, 100_000, 1_000_000):
                e_tot = float(e_star * n_stars)
                n0_95 = POISSON_95_ZERO / e_tot if e_tot > 0 else math.inf
                rows.append({
                    'population_model': model.name,
                    'throat_radius_km': float(a_km),
                    'architecture': arch_name,
                    'n_stars': int(n_stars),
                    'exposure_per_star_pc3': float(e_star),
                    'total_exposure_pc3': e_tot,
                    'n0_95_pc3': n0_95,
                    'n0_95_over_n_star': n0_95 / LOCAL_STELLAR_DENSITY_PC3,
                    'p_zero_at_n0_1e_1': math.exp(-0.1 * e_tot),
                    'p_zero_at_n0_1e_2': math.exp(-0.01 * e_tot),
                    'p_zero_at_n0_1e_3': math.exp(-0.001 * e_tot),
                    'p_zero_at_n0_1e_4': math.exp(-0.0001 * e_tot),
                    'n_stars_for_n0_0p1_95cl': (POISSON_95_ZERO / (0.1 * e_star)) if e_star > 0 else math.inf,
                    'n_stars_for_n0_0p01_95cl': (POISSON_95_ZERO / (0.01 * e_star)) if e_star > 0 else math.inf,
                    'n_stars_for_n0_1e4_95cl': (POISSON_95_ZERO / (1.0e-4 * e_star)) if e_star > 0 else math.inf,
                })
    return pd.DataFrame(rows)


def run_phase38_analysis(
    data_dir: pathlib.Path,
    out_dir: pathlib.Path,
) -> dict:
    """Execute full Phase 38 exposure, model-conditional abundance sensitivity, and feasibility pipeline."""
    data_dir = pathlib.Path(data_dir)
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    cat_df = pd.read_csv(data_dir / 'searched_stars_3234.csv', dtype={'gaia_source_id': str})
    if len(cat_df) != C38.EXPECTED_TOTAL_STARS:
        raise RuntimeError(f'Expected {C38.EXPECTED_TOTAL_STARS} stars, got {len(cat_df)}')

    radii_km = np.asarray(P38.THROAT_GRID_KM, dtype=float)
    n_r = len(radii_km)

    cal_report = verify_efficiency_calibration()
    # Explicitly quantify untested u0 in (0.35, 1.15) gap share at the Phase 36 benchmark coordinates
    gap_diag = {}
    for label, th_b, te_b in (('a10000_km', 0.712653, 24.6786), ('a100000_km', 3.307842, 114.5477), ('a1000000_km', 15.353642, 531.6834)):
        d = u_eff_decomposed(np.array([th_b]), np.array([te_b]), survey='ZTF')
        ue = float(d['u_emp'][0])
        ut = float(d['u_tested_box'][0])
        ug = float(d['u_untested_gap'][0])
        uc = float(d['u_cons_tested'][0])
        gap_diag[label] = {
            'u_emp_0_2p0': round(ue, 5),
            'u_tested_union': round(ut, 5),
            'u_untested_gap_0p35_1p15': round(ug, 5),
            'tested_fraction_of_u_emp': round(ut / ue, 4) if ue > 0 else 0.0,
            'untested_gap_fraction_of_u_emp': round(ug / ue, 4) if ue > 0 else 0.0,
            'u_cons_tested_only': round(uc, 5),
        }
    cal_report['phase36_u0_gap_decomposition'] = gap_diag
    (out_dir / 'efficiency_calibration.json').write_text(json.dumps(cal_report, indent=2) + '\n')

    pop_masks = {
        'primary_same_20_cones': cat_df['population_group'].eq('primary_ztf_20cones').to_numpy(),
        'all_gaia_ztf': cat_df['survey'].eq('ZTF').to_numpy(),
        'all_surveys': np.ones(len(cat_df), dtype=bool),
        'asassn_only': cat_df['survey'].eq('ASAS-SN').to_numpy(),
    }
    pop_field_counts = {
        pname: cat_df.loc[mask, 'field'].value_counts().to_dict()
        for pname, mask in pop_masks.items()
    }

    print('[P38] Precomputing 7-node Gaia DR4 EDSD distance posteriors for 3,234 stars...', flush=True)
    star_rows = list(cat_df.itertuples(index=False))
    edsd_nodes = [_star_distance_nodes(r, distance_mode='edsd_posterior', n_nodes=7) for r in star_rows]

    eff_modes = ('empirical_anchored', 'conservative_tested_only', 'idealized_ceiling')
    limit_rows = []
    rho_rows = []
    star_contrib_rows = []

    for model_name, model in P38.POPULATION_MODELS.items():
        print(f'[P38] Computing 3,234-star exposure for population model: {model_name}', flush=True)
        e_mats = {m: np.zeros((len(star_rows), n_r), dtype=float) for m in eff_modes}
        et_mats = {m: np.zeros((len(star_rows), n_r), dtype=float) for m in eff_modes}
        eg_mats = {m: np.zeros((len(star_rows), n_r), dtype=float) for m in eff_modes}
        e185_mats = {m: np.zeros((len(star_rows), n_r), dtype=float) for m in eff_modes}
        tau_mat = np.zeros((len(star_rows), n_r), dtype=float)

        for i, (row, (dn, wn)) in enumerate(zip(star_rows, edsd_nodes)):
            res = compute_star_exposure_all_modes(
                row, model, radii_km, dn, wn, weight_ztf_windows=True, n_x=20, n_v=20,
            )
            tau_mat[i] = res['tau']
            for m in eff_modes:
                e_mats[m][i], et_mats[m][i], eg_mats[m][i], e185_mats[m][i] = res[m]

        idx_100k = int(np.argmin(np.abs(radii_km - 1.0e5)))
        idx_1M = int(np.argmin(np.abs(radii_km - 1.0e6)))
        d_med = cat_df['d_edsd_median_kpc'].to_numpy()
        bins = [(0.0, 1.0), (1.0, 2.0), (2.0, 3.5), (3.5, 6.0), (6.0, 100.0)]
        e_emp_mat = e_mats['empirical_anchored']
        tot_100k = float(np.sum(e_emp_mat[:, idx_100k]))
        tot_1M = float(np.sum(e_emp_mat[:, idx_1M]))
        for lo, hi in bins:
            m = (d_med >= lo) & (d_med < hi)
            star_contrib_rows.append({
                'population_model': model_name,
                'distance_bin_kpc': f'{lo:.1f}-{hi:.1f}' if hi < 50 else f'>={lo:.1f}',
                'n_stars': int(np.sum(m)),
                'star_fraction': float(np.mean(m)),
                'exposure_100k_pc3': float(np.sum(e_emp_mat[m, idx_100k])),
                'exposure_100k_fraction': float(np.sum(e_emp_mat[m, idx_100k]) / max(tot_100k, 1.0e-300)),
                'exposure_1M_pc3': float(np.sum(e_emp_mat[m, idx_1M])),
                'exposure_1M_fraction': float(np.sum(e_emp_mat[m, idx_1M]) / max(tot_1M, 1.0e-300)),
            })

        for eff_mode in eff_modes:
            e_mat = e_mats[eff_mode]
            et_mat = et_mats[eff_mode]
            eg_mat = eg_mats[eff_mode]
            e185_mat = e185_mats[eff_mode]
            for pname, mask in pop_masks.items():
                n_stars = int(np.sum(mask))
                e_sum = np.sum(e_mat[mask], axis=0)
                et_sum = np.sum(et_mat[mask], axis=0)
                eg_sum = np.sum(eg_mat[mask], axis=0)
                e185_sum = np.sum(e185_mat[mask], axis=0)
                tau_mean = np.mean(tau_mat[mask], axis=0)
                for r_idx, a_km in enumerate(radii_km):
                    et = float(e_sum[r_idx])
                    etst = float(et_sum[r_idx])
                    egap = float(eg_sum[r_idx])
                    e185 = float(e185_sum[r_idx])
                    tested_frac = (etst / et) if et > 0.0 else 0.0
                    gap_frac = (egap / et) if et > 0.0 else 0.0
                    n0_95 = (POISSON_95_ZERO / et) if et > 0.0 else math.inf
                    n0_95_1p85 = (POISSON_95_ZERO / e185) if e185 > 0.0 else math.inf
                    limit_rows.append({
                        'population_model': model_name,
                        'efficiency_mode': eff_mode,
                        'cohort': pname,
                        'n_stars': n_stars,
                        'throat_radius_km': float(a_km),
                        'mean_tau_per_n0_pc3': float(tau_mean[r_idx]),
                        'effective_exposure_pc3': et,
                        'effective_exposure_u1p85_pc3': e185,
                        'tested_box_exposure_pc3': etst,
                        'untested_u0_gap_exposure_pc3': egap,
                        'tested_box_fraction': float(tested_frac),
                        'untested_u0_gap_fraction': float(gap_frac),
                        'extrapolated_other_fraction': float(max(0.0, 1.0 - tested_frac - gap_frac)),
                        'n0_95_pc3': n0_95,
                        'n0_95_u1p85_pc3': n0_95_1p85,
                        'n0_95_over_n_star': n0_95 / LOCAL_STELLAR_DENSITY_PC3,
                        'expected_det_at_n0_0p1': 0.1 * et,
                        'expected_det_at_n0_1': 1.0 * et,
                        'expected_det_at_n0_10': 10.0 * et,
                        'p_zero_at_n0_0p1': math.exp(-0.1 * et),
                        'p_zero_at_n0_1': math.exp(-1.0 * et),
                        'p_zero_at_n0_10': math.exp(-10.0 * et),
                    })

                    if eff_mode == 'empirical_anchored' and pname in ('primary_same_20_cones', 'all_gaia_ztf') and any(
                        abs(math.log10(a_km / anc)) < 1.0e-6 for anc in (1.0e4, 1.0e5, 1.0e6)
                    ):
                        for rho in RHO_GRID:
                            deff, eff_scale = kish_design_effect(pop_field_counts[pname], rho)
                            e_rho = et * eff_scale
                            n0_rho = (POISSON_95_ZERO / e_rho) if e_rho > 0.0 else math.inf
                            rho_rows.append({
                                'population_model': model_name,
                                'cohort': pname,
                                'throat_radius_km': float(a_km),
                                'rho': rho,
                                'kish_deff': round(deff, 4),
                                'effective_exposure_pc3': e_rho,
                                'n0_95_pc3': n0_rho,
                            })

    limits_df = pd.DataFrame(limit_rows)
    limits_df.to_csv(out_dir / 'exposure_and_limits.csv', index=False, lineterminator='\n')
    pd.DataFrame(rho_rows).to_csv(out_dir / 'shared_field_limit_sensitivity.csv', index=False, lineterminator='\n')
    pd.DataFrame(star_contrib_rows).to_csv(out_dir / 'distance_bin_exposure_contrib.csv', index=False, lineterminator='\n')

    # 3. Distance-prior & window-weighting sensitivity check at anchor radii (10^4, 10^5, 10^6 km)
    print('[P38] Computing distance-prior and window-weighting sensitivity checks...', flush=True)
    anchor_radii = np.array([1.0e4, 1.0e5, 1.0e6], dtype=float)
    sens_rows = []
    for model_name in ('halo_isothermal', 'galactic_disk'):
        model = P38.POPULATION_MODELS[model_name]
        for label, dmode, w_win in (
            ('edsd_posterior_weighted', 'edsd_posterior', True),
            ('edsd_posterior_unweighted_450d', 'edsd_posterior', False),
            ('edsd_L0p75_weighted', 'edsd_L0p75', True),
            ('edsd_L2p50_weighted', 'edsd_L2p50', True),
            ('gaia_gspphot_weighted', 'gspphot', True),
            ('fixed_2kpc_benchmark', 'fixed_2kpc', True),
        ):
            e_sum = np.zeros(len(anchor_radii), dtype=float)
            for row in star_rows:
                e_i, _, _ = compute_star_exposure_profile(
                    row, model, anchor_radii,
                    eff_mode='empirical_anchored',
                    distance_mode=dmode,
                    weight_ztf_windows=w_win,
                    n_ds_nodes=7 if dmode.startswith('edsd_') else 1,
                )
                e_sum += e_i
            for idx_a, a_km in enumerate(anchor_radii):
                et = float(e_sum[idx_a])
                sens_rows.append({
                    'population_model': model_name,
                    'sensitivity_case': label,
                    'throat_radius_km': float(a_km),
                    'effective_exposure_pc3': et,
                    'n0_95_pc3': (POISSON_95_ZERO / et) if et > 0.0 else math.inf,
                })
    pd.DataFrame(sens_rows).to_csv(out_dir / 'distance_and_schedule_sensitivity.csv', index=False, lineterminator='\n')

    # 4. Expected detections matrix across benchmark wormhole densities n_0
    exp_rows = []
    sub_emp = limits_df[
        limits_df['efficiency_mode'].eq('empirical_anchored')
        & limits_df['cohort'].eq('all_surveys')
    ]
    for row in sub_emp.itertuples(index=False):
        if any(abs(math.log10(row.throat_radius_km / anc)) < 1.0e-6 for anc in (1.0e4, 1.0e5, 3.16227766e5, 1.0e6, 3.16227766e6)):
            for n0 in DENSITY_BENCHMARKS_PC3:
                lam = n0 * float(row.effective_exposure_pc3)
                exp_rows.append({
                    'population_model': row.population_model,
                    'throat_radius_km': float(row.throat_radius_km),
                    'n0_pc3': n0,
                    'expected_detections': lam,
                    'p_zero_detections': math.exp(-lam),
                    'p_at_least_one': 1.0 - math.exp(-lam),
                    'tested_box_fraction': float(row.tested_box_fraction),
                    'untested_u0_gap_fraction': float(row.untested_u0_gap_fraction),
                })
    pd.DataFrame(exp_rows).to_csv(out_dir / 'expected_detections_grid.csv', index=False, lineterminator='\n')

    # 5. Discovery feasibility scaling (10^4, 10^5, 10^6 stars across 3 survey architectures)
    print('[P38] Computing survey scaling feasibility (10^4 - 10^6 stars)...', flush=True)
    feas_radii = np.array([1.0e4, 3.16227766e4, 1.0e5, 3.16227766e5, 1.0e6, 3.16227766e6, 1.0e7], dtype=float)
    feas_frames = [
        compute_survey_architecture_exposure_per_star(feas_radii, P38.POPULATION_MODELS[m], cat_df)
        for m in ('halo_isothermal', 'galactic_disk')
    ]
    feas_df = pd.concat(feas_frames, ignore_index=True)
    feas_df.to_csv(out_dir / 'feasibility_scaling.csv', index=False, lineterminator='\n')

    # 6. Build compact headline summary JSON with consistent u_max=2.0 and u_max=1.85 ratios
    headline = {}
    for model_name in P38.POPULATION_MODELS:
        m_sub = limits_df[
            limits_df['population_model'].eq(model_name)
            & limits_df['efficiency_mode'].eq('empirical_anchored')
            & limits_df['cohort'].eq('all_surveys')
        ]
        c_sub = limits_df[
            limits_df['population_model'].eq(model_name)
            & limits_df['efficiency_mode'].eq('conservative_tested_only')
            & limits_df['cohort'].eq('all_surveys')
        ]
        i_sub = limits_df[
            limits_df['population_model'].eq(model_name)
            & limits_df['efficiency_mode'].eq('idealized_ceiling')
            & limits_df['cohort'].eq('all_surveys')
        ]
        best_row = m_sub.loc[m_sub['effective_exposure_pc3'].idxmax()]
        anchors = {}
        for anc in (1.0e4, 1.0e5, 1.0e6):
            idx_a = int((m_sub['throat_radius_km'] - anc).abs().argsort().iloc[0])
            r_anc = m_sub.iloc[idx_a]
            c_anc = c_sub.iloc[idx_a]
            i_anc = i_sub.iloc[idx_a]
            ratio_2p0 = float(r_anc['n0_95_pc3']) / float(i_anc['n0_95_pc3']) if float(i_anc['n0_95_pc3']) > 0 else math.inf
            ratio_1p85 = float(r_anc['n0_95_u1p85_pc3']) / float(i_anc['n0_95_u1p85_pc3']) if float(i_anc['n0_95_u1p85_pc3']) > 0 else math.inf
            anchors[f'a_{int(anc)}km'] = {
                'effective_exposure_pc3': float(r_anc['effective_exposure_pc3']),
                'tested_box_fraction': float(r_anc['tested_box_fraction']),
                'untested_u0_gap_fraction': float(r_anc['untested_u0_gap_fraction']),
                'n0_95_empirical_pc3': float(r_anc['n0_95_pc3']),
                'n0_95_conservative_tested_only_pc3': float(c_anc['n0_95_pc3']),
                'n0_95_idealized_ceiling_u2p0_pc3': float(i_anc['n0_95_pc3']),
                'n0_95_idealized_ceiling_u1p85_pc3': float(i_anc['n0_95_u1p85_pc3']),
                'empirical_over_ceiling_ratio_u2p0': round(ratio_2p0, 3),
                'empirical_over_ceiling_ratio_u1p85': round(ratio_1p85, 3),
            }
        headline[model_name] = {
            'peak_sensitivity_throat_km': float(best_row['throat_radius_km']),
            'peak_effective_exposure_pc3': float(best_row['effective_exposure_pc3']),
            'peak_tested_box_fraction': float(best_row['tested_box_fraction']),
            'peak_untested_u0_gap_fraction': float(best_row['untested_u0_gap_fraction']),
            'best_n0_95_empirical_pc3': float(best_row['n0_95_pc3']),
            'best_n0_95_over_n_star': float(best_row['n0_95_over_n_star']),
            'anchors': anchors,
        }

    summary = {
        'phase': 'Phase 38 (corrected) — Physical population modelling, effective exposure, and discovery feasibility',
        'n_stars_all_surveys': int(len(cat_df)),
        'n_stars_primary_20cones': int(pop_masks['primary_same_20_cones'].sum()),
        'n_stars_all_gaia_ztf': int(pop_masks['all_gaia_ztf'].sum()),
        'n_stars_asassn': int(pop_masks['asassn_only'].sum()),
        'real_sky_flags': 0,
        'detection_claim': False,
        'survey_ready': False,
        'integration_u0_max_shared': INTEGRATION_U0_MAX,
        'efficiency_calibration_max_abs_resid_p36': cal_report['phase36_max_abs_residual'],
        'efficiency_calibration_max_abs_resid_p37': cal_report['phase37_max_abs_residual'],
        'phase36_u0_gap_decomposition': gap_diag,
        'statistical_caveat': (
            'All n0_95 values are model-conditional Poisson sensitivity bounds (2.996 / E_eff) '
            'conditional on the assumed Galactic density/velocity model and interpolated efficiency '
            'surface; they are not formal frequentist abundance confidence intervals. '
            'The untested impact-parameter interval u0 in (0.35, 1.15) contributes ~45-55% of '
            'modeled ZTF efficiency and is explicitly separated from the directly tested u0 union '
            '[0.10, 0.35] U [1.15, 1.85]. Deep bulge projections assume isolated-star transfer '
            'pending Phase 39 empirical validation.'
        ),
        'headline_by_population_model': headline,
    }
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('[P38] Analysis complete.', flush=True)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description='Run Phase 38 exposure, abundance limits, and feasibility pipeline.')
    parser.add_argument('--data-dir', type=pathlib.Path, default=ROOT / '03_validation/phase38/data')
    parser.add_argument('--out-dir', type=pathlib.Path, default=ROOT / '03_validation/phase38/results')
    args = parser.parse_args()
    summary = run_phase38_analysis(args.data_dir, args.out_dir)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    main()
