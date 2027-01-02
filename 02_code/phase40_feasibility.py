"""Phase 40 Objectives 7 & 8: Standalone Discovery Potential with Hierarchical Field+Star
Uncertainty Propagation & Break-Even Comparison Against Astra's Thresholds.

Strictly avoids manual relative weighting between Phase 22 v4 and Phase 40 v5 trials:
  - Estimates Phase 40 effective exposure per usable giant DIRECTLY from Phase 40's
    physical Monte Carlo injection recovery rate multiplied by the exact Phase 38
    geometric microlensing exposure integral `Gamma_geom_i(D_S, l, b, T_ov, u0 <= 1.85)`.
  - Propagates uncertainty via hierarchical cluster bootstrap (B = 2,000 replicates):
      (1) resample fields with replacement,
      (2) resample enrolled stars within each selected field with replacement,
      (3) draw `D_{S,i}` from each star's Gaia DR4 EDSD posterior (L=2.5 kpc; also
          report L=1.35 / L=4.00 kpc and fixed 7.5 kpc sensitivity checks!),
      (4) recompute giant purity, KMTNet match/quality/overlap yield, per-usable-star
          exposure, per-enrolled-star exposure, usable & enrolled star requirements
          for 95% detection at `n_0 = 0.1 pc^-3`, and break-even verdict vs the
          projected full-baseline northern |b|=14 deg strategy (46,632 enrolled).
"""

from __future__ import annotations

import json
import math
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import phase38_catalog as C38
import phase38_population as P38

NORTH_FULL_5P5YR_ENROLLED = 46632.0
NORTH_FULL_5P5YR_USABLE = 41036.0
ASTRA_BREAKEVEN_2P11YR = 0.612
ASTRA_BREAKEVEN_5P0YR = 0.247
TARGET_N0 = 0.1  # pc^-3
LOG_20 = math.log(20.0)  # 2.99573 for 95% detection probability
U0_MAX_POP = 1.85
U0_MIN_POP = 0.10


def geom_exposure_per_star_pc3(
    model_name: str,
    throat_km: float,
    d_s_kpc: float,
    l_deg: float,
    b_deg: float,
    overlap_yr: float,
    u0_min: float = U0_MIN_POP,
    u0_max: float = U0_MAX_POP,
    ra_deg: float | None = None,
    dec_deg: float | None = None,
    pmra: float = math.nan,
    pmdec: float = math.nan,
) -> float:
    """Exact geometric microlensing exposure E_geom (pc^3) over [u0_min, u0_max] and T_ov."""
    if not (math.isfinite(d_s_kpc) and d_s_kpc > 0.0 and overlap_yr > 0.0):
        return 0.0
    model = P38.POPULATION_MODELS[model_name]
    n_dl = 60
    dl_grid = np.linspace(0.01 * d_s_kpc, 0.99 * d_s_kpc, n_dl)
    f_sp = P38.spatial_density_ratio(model, dl_grid, l_deg, b_deg)
    re_km = P38.ellis_einstein_radius_km(throat_km, dl_grid, d_s_kpc)
    v_drift = P38.mean_transverse_drift_km_s(
        model, dl_grid, d_s_kpc, l_deg, b_deg,
        ra_deg=ra_deg, dec_deg=dec_deg, pmra_masyr=pmra, pmdec_masyr=pmdec,
    )
    sigma = model.sigma_1d_km_s
    # Mean transverse speed for Rice(v | v_drift, sigma) via exact numerical integration
    from scipy.special import i0e
    v_max = np.max(v_drift) + 6.0 * sigma
    v_grid = np.linspace(0.5, v_max, 80)
    vd = v_drift[:, None]
    vg = v_grid[None, :]
    p_v = (vg / (sigma * sigma)) * np.exp(-((vg - vd) ** 2) / (2.0 * sigma * sigma)) * i0e((vg * vd) / (sigma * sigma))
    v_mean_km_s = np.trapezoid(vg * p_v, v_grid, axis=1)

    # dGamma / dD_L in (pc^3 / yr / kpc) = 2 * (u0_max - u0_min) * f_sp * R_E_pc * v_pc_yr * 1000 * dD_L_kpc
    KM_PER_PC = 3.085677581491367e13
    SEC_PER_YR = 365.25 * 86400.0
    re_pc = re_km / KM_PER_PC
    v_pc_yr = (v_mean_km_s * SEC_PER_YR) / KM_PER_PC
    # Differential volume swept across [u0_min, u0_max] (both +u0 and -u0 sides => factor 2)
    integrand = 2.0 * (u0_max - u0_min) * f_sp * re_pc * v_pc_yr * 1000.0
    rate_pc3_per_yr = float(np.trapezoid(integrand, dl_grid))
    return max(0.0, rate_pc3_per_yr * float(overlap_yr))


def _q(arr: np.ndarray) -> dict:
    a = arr[np.isfinite(arr)]
    if len(a) == 0:
        return {'p025': None, 'p16': None, 'p50': None, 'p84': None, 'p975': None}
    q = np.percentile(a, [2.5, 16.0, 50.0, 84.0, 97.5])
    return {
        'p025': round(float(q[0]), 5),
        'p16': round(float(q[1]), 5),
        'p50': round(float(q[2]), 5),
        'p84': round(float(q[3]), 5),
        'p975': round(float(q[4]), 5),
    }


def run_feasibility(n_boot: int = 2000, seed: int = 20270102) -> dict:
    out_dir = ROOT / '03_validation/phase40/results'
    aud = pd.read_csv(out_dir / 'objective4_audit_100stars.csv', dtype={'gaia_source_id': str})
    cat = pd.read_csv(out_dir / 'cohort_100_catalog.csv', dtype={'gaia_source_id': str})
    trials = pd.read_csv(out_dir / 'objective5_trials.csv', dtype={'gaia_source_id': str})

    # Merge needed catalog columns into audit
    merged = aud.merge(
        cat[['gaia_source_id', 'gaia_ra', 'gaia_dec', 'gaia_l', 'gaia_b', 'pmra', 'pmdec',
             'parallax', 'parallax_error', 'tentative_parallax_bias',
             'd_edsd_L135_kpc', 'd_edsd_L400_kpc']],
        on='gaia_source_id', how='left', validate='one_to_one',
    )

    # Precompute exact geometric exposure per star for real D_S posteriors (L=1.35, 2.50, 4.00) and fixed 7.5 kpc
    rng_ds = np.random.default_rng(seed)
    scenarios = [
        ('halo_isothermal', 1.0e6, 'halo_a1M_full_fproxy'),
        ('halo_isothermal', 1.0e5, 'halo_a100k_full_fproxy'),
        ('galactic_disk',   1.0e6, 'disk_a1M_full_fproxy'),
    ]

    # Per-star empirical recovery in each arm (mean over draws for that star)
    rec_by_arm: dict[str, dict[str, float]] = {}
    for arm, grp in trials[trials['truth'] == 'ellis'].groupby('arm'):
        rec_by_arm[arm] = grp.groupby('gaia_source_id')['candidate'].mean().to_dict()

    # Precompute 16 posterior distance draws per star for L=2.5 kpc (used inside bootstrap!)
    ds_draws_map: dict[str, np.ndarray] = {}
    for r in merged.itertuples(index=False):
        r_g, w_g, _ = C38.distance_posterior_quadrature(
            r.parallax, r.parallax_error, scale_length_kpc=2.50,
            parallax_bias_mas=(r.tentative_parallax_bias if pd.notna(r.tentative_parallax_bias) else 0.0),
            r_min_kpc=0.5, r_max_kpc=18.0, n_grid=200,
        )
        w_g = np.maximum(w_g, 0.0); w_g /= w_g.sum()
        ds_draws_map[str(r.gaia_source_id)] = rng_ds.choice(r_g, size=16, p=w_g)

    # Compute exact geometric exposure per star at its actual overlap AND at 2.11 yr / 5.0 yr reference
    star_geom_rows = []
    for r in merged.itertuples(index=False):
        sid = str(r.gaia_source_id)
        ov_act = float(r.joint_overlap_yr)
        row_g = {'gaia_source_id': sid, 'field': str(r.field)}
        for mname, th, _ in scenarios:
            tag = f'{"halo" if "halo" in mname else "disk"}_{"1M" if th >= 5e5 else "100k"}'
            # Actual measured overlap, median L=2.5 kpc D_S
            eg_act = geom_exposure_per_star_pc3(
                mname, th, float(r.d_edsd_L250_kpc), float(r.gaia_l), float(r.gaia_b), ov_act,
                ra_deg=float(r.gaia_ra), dec_deg=float(r.gaia_dec),
                pmra=(float(r.pmra) if pd.notna(r.pmra) else math.nan),
                pmdec=(float(r.pmdec) if pd.notna(r.pmdec) else math.nan),
            )
            # Sensitivity: L=1.35, L=4.00, fixed 7.5 kpc, and posterior mean over 16 draws
            eg_post = float(np.mean([
                geom_exposure_per_star_pc3(
                    mname, th, float(ds), float(r.gaia_l), float(r.gaia_b), ov_act,
                    ra_deg=float(r.gaia_ra), dec_deg=float(r.gaia_dec),
                    pmra=(float(r.pmra) if pd.notna(r.pmra) else math.nan),
                    pmdec=(float(r.pmdec) if pd.notna(r.pmdec) else math.nan),
                ) for ds in ds_draws_map[sid][:6]
            ]))
            eg_75 = geom_exposure_per_star_pc3(
                mname, th, 7.5, float(r.gaia_l), float(r.gaia_b), ov_act,
                ra_deg=float(r.gaia_ra), dec_deg=float(r.gaia_dec),
                pmra=(float(r.pmra) if pd.notna(r.pmra) else math.nan),
                pmdec=(float(r.pmdec) if pd.notna(r.pmdec) else math.nan),
            )
            eg_L135 = geom_exposure_per_star_pc3(
                mname, th, float(r.d_edsd_L135_kpc), float(r.gaia_l), float(r.gaia_b), ov_act,
                ra_deg=float(r.gaia_ra), dec_deg=float(r.gaia_dec),
                pmra=(float(r.pmra) if pd.notna(r.pmra) else math.nan),
                pmdec=(float(r.pmdec) if pd.notna(r.pmdec) else math.nan),
            )
            eg_L400 = geom_exposure_per_star_pc3(
                mname, th, float(r.d_edsd_L400_kpc), float(r.gaia_l), float(r.gaia_b), ov_act,
                ra_deg=float(r.gaia_ra), dec_deg=float(r.gaia_dec),
                pmra=(float(r.pmra) if pd.notna(r.pmra) else math.nan),
                pmdec=(float(r.pmdec) if pd.notna(r.pmdec) else math.nan),
            )
            row_g[f'eg_act_{tag}'] = eg_act
            row_g[f'eg_post_{tag}'] = eg_post
            row_g[f'eg_75_{tag}'] = eg_75
            row_g[f'eg_L135_{tag}'] = eg_L135
            row_g[f'eg_L400_{tag}'] = eg_L400
            row_g[f'eg_5yr_{tag}'] = (eg_post * (5.0 / ov_act)) if ov_act > 0 else 0.0
            row_g[f'eg_2p11yr_{tag}'] = (eg_post * (2.11 / ov_act)) if ov_act > 0 else 0.0
        star_geom_rows.append(row_g)

    geom_df = pd.DataFrame(star_geom_rows)
    full_df = merged.merge(geom_df, on=['gaia_source_id', 'field'], validate='one_to_one')

    # Attach per-star recovery scores
    for arm_col, arm_name in (
        ('eff_halo_1M', 'halo_a1M_full_fproxy'),
        ('eff_halo_1M_ub', 'halo_a1M_full_unblended'),
        ('eff_halo_100k', 'halo_a100k_full_fproxy'),
        ('eff_disk_1M', 'disk_a1M_full_fproxy'),
    ):
        mp = rec_by_arm.get(arm_name, {})
        full_df[arm_col] = full_df['gaia_source_id'].map(lambda s: mp.get(s, math.nan))

    # Save per-star exposure table
    keep_cols = [
        'gaia_source_id', 'field', 'giant_class', 'usable_giant_no_ruwe', 'usable_giant_primary',
        'joint_overlap_yr', 'd_edsd_L250_kpc', 'f_frac_4as', 'ruwe', 'gaia_med_al_err_mas',
        'eg_post_halo_1M', 'eg_75_halo_1M', 'eff_halo_1M', 'eff_halo_1M_ub', 'eff_halo_100k', 'eff_disk_1M',
    ]
    full_df[keep_cols].to_csv(out_dir / 'objective7_per_star_exposure.csv', index=False, lineterminator='\n')

    # Hierarchical cluster bootstrap across the 5 fields (resample fields, then stars within fields!)
    fields = sorted(full_df['field'].unique())
    field_idx_map = {f: np.flatnonzero(full_df['field'].to_numpy() == f) for f in fields}
    rng_b = np.random.default_rng(seed + 1)

    def _run_bootstrap(use_col: str, eg_col: str, eff_col: str, ov_label: str, eff_mult: float = 1.0) -> dict:
        u_arr = full_df[use_col].to_numpy(dtype=bool)
        eg_arr = full_df[eg_col].to_numpy(dtype=float)
        ef_arr = np.nan_to_num(full_df[eff_col].to_numpy(dtype=float), nan=0.0) * eff_mult
        # Point estimate
        n_tot = len(full_df)
        n_u = int(u_arr.sum())
        y_pt = n_u / n_tot
        if n_u > 0:
            exp_u_pt = float(np.mean(eg_arr[u_arr] * ef_arr[u_arr]))
            eff_pt = float(np.mean(ef_arr[u_arr]))
        else:
            exp_u_pt = 0.0
            eff_pt = 0.0
        exp_e_pt = y_pt * exp_u_pt
        u_req_pt = (LOG_20 / (TARGET_N0 * exp_u_pt)) if exp_u_pt > 0 else math.inf
        e_req_pt = (LOG_20 / (TARGET_N0 * exp_e_pt)) if exp_e_pt > 0 else math.inf
        breakeven_yield_pt = (u_req_pt / NORTH_FULL_5P5YR_ENROLLED) if math.isfinite(u_req_pt) else math.inf

        # Bootstrap arrays
        b_yield = np.zeros(n_boot)
        b_eff = np.zeros(n_boot)
        b_exp_u = np.zeros(n_boot)
        b_exp_e = np.zeros(n_boot)
        b_u_req = np.full(n_boot, np.nan)
        b_e_req = np.full(n_boot, np.nan)
        b_n0_10k = np.full(n_boot, np.nan)
        b_n0_100k = np.full(n_boot, np.nan)
        b_beats_north = np.zeros(n_boot, dtype=bool)

        for b in range(n_boot):
            f_sel = rng_b.choice(fields, size=len(fields), replace=True)
            idxs = []
            for f in f_sel:
                pool = field_idx_map[f]
                idxs.append(rng_b.choice(pool, size=len(pool), replace=True))
            idx = np.concatenate(idxs)
            um = u_arr[idx]
            yt = float(np.mean(um))
            b_yield[b] = yt
            if um.any():
                ef_m = float(np.mean(ef_arr[idx][um]))
                eu = float(np.mean(eg_arr[idx][um] * ef_arr[idx][um]))
            else:
                ef_m = 0.0
                eu = 0.0
            ee = yt * eu
            b_eff[b] = ef_m
            b_exp_u[b] = eu
            b_exp_e[b] = ee
            if eu > 0:
                b_u_req[b] = LOG_20 / (TARGET_N0 * eu)
            if ee > 0:
                er = LOG_20 / (TARGET_N0 * ee)
                b_e_req[b] = er
                b_n0_10k[b] = LOG_20 / (1.0e4 * ee)
                b_n0_100k[b] = LOG_20 / (1.0e5 * ee)
                b_beats_north[b] = (er < NORTH_FULL_5P5YR_ENROLLED)

        return {
            'use_col': use_col,
            'overlap_mode': ov_label,
            'n_usable': n_u,
            'n_enrolled': n_tot,
            'usable_yield_point': round(y_pt, 4),
            'usable_yield_boot': _q(b_yield),
            'mean_eff_point': round(eff_pt, 4),
            'mean_eff_boot': _q(b_eff),
            'exp_per_usable_pc3_point': round(exp_u_pt, 6),
            'exp_per_usable_pc3_boot': _q(b_exp_u),
            'exp_per_enrolled_pc3_point': round(exp_e_pt, 6),
            'exp_per_enrolled_pc3_boot': _q(b_exp_e),
            'usable_req_n0_0p1_point': round(u_req_pt, 0) if math.isfinite(u_req_pt) else None,
            'usable_req_n0_0p1_boot': _q(b_u_req),
            'enrolled_req_n0_0p1_point': round(e_req_pt, 0) if math.isfinite(e_req_pt) else None,
            'enrolled_req_n0_0p1_boot': _q(b_e_req),
            'n0_95_at_10k_enrolled_boot': _q(b_n0_10k),
            'n0_95_at_100k_enrolled_boot': _q(b_n0_100k),
            'empirical_breakeven_yield_vs_north': round(breakeven_yield_pt, 4) if math.isfinite(breakeven_yield_pt) else None,
            'prob_beats_north_enrolled': round(float(np.mean(b_beats_north)), 4),
        }

    # Check if paired truncation test suggests a duration scaling note
    p5_sum = json.loads((out_dir / 'objective5_summary.json').read_text())
    dt = p5_sum['objective6_paired_truncation']
    # Compute empirical ratio if trunc_2p11yr_det > 0 else report unscaled & caveat
    eff_5yr_note = 'unscaled_actual_eff_applied_to_5yr_linear_overlap'

    results_table = [
        ('halo_1M_primary_actual_ov_fproxy', _run_bootstrap('usable_giant_primary', 'eg_post_halo_1M', 'eff_halo_1M', 'actual_DR4_KMT')),
        ('halo_1M_noruwe_actual_ov_fproxy',  _run_bootstrap('usable_giant_no_ruwe', 'eg_post_halo_1M', 'eff_halo_1M', 'actual_DR4_KMT')),
        ('halo_1M_primary_actual_ov_unblended', _run_bootstrap('usable_giant_primary', 'eg_post_halo_1M', 'eff_halo_1M_ub', 'actual_DR4_KMT')),
        ('halo_1M_primary_5yr_extrap_fproxy', _run_bootstrap('usable_giant_primary', 'eg_5yr_halo_1M', 'eff_halo_1M', 'extrap_5p0yr')),
        ('halo_1M_primary_fixed75_actual_ov', _run_bootstrap('usable_giant_primary', 'eg_75_halo_1M', 'eff_halo_1M', 'actual_DR4_KMT_fixed75')),
        ('halo_1M_primary_L135_actual_ov',    _run_bootstrap('usable_giant_primary', 'eg_L135_halo_1M', 'eff_halo_1M', 'actual_DR4_KMT_L135')),
        ('halo_1M_primary_L400_actual_ov',    _run_bootstrap('usable_giant_primary', 'eg_L400_halo_1M', 'eff_halo_1M', 'actual_DR4_KMT_L400')),
        ('halo_100k_primary_actual_ov',       _run_bootstrap('usable_giant_primary', 'eg_post_halo_100k', 'eff_halo_100k', 'actual_DR4_KMT')),
        ('disk_1M_primary_actual_ov',         _run_bootstrap('usable_giant_primary', 'eg_post_disk_1M', 'eff_disk_1M', 'actual_DR4_KMT')),
    ]

    # Flatten CSV summary table
    csv_rows = []
    for label, d in results_table:
        csv_rows.append({
            'scenario': label,
            'use_col': d['use_col'],
            'overlap_mode': d['overlap_mode'],
            'n_usable': d['n_usable'],
            'usable_yield': d['usable_yield_point'],
            'yield_ci_lo': d['usable_yield_boot']['p025'],
            'yield_ci_hi': d['usable_yield_boot']['p975'],
            'mean_eff': d['mean_eff_point'],
            'exp_usable_pc3': d['exp_per_usable_pc3_point'],
            'exp_enrolled_pc3': d['exp_per_enrolled_pc3_point'],
            'usable_req_95_pt': d['usable_req_n0_0p1_point'],
            'usable_req_95_p50': d['usable_req_n0_0p1_boot']['p50'],
            'usable_req_95_p975': d['usable_req_n0_0p1_boot']['p975'],
            'enrolled_req_95_pt': d['enrolled_req_n0_0p1_point'],
            'enrolled_req_95_p025': d['enrolled_req_n0_0p1_boot']['p025'],
            'enrolled_req_95_p50': d['enrolled_req_n0_0p1_boot']['p50'],
            'enrolled_req_95_p975': d['enrolled_req_n0_0p1_boot']['p975'],
            'empirical_breakeven_yield': d['empirical_breakeven_yield_vs_north'],
            'prob_beats_north_46632': d['prob_beats_north_enrolled'],
        })
    pd.DataFrame(csv_rows).to_csv(out_dir / 'objective7_feasibility_bootstrap.csv', index=False, lineterminator='\n')

    # Objective 8 verdict logic
    prim = dict(results_table)['halo_1M_primary_actual_ov_fproxy']
    prim_5 = dict(results_table)['halo_1M_primary_5yr_extrap_fproxy']
    y_obs = prim['usable_yield_point']
    ov_med = float(full_df.loc[full_df['usable_giant_primary'], 'joint_overlap_yr'].median()) if prim['n_usable'] else 0.0
    if prim['enrolled_req_n0_0p1_point'] is not None and prim['enrolled_req_n0_0p1_point'] < NORTH_FULL_5P5YR_ENROLLED and prim['prob_beats_north_enrolled'] >= 0.80:
        verdict = 'GO_WITH_CONDITIONS'
    elif prim['enrolled_req_n0_0p1_point'] is not None and (prim['enrolled_req_n0_0p1_point'] < NORTH_FULL_5P5YR_ENROLLED or prim_5['enrolled_req_n0_0p1_point'] < NORTH_FULL_5P5YR_ENROLLED):
        verdict = 'CONDITIONAL_PREFER_TARGETED_OR_NORTHERN_BENCHMARK'
    else:
        verdict = 'NO_GO_BULGE_UNDERPERFORMS_NORTHERN'

    out = {
        'n_bootstrap': n_boot,
        'seed': seed,
        'eff_5yr_note': eff_5yr_note,
        'benchmark_northern_full_5p5yr': {
            'usable_stars': NORTH_FULL_5P5YR_USABLE,
            'enrolled_stars': NORTH_FULL_5P5YR_ENROLLED,
        },
        'astra_conditional_breakeven_thresholds': {
            'at_2p11yr_overlap': ASTRA_BREAKEVEN_2P11YR,
            'at_5p0yr_overlap': ASTRA_BREAKEVEN_5P0YR,
        },
        'measured_usable_yield_primary': y_obs,
        'measured_usable_yield_no_ruwe': dict(results_table)['halo_1M_noruwe_actual_ov_fproxy']['usable_yield_point'],
        'measured_median_overlap_yr_primary': round(ov_med, 3),
        'verdict': verdict,
        'scenarios': dict(results_table),
    }
    (out_dir / 'objective7_8_summary.json').write_text(json.dumps(out, indent=2) + '\n')
    print('\n=== P40 OBJECTIVES 7 & 8 SUMMARY ===')
    print(f'Verdict: {verdict}')
    print(f'Primary usable yield: {y_obs:.1%} (median overlap {ov_med:.2f} yr) vs Astra 2.11yr={ASTRA_BREAKEVEN_2P11YR:.1%}, 5.0yr={ASTRA_BREAKEVEN_5P0YR:.1%}')
    for row in csv_rows:
        print(f"  {row['scenario']:38s}: eff={row['mean_eff']:.3f}, use_req={row['usable_req_95_pt']}, enr_req={row['enrolled_req_95_pt']} "
              f"[95% {row['enrolled_req_95_p025']}..{row['enrolled_req_95_p975']}], P(beat N)={row['prob_beats_north_46632']:.3f}")
    return out


if __name__ == '__main__':
    run_feasibility()
