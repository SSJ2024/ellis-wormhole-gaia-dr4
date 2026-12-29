"""Phase 20 Detector v2: calibrated-noise matched-filter joint Ellis wormhole detector.

Directly addresses the dominant root causes proven in the Phase 20 Task 1 audit
of the 56 blind `sensitivity_benchmark` misses and all 808 blind Ellis trials:
  1. Calibrated per-source Gaia noise model (`agis_source_excess_noise` + robust
     baseline MAD scaling capped at `k_g_max` / `k_al_max`), applied uniformly to
     ALL models (null, point, ellis, trend, and all 7 competitors) so `dchi2`
     likelihood ratios remain statistically calibrated and `red_chi2_cal <= 2.5`
     measures genuine waveform fit quality rather than discarded excess noise.
  2. Localized in-event residual check (`red_chi2_in_event_cal <= abs_red_chi2_in_max`
     for `|t - t0| <= 2 tE`), ensuring binaries/eclipses/spots with excess residuals
     during the event are still rejected even if baseline noise is scaled.
  3. Exact linear baseline-subtracted matched-filter 11x7 template bank with
     diverse joint / photometry-only / AL-only seeding (fixing the 108/744
     Phase 19 optimizer misses across wider `tE x |u0| x thetaE` regimes).
  4. Joint photometric detection (`dchi2_phot_null >= 50`, `dchi2_ground_null >= 16`,
     `dchi2_G_null >= 9`) and configurable AL confirmation (`dchi2_AL_null_min`)
     plus joint ground+Gaia wing coverage (validated strictly on DEV before lock).
  5. Survey-level cross-survey non-contradiction (`ground`, `Gaia_G`, `Gaia_AL`)
     rather than brittle per-KMTNet-substream conjunction, preventing a single
     KMTNet-trend fluctuation from vetoing a strong joint detection.
  6. Preserves ALL anti-confound safeguards from Phase 19: symmetric equal-freedom
     `ellis_trend vs point_trend`, anti-drift `BIC(point_trend) - BIC(ellis) >= 10`,
     single-night ground deletion robustness, all 7 full-sample competitors,
     zero-leakage 5-fold bimodal conditional Gaia AL CV, and LOVO refit.
  7. Explicitly records raw uncapped `red_chi2_raw_*` alongside calibrated
     `red_chi2_cal_*`, asserts finiteness (no silent 1e6 cap), and computes
     exact one-sided `chi2_1` survival p-values for FWER/FDR reporting.
"""
from copy import copy
import math
from pathlib import Path
import time
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import chi2 as chi2_dist

import phase16_identifiability as P16
import phase19_detector as D19
import phase20_models as M20

DEFAULT_CONFIG_V2 = dict(
    # Noise calibration (model-agnostic, applied identically to all models)
    use_agis_excess=True,
    use_gaia_g_mad=True,
    use_gaia_al_mad=False,
    k_g_max=6.0,
    k_al_max=6.0,
    # Gate 1+2: Joint photometric detection (ground + Gaia G)
    delta_chi2_phot_null_min=50.0,
    delta_chi2_ground_null_min=16.0,
    peak_ratio_ground_min=1.010,
    delta_chi2_G_null_min=9.0,
    peak_ratio_G_min=1.005,
    # Gate 3: Gaia AL astrometric wobble confirmation
    delta_chi2_AL_null_min=9.0,
    thetaE_min_mas=0.3,
    # Gate 4: FWER-controlled Ellis vs Point significance
    fwer_alpha=0.01,
    fwer_floor=25.0,
    # Gate 5: Calibrated global (90%-trimmed robust against 1-2 outlier transits) + in-event GoF
    use_trimmed_gof=True,
    gof_trim_frac=0.10,
    abs_red_chi2_ground_max=2.5,
    abs_red_chi2_G_max=2.5,
    abs_red_chi2_AL_max=2.5,
    in_event_red_chi2_max=2.5,
    in_event_min_n_ground=5,
    in_event_min_n_gaia=3,
    in_event_u_tE_mult=2.0,
    # Gate 6: Wing coverage (`joint_all` = ground+Gaia G; or strong single-wing ground)
    wing_mode='joint_all',
    wing_core_u_max=1.2,
    wing_lo_u=1.2,
    wing_hi_u=3.5,
    # Gate 7: Symmetric trend + survey-level non-contradiction + night deletion
    comp_bic_min=10.0,
    dchi2_pt_trend_raw_min=0.0,
    require_equal_freedom_trend=True,
    require_trend_bic_vs_const_ellis=True,
    noncontra_scope='survey',
    channel_noncontra_min=-4.0,
    ground_single_night_del_min=0.0,
    # Gate 8: Zero-leakage 5-fold bimodal conditional AL CV + LOVO
    cv_folds=5,
    cv_eps=1e-9,
    cv_mode='bimodal',
    lovo_al_null_min=6.25,
    lovo_joint_point_min=15.0,
    # Optimizer / matched-filter template bank
    n_grid_seeds=6,
    max_nfev=130,
    use_cross_seeding=True,
)


def compute_fwer_threshold(n_search, alpha=0.01, floor=25.0):
    n = max(int(n_search), 1)
    return float(max(float(floor), 2.0 * math.log(n / float(alpha))))


def dchi2_to_pvalue_onesided(dchi2):
    """Conservative 1-sided chi2_1 survival p-value for positive dchi2 (0.5 at 0; 1.0 if <= 0)."""
    d = float(dchi2)
    if not np.isfinite(d):
        return 1.0
    if d <= 0.0:
        return 1.0
    return float(0.5 * chi2_dist.sf(d, df=1))


def _per_point_chi2_ground(jd, info, model_name):
    pr = M20.predict_model_arrays(jd, info, model_name)
    parts_n, parts_c = [], []
    for s in jd.streams:
        if not s.is_ground:
            continue
        r2 = ((s.f - pr['pred_flux'][s.name]) / s.sf) ** 2
        parts_n.append(s.nights)
        parts_c.append(r2)
    return np.concatenate(parts_n), np.concatenate(parts_c), pr


def _wing_and_peak_stats_v2(jd, ellis_info, cfg):
    pr = M20.predict_model_arrays(jd, ellis_info, 'ellis')
    core_g = left_g = right_g = 0
    core_a = left_a = right_a = 0
    peak_ground = 1.0
    t0 = float(ellis_info['t0'])
    cmax = float(cfg['wing_core_u_max'])
    lo_u = float(cfg['wing_lo_u'])
    hi_u = float(cfg['wing_hi_u'])
    for s in jd.streams:
        u = pr['u_streams'][s.name]
        rat = pr['ratios'][s.name]
        cn = int(np.sum(u < cmax))
        ln = int(np.sum((s.t < t0) & (u >= lo_u) & (u <= hi_u)))
        rn = int(np.sum((s.t > t0) & (u >= lo_u) & (u <= hi_u)))
        core_a += cn
        left_a += ln
        right_a += rn
        if s.is_ground:
            core_g += cn
            left_g += ln
            right_g += rn
            peak_ground = max(peak_ground, float(np.max(rat)))
    peak_g = float(np.max(pr['ratios'][jd.gaia_stream.name]))
    wing_ground_ok = bool(core_g >= 1 and left_g >= 1 and right_g >= 1)
    wing_joint_ok = bool(core_a >= 1 and left_a >= 1 and right_a >= 1)
    wing_mode = str(cfg.get('wing_mode', 'joint_all'))
    if wing_mode == 'ground_only':
        wing_ok = wing_ground_ok
    elif wing_mode == 'joint_all':
        wing_ok = wing_joint_ok
    elif wing_mode == 'joint_or_strong_one_wing':
        wing_ok = wing_joint_ok or (core_g >= 2 and max(left_g, right_g) >= 3)
    else:
        raise ValueError(f'unknown wing_mode: {wing_mode}')
    return dict(
        core_n=core_g, left_wing_n=left_g, right_wing_n=right_g,
        core_n_all=core_a, left_wing_n_all=left_a, right_wing_n_all=right_a,
        peak_ratio_ground=peak_ground, peak_ratio_G=peak_g,
        wing_ground_ok=wing_ground_ok, wing_joint_ok=wing_joint_ok, wing_ok=wing_ok,
    )


def _trimmed_mean_r2(r2, trim_frac=0.10):
    arr = np.asarray(r2, dtype=float)
    n = len(arr)
    if n == 0:
        return float('nan')
    n_drop = int(math.floor(float(trim_frac) * n))
    if n_drop <= 0 or n - n_drop < 3:
        return float(np.mean(arr))
    return float(np.mean(np.sort(arr)[: n - n_drop]))


def _in_event_red_chi2(jd, ellis_info, pr, cfg):
    """Compute calibrated global trimmed & localized in-event reduced chi2."""
    t0 = float(ellis_info['t0'])
    tE = float(ellis_info['tE'])
    win = float(cfg['in_event_u_tE_mult']) * max(tE, 1.0)
    use_trim = bool(cfg.get('use_trimmed_gof', True))
    tf = float(cfg.get('gof_trim_frac', 0.10))
    fn_r2 = (lambda x: _trimmed_mean_r2(x, tf)) if use_trim else (lambda x: float(np.mean(x)))

    gr_all_full = []
    gr_r2 = []
    for s in jd.streams:
        if not s.is_ground:
            continue
        r2s = ((s.f - pr['pred_flux'][s.name]) / s.sf) ** 2
        gr_all_full.append(r2s)
        m = np.abs(s.t - t0) <= win
        if m.any():
            gr_r2.append(r2s[m])
    gr_full = np.concatenate(gr_all_full) if gr_all_full else np.array([], dtype=float)
    gr_all = np.concatenate(gr_r2) if gr_r2 else np.array([], dtype=float)
    r_gr_in = fn_r2(gr_all) if len(gr_all) >= int(cfg['in_event_min_n_ground']) else float('nan')

    gs = jd.gaia_stream
    g_r2 = ((gs.f - pr['pred_flux'][gs.name]) / gs.sf) ** 2
    mg = np.abs(gs.t - t0) <= win
    r_g_in = fn_r2(g_r2[mg]) if int(mg.sum()) >= int(cfg['in_event_min_n_gaia']) else float('nan')

    pos_e = np.array([ellis_info[f'pos{i}'] for i in range(5)], dtype=float)
    al_r2 = ((jd.wa - (jd.X @ pos_e + pr['shift_al'])) / jd.swa) ** 2
    ma = np.abs(jd.ta - t0) <= win
    r_al_in = fn_r2(al_r2[ma]) if int(ma.sum()) >= int(cfg['in_event_min_n_gaia']) else float('nan')

    return dict(
        trim_red_chi2_ground=_trimmed_mean_r2(gr_full, tf),
        trim_red_chi2_G=_trimmed_mean_r2(g_r2, tf),
        trim_red_chi2_AL=_trimmed_mean_r2(al_r2, tf),
        n_in_ground=int(len(gr_all)),
        n_in_G=int(mg.sum()),
        n_in_AL=int(ma.sum()),
        in_red_chi2_ground=r_gr_in,
        in_red_chi2_G=r_g_in,
        in_red_chi2_AL=r_al_in,
    )


def _raw_red_chi2(jd_raw, ellis_info):
    """Evaluate uncapped raw reduced chi2 under original uncalibrated Phase 19 errors."""
    pr = M20.predict_model_arrays(jd_raw, ellis_info, 'ellis')
    pos_e = np.array([ellis_info[f'pos{i}'] for i in range(5)], dtype=float)
    c_gr = sum(float(np.sum(((s.f - pr['pred_flux'][s.name]) / s.sf) ** 2)) for s in jd_raw.streams if s.is_ground)
    n_gr = sum(len(s.t) for s in jd_raw.streams if s.is_ground)
    gs = jd_raw.gaia_stream
    c_g = float(np.sum(((gs.f - pr['pred_flux'][gs.name]) / gs.sf) ** 2))
    c_al = float(np.sum(((jd_raw.wa - (jd_raw.X @ pos_e + pr['shift_al'])) / jd_raw.swa) ** 2))
    return dict(
        raw_red_chi2_ground=float(c_gr / max(n_gr, 1)),
        raw_red_chi2_G=float(c_g / max(len(gs.t), 1)),
        raw_red_chi2_AL=float(c_al / max(len(jd_raw.ta), 1)),
    )


score_cv_tab = D19.score_cv_tab
_branch_mix_stats = D19._branch_mix_stats


def conditional_al_cv_v2(jd_cal, cfg=None):
    """Zero-leakage K-fold visit-balanced conditional Gaia AL CV using calibrated noise + v2 bank.

    Strictly computes training-fold `k_al_fold` on `wa[mask]` only (never touches
    held-out transits `~mask`). Uses `fit_physical_v2` with exact linear matched
    filter and symmetric mirror-branch Boltzmann mixture predictive NLL.
    """
    cfg = {**DEFAULT_CONFIG_V2, **(cfg or {})}
    uniq = np.sort(np.unique(jd_cal.visit))
    nf = min(int(cfg['cv_folds']), len(uniq))
    if nf < 3:
        raise ValueError('insufficient visits for conditional AL CV')
    gidx = np.searchsorted(uniq, jd_cal.visit)
    # Build base transit error (formal + floor + agis_excess_noise, before full-sample MAD k_al)
    nc = (jd_cal.meta or {}).get('noise_cal', {})
    k_al_full = float(nc.get('k_al', 1.0)) if nc.get('k_al', 1.0) > 0 else 1.0
    swa_pre_mad = jd_cal.swa / k_al_full
    raw_swa = swa_pre_mad.copy()
    proj = M20._ccd_projection_joint(jd_cal)

    tabs = []
    params = []
    for k in range(nf):
        mask = (gidx % nf) != k
        if len(np.unique(jd_cal.visit[mask])) < 3 or not (~mask).any():
            raise ValueError(f'insufficient visits in fold {k}')
        # Recompute k_al STRICTLY on training fold `mask` (zero leakage!)
        if bool(cfg['use_gaia_al_mad']):
            X_tr = jd_cal.X[mask]
            sw_tr = swa_pre_mad[mask]
            pos_tr0 = np.linalg.lstsq(X_tr / sw_tr[:, None], jd_cal.wa[mask] / sw_tr, rcond=None)[0]
            r_tr0 = (jd_cal.wa[mask] - X_tr @ pos_tr0) / sw_tr
            mad_tr = float(1.4826 * np.median(np.abs(r_tr0)))
            k_fold = float(np.clip(max(1.0, mad_tr), 1.0, float(cfg['k_al_max']))) if np.isfinite(mad_tr) else 1.0
        else:
            k_fold = 1.0
        jd_w = copy(jd_cal)
        sig_fold = swa_pre_mad * k_fold
        jd_w.swa = sig_fold * P16.visit_weights(jd_cal.visit)
        jd_w.Xw = jd_w.X / jd_w.swa[:, None]
        jd_w.U = np.linalg.svd(jd_w.Xw, full_matrices=False)[0]

        ag = M20.subset_al_geometry(jd_w, mask)
        if ag is None:
            raise ValueError(f'rank-deficient training fold {k}')
        tw = jd_w.wa[mask].copy()
        pos_null = np.linalg.lstsq(ag['Xw'], tw / ag['swa'], rcond=None)[0]
        pred_null = jd_w.X[~mask] @ pos_null

        e_info, e_pos = M20.fit_physical_v2(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=80, n_grid_seeds=3, tol=1e-5)
        p_info, p_pos = M20.fit_physical_v2(jd_w, 'point', train_al_mask=mask, train_al_override=tw, max_nfev=80, n_grid_seeds=3, tol=1e-5)
        if cfg['use_cross_seeding']:
            e2, ep2 = M20.fit_physical_v2(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, warm_starts=[p_info], max_nfev=70, n_grid_seeds=0, tol=1e-5)
            if e2['chi2'] < e_info['chi2']:
                e_info, e_pos = e2, ep2
            p2, pp2 = M20.fit_physical_v2(jd_w, 'point', train_al_mask=mask, train_al_override=tw, warm_starts=[e_info], max_nfev=70, n_grid_seeds=0, tol=1e-5)
            if p2['chi2'] < p_info['chi2']:
                p_info, p_pos = p2, pp2

        pt_info, pt_pos = M20.fit_physical_v2(
            jd_w, 'point', train_al_mask=mask, train_al_override=tw, trend_deg=2,
            warm_starts=[p_info, e_info], max_nfev=80, n_grid_seeds=2, al_only_seeds=True, tol=1e-5,
        )
        e_opp_ws = dict(t0=e_info['t0'], tE=e_info['tE'], u0=-e_info['u0'], phi=e_info['phi'], piE=e_info['piE'], frac_G=e_info['frac_G'])
        p_opp_ws = dict(t0=p_info['t0'], tE=p_info['tE'], u0=-p_info['u0'], phi=p_info['phi'], piE=p_info['piE'], frac_G=p_info['frac_G'])
        pt_opp_ws = dict(t0=pt_info['t0'], tE=pt_info['tE'], u0=-pt_info['u0'], phi=pt_info['phi'], piE=pt_info['piE'], frac_G=pt_info['frac_G'])
        e_opp, ep_opp = M20.fit_physical_v2(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, warm_starts=[e_opp_ws], max_nfev=70, n_grid_seeds=0, tol=1e-5)
        p_opp, pp_opp = M20.fit_physical_v2(jd_w, 'point', train_al_mask=mask, train_al_override=tw, warm_starts=[p_opp_ws], max_nfev=70, n_grid_seeds=0, tol=1e-5)
        pt_opp, ptp_opp = M20.fit_physical_v2(jd_w, 'point', train_al_mask=mask, train_al_override=tw, trend_deg=2, warm_starts=[pt_opp_ws], max_nfev=70, n_grid_seeds=0, tol=1e-5)

        sm_info, sm_pred_all = M20.fit_smooth_bump_dip_tied(jd_w, train_al_mask=mask, train_al_override=tw, projection=proj)
        pred_sm = sm_pred_all[~mask]

        obs = jd_w.wa[~mask]
        sig = sig_fold[~mask]
        e_pack = _branch_mix_stats(jd_w, mask, obs, sig, e_info, e_pos, e_opp, ep_opp, 'ellis')
        p_pack = _branch_mix_stats(jd_w, mask, obs, sig, p_info, p_pos, p_opp, pp_opp, 'point')
        pt_pack = _branch_mix_stats(jd_w, mask, obs, sig, pt_info, pt_pos, pt_opp, ptp_opp, 'point', trend_deg=2)

        t = pd.DataFrame(dict(
            transit_id=jd_w.transit_id[~mask],
            visit=jd_w.visit[~mask],
            fold=int(k),
            observed_al=obs,
            sigma_al=sig,
            k_al_fold=float(k_fold),
            null_pred_al=pred_null,
            null_sq_pull=((obs - pred_null) / sig) ** 2,
            smooth_pred_al=pred_sm,
            smooth_sq_pull=((obs - pred_sm) / sig) ** 2,
            ellis_pred_al=e_pack[0], ellis_sq_pull=e_pack[1],
            ellis_opp_pred_al=e_pack[2], ellis_opp_sq_pull=e_pack[3],
            ellis_w0=e_pack[4], ellis_w1=e_pack[5], ellis_mix_nll=e_pack[6],
            point_pred_al=p_pack[0], point_sq_pull=p_pack[1],
            point_opp_pred_al=p_pack[2], point_opp_sq_pull=p_pack[3],
            point_w0=p_pack[4], point_w1=p_pack[5], point_mix_nll=p_pack[6],
            point_trend_pred_al=pt_pack[0], point_trend_sq_pull=pt_pack[1],
            point_trend_opp_pred_al=pt_pack[2], point_trend_opp_sq_pull=pt_pack[3],
            point_trend_w0=pt_pack[4], point_trend_w1=pt_pack[5], point_trend_mix_nll=pt_pack[6],
        ))
        tabs.append(t)
        params.append(dict(
            fold=int(k), n_train=int(mask.sum()), n_test=int((~mask).sum()), k_al_fold=float(k_fold),
            ellis_chi2=e_info['chi2'], ellis_opp_chi2=e_opp['chi2'],
            ellis_t0=e_info['t0'], ellis_tE=e_info['tE'], ellis_u0=e_info['u0'], ellis_thetaE=e_info['thetaE'], ellis_piE=e_info['piE'],
            point_chi2=p_info['chi2'], point_opp_chi2=p_opp['chi2'],
            point_t0=p_info['t0'], point_tE=p_info['tE'], point_u0=p_info['u0'], point_thetaE=p_info['thetaE'], point_piE=p_info['piE'],
            pt_trend_chi2=pt_info['chi2'], pt_trend_opp_chi2=pt_opp['chi2'],
            pt_trend_t0=pt_info['t0'], pt_trend_tE=pt_info['tE'], pt_trend_u0=pt_info['u0'], pt_trend_thetaE=pt_info['thetaE'], pt_trend_piE=pt_info['piE'],
            smooth_t0=sm_info['t0'], smooth_width=sm_info['width'], smooth_lag=sm_info['lag'],
        ))
    tab = pd.concat(tabs, ignore_index=True)
    if len(tab) != len(jd_cal.ta) or not pd.Series(tab.transit_id).is_unique:
        raise ValueError('CV prediction table coverage mismatch')
    sc = score_cv_tab(tab, eps=float(cfg['cv_eps']), mode=str(cfg.get('cv_mode', 'bimodal')))
    sc['cv_folds'] = int(nf)
    return sc, tab, pd.DataFrame(params)


def _lovo_refit_v2(jd_cal, ellis_info, point_info, cfg):
    pr_e = M20.predict_model_arrays(jd_cal, ellis_info, 'ellis')
    pr_p = M20.predict_model_arrays(jd_cal, point_info, 'point')
    pos_e = np.array([ellis_info[f'pos{i}'] for i in range(5)], dtype=float)
    pos_p = np.array([point_info[f'pos{i}'] for i in range(5)], dtype=float)
    r_e = ((jd_cal.wa - (jd_cal.X @ pos_e + pr_e['shift_al'])) / jd_cal.swa) ** 2
    r_p = ((jd_cal.wa - (jd_cal.X @ pos_p + pr_p['shift_al'])) / jd_cal.swa) ** 2
    vgap = pd.Series(r_p - r_e).groupby(jd_cal.visit).sum()
    top_visit = int(vgap.idxmax())
    keep = jd_cal.visit != top_visit
    if int(keep.sum()) < 15 or np.linalg.matrix_rank(jd_cal.X[keep]) < 5:
        return dict(lovo_status='unevaluable', lovo_top_visit=top_visit, lovo_pass=False)
    jd_sub = copy(jd_cal)
    jd_sub.ta = jd_cal.ta[keep]
    jd_sub.wa = jd_cal.wa[keep]
    jd_sub.swa = jd_cal.swa[keep]
    jd_sub.ae = jd_cal.ae[keep]
    jd_sub.an = jd_cal.an[keep]
    jd_sub.sin_a = jd_cal.sin_a[keep]
    jd_sub.cos_a = jd_cal.cos_a[keep]
    jd_sub.psi = jd_cal.psi[keep]
    jd_sub.X = jd_cal.X[keep]
    jd_sub.Xw = jd_sub.X / jd_sub.swa[:, None]
    jd_sub.U = np.linalg.svd(jd_sub.Xw, full_matrices=False)[0]
    jd_sub.visit = jd_cal.visit[keep]
    jd_sub.transit_id = jd_cal.transit_id[keep]
    n_sub = M20.null_fit(jd_sub)
    e_sub, _ = M20.fit_physical_v2(jd_sub, 'ellis', warm_starts=[ellis_info, point_info], max_nfev=140, n_grid_seeds=4)
    p_sub, _ = M20.fit_physical_v2(jd_sub, 'point', warm_starts=[point_info, ellis_info], max_nfev=140, n_grid_seeds=4)
    al_imp = float(n_sub['chi2_AL'] - e_sub['chi2_AL'])
    j_delta = float(p_sub['chi2'] - e_sub['chi2'])
    ok = bool(al_imp >= float(cfg['lovo_al_null_min']) and j_delta >= float(cfg['lovo_joint_point_min']))
    return dict(
        lovo_status='evaluated',
        lovo_top_visit=top_visit,
        lovo_al_improvement=al_imp,
        lovo_joint_delta_point=j_delta,
        lovo_ellis_thetaE=float(e_sub['thetaE']),
        lovo_pass=ok,
    )


def screen_joint_v2(jd_raw, delta_chi2_min=25.0, cfg=None, evidence_dir=None):
    """Run the Phase 20 Detector v2 on one JointData object (raw errors input; calibrates internally)."""
    cfg = {**DEFAULT_CONFIG_V2, **(cfg or {})}
    t_start = time.monotonic()
    n_ground = sum(len(s.t) for s in jd_raw.streams if s.is_ground)
    n_kmt = sum(len(s.t) for s in jd_raw.streams if s.survey == 'KMTNet')
    n_ogle = sum(len(s.t) for s in jd_raw.streams if s.survey == 'OGLE')
    out = dict(
        source_id=jd_raw.source_id,
        event=jd_raw.event,
        n_streams=int(jd_raw.n_streams),
        n_ogle=int(n_ogle),
        n_kmt=int(n_kmt),
        n_ground=int(n_ground),
        n_G=int(len(jd_raw.gaia_stream.t)),
        n_AL=int(len(jd_raw.ta)),
        n_visits=int(len(np.unique(jd_raw.visit))),
        delta_chi2_min=float(delta_chi2_min),
        status='error',
        reject_stage='',
        candidate=False,
        near_miss=False,
    )
    try:
        jd = M20.calibrate_joint_noise(
            jd_raw,
            use_agis_excess=bool(cfg['use_agis_excess']),
            use_gaia_g_mad=bool(cfg['use_gaia_g_mad']),
            use_gaia_al_mad=bool(cfg['use_gaia_al_mad']),
            k_g_max=float(cfg['k_g_max']),
            k_al_max=float(cfg['k_al_max']),
        )
        nc = jd.meta['noise_cal']
        out.update(
            e_agis_mas=nc['e_agis_mas'],
            k_g_cal=nc['k_g'],
            mad_g_raw=nc['mad_g_raw'],
            k_al_cal=nc['k_al'],
            mad_al_after_agis=nc['mad_al_after_agis'],
        )

        nul = M20.null_fit(jd)
        out.update(
            null_chi2_ground=nul['chi2_ground'], null_chi2_I=nul['chi2_I'],
            null_chi2_G=nul['chi2_G'], null_chi2_AL=nul['chi2_AL'],
            null_chi2=nul['chi2'], null_bic=nul['bic'],
        )

        ng = int(cfg['n_grid_seeds'])
        mn = int(cfg['max_nfev'])
        e_info, e_pos, e_res = M20.fit_physical_v2(jd, 'ellis', max_nfev=mn, n_grid_seeds=ng, return_residuals=True)
        p_info, p_pos, p_res = M20.fit_physical_v2(jd, 'point', max_nfev=mn, n_grid_seeds=ng, return_residuals=True)
        if cfg['use_cross_seeding']:
            e2, ep2, er2 = M20.fit_physical_v2(jd, 'ellis', warm_starts=[p_info], max_nfev=140, n_grid_seeds=0, return_residuals=True)
            if e2['chi2'] < e_info['chi2']:
                e_info, e_pos, e_res = e2, ep2, er2
            p2, pp2, pr2 = M20.fit_physical_v2(jd, 'point', warm_starts=[e_info], max_nfev=140, n_grid_seeds=0, return_residuals=True)
            if p2['chi2'] < p_info['chi2']:
                p_info, p_pos, p_res = p2, pp2, pr2

        dchi_grd_null = float(nul['chi2_ground'] - e_info['chi2_ground'])
        dchi_I_null = float(nul['chi2_I'] - e_info['chi2_I'])
        dchi_G_null = float(nul['chi2_G'] - e_info['chi2_G'])
        dchi_phot_null = dchi_grd_null + dchi_G_null
        dchi_AL_null = float(nul['chi2_AL'] - e_info['chi2_AL'])
        dchi_joint_pt = float(p_info['chi2'] - e_info['chi2'])
        dchi_grd_pt = float(p_info['chi2_ground'] - e_info['chi2_ground'])
        dchi_g_pt = float(p_info['chi2_G'] - e_info['chi2_G'])
        dchi_al_pt = float(p_info['chi2_AL'] - e_info['chi2_AL'])
        dchi_kmt_pt = float(p_info['chi2_KMT'] - e_info['chi2_KMT']) if n_kmt > 0 else float('nan')

        wc = _wing_and_peak_stats_v2(jd, e_info, cfg)
        pr_e = M20.predict_model_arrays(jd, e_info, 'ellis')
        in_ev = _in_event_red_chi2(jd, e_info, pr_e, cfg)
        raw_rc = _raw_red_chi2(jd_raw, e_info)

        rc_gr = float(e_info['chi2_ground'] / max(n_ground, 1))
        rc_i = float(e_info['chi2_I'] / max(n_ogle, 1))
        rc_g = float(e_info['chi2_G'] / max(len(jd.gaia_stream.t), 1))
        rc_al = float(e_info['chi2_AL'] / max(len(jd.ta), 1))
        for val in (rc_gr, rc_i, rc_g, rc_al, dchi_joint_pt):
            if not np.isfinite(val):
                raise ValueError('nonfinite fit statistic')

        out.update(
            ellis_chi2=e_info['chi2'], ellis_chi2_ground=e_info['chi2_ground'],
            ellis_chi2_I=e_info['chi2_I'], ellis_chi2_KMT=e_info['chi2_KMT'],
            ellis_chi2_G=e_info['chi2_G'], ellis_chi2_AL=e_info['chi2_AL'], ellis_bic=e_info['bic'],
            ellis_t0=e_info['t0'], ellis_tE=e_info['tE'], ellis_u0=e_info['u0'],
            ellis_phi=e_info['phi'], ellis_piE=e_info['piE'],
            ellis_frac_I=e_info['frac_I'], ellis_frac_G=e_info['frac_G'], ellis_thetaE=e_info['thetaE'],
            ellis_pie_zero=e_info['pie_zero_limit'], ellis_artificial_cap=e_info['artificial_cap'],
            ellis_t0_edge=e_info['t0_edge'],
            point_chi2=p_info['chi2'], point_chi2_ground=p_info['chi2_ground'],
            point_chi2_I=p_info['chi2_I'], point_chi2_KMT=p_info['chi2_KMT'],
            point_chi2_G=p_info['chi2_G'], point_chi2_AL=p_info['chi2_AL'], point_bic=p_info['bic'],
            point_t0=p_info['t0'], point_tE=p_info['tE'], point_u0=p_info['u0'],
            point_thetaE=p_info['thetaE'], point_piE=p_info['piE'],
            dchi2_phot_null=dchi_phot_null, dchi2_ground_null=dchi_grd_null,
            dchi2_I_null=dchi_I_null, dchi2_G_null=dchi_G_null, dchi2_AL_null=dchi_AL_null,
            dchi2_joint_point=dchi_joint_pt,
            p_raw_joint_point=dchi2_to_pvalue_onesided(dchi_joint_pt),
            dchi2_ground_point=dchi_grd_pt, dchi2_G_point=dchi_g_pt,
            dchi2_AL_point=dchi_al_pt, dchi2_KMT_point=dchi_kmt_pt,
            red_chi2_ground=rc_gr, red_chi2_I=rc_i, red_chi2_G=rc_g, red_chi2_AL=rc_al,
            **raw_rc,
            **in_ev,
            **{f'wing_{k}': v for k, v in wc.items()},
        )

        # Gate 1: Joint ground + space photometric brightening
        g1 = bool(
            dchi_phot_null >= float(cfg['delta_chi2_phot_null_min'])
            and dchi_grd_null >= float(cfg['delta_chi2_ground_null_min'])
            and wc['peak_ratio_ground'] >= float(cfg['peak_ratio_ground_min'])
        )
        # Gate 2: Gaia G brightening confirmation
        g2 = bool(
            dchi_G_null >= float(cfg['delta_chi2_G_null_min'])
            and wc['peak_ratio_G'] >= float(cfg['peak_ratio_G_min'])
        )
        # Gate 3: Gaia AL astrometric wobble confirmation
        g3 = bool(
            dchi_AL_null >= float(cfg['delta_chi2_AL_null_min'])
            and e_info['thetaE'] >= float(cfg['thetaE_min_mas'])
        )
        out['gate1_ground_brightening'] = g1
        out['gate2_gaia_brightening'] = g2
        out['gate3_gaia_wobble'] = g3
        out['near_miss'] = bool(g1 and g2 and g3 and dchi_joint_pt > 0.0)

        if not g1:
            out.update(status='evaluated', reject_stage='failed_ground_brightening', seconds=time.monotonic() - t_start)
            return out
        if not g2:
            out.update(status='evaluated', reject_stage='failed_gaia_brightening', seconds=time.monotonic() - t_start)
            return out
        if not g3:
            out.update(status='evaluated', reject_stage='failed_al_wobble', seconds=time.monotonic() - t_start)
            return out
        if dchi_joint_pt < float(delta_chi2_min):
            out.update(status='evaluated', reject_stage='failed_joint_point', seconds=time.monotonic() - t_start)
            return out

        # Gate 5: Calibrated global (optionally 90%-trimmed robust against 1-2 outlier transits) + localized in-event GoF
        if bool(cfg.get('use_trimmed_gof', True)):
            g_gr, g_g, g_al = in_ev['trim_red_chi2_ground'], in_ev['trim_red_chi2_G'], in_ev['trim_red_chi2_AL']
        else:
            g_gr, g_g, g_al = rc_gr, rc_g, rc_al
        global_ok = (
            g_gr <= float(cfg['abs_red_chi2_ground_max'])
            and g_g <= float(cfg['abs_red_chi2_G_max'])
            and g_al <= float(cfg['abs_red_chi2_AL_max'])
        )
        in_max = float(cfg['in_event_red_chi2_max'])
        in_ok = all(
            (not np.isfinite(in_ev[k])) or (in_ev[k] <= in_max)
            for k in ('in_red_chi2_ground', 'in_red_chi2_G', 'in_red_chi2_AL')
        )
        out['global_chi2_ok'] = bool(global_ok)
        out['in_event_chi2_ok'] = bool(in_ok)
        if not global_ok:
            out.update(status='evaluated', reject_stage='failed_abs_chi2_cal', seconds=time.monotonic() - t_start)
            return out
        if not in_ok:
            out.update(status='evaluated', reject_stage='failed_in_event_chi2', seconds=time.monotonic() - t_start)
            return out
        if not wc['wing_ok']:
            out.update(status='evaluated', reject_stage='failed_wing_coverage', seconds=time.monotonic() - t_start)
            return out

        # Stage 2a: Symmetric trend-baseline models (`point_trend` AND `ellis_trend`)
        pt_info, _ = M20.fit_physical_v2(
            jd, 'point', trend_deg=2, warm_starts=[p_info, e_info],
            max_nfev=mn, n_grid_seeds=4, al_only_seeds=True,
        )
        et_info, _ = M20.fit_physical_v2(
            jd, 'ellis', trend_deg=2, warm_starts=[e_info, pt_info, p_info],
            max_nfev=mn, n_grid_seeds=3, al_only_seeds=True,
        )
        if cfg['use_cross_seeding']:
            pt2, _ = M20.fit_physical_v2(jd, 'point', trend_deg=2, warm_starts=[et_info], max_nfev=140, n_grid_seeds=0)
            if pt2['chi2'] < pt_info['chi2']:
                pt_info = pt2
            et2, _ = M20.fit_physical_v2(jd, 'ellis', trend_deg=2, warm_starts=[pt_info], max_nfev=140, n_grid_seeds=0)
            if et2['chi2'] < et_info['chi2']:
                et_info = et2

        dchi_pt_vs_e = float(pt_info['chi2'] - e_info['chi2'])
        dbic_pt_vs_e = float(pt_info['bic'] - e_info['bic'])
        dchi_pt_vs_et = float(pt_info['chi2'] - et_info['chi2'])
        dbic_pt_vs_et = float(pt_info['bic'] - et_info['bic'])
        dchi_grd_pttr_eq = float(pt_info['chi2_ground'] - et_info['chi2_ground'])
        dchi_g_pttr_eq = float(pt_info['chi2_G'] - et_info['chi2_G'])
        dchi_al_pttr_eq = float(pt_info['chi2_AL'] - et_info['chi2_AL'])
        dchi_kmt_pttr_eq = float(pt_info['chi2_KMT'] - et_info['chi2_KMT']) if n_kmt > 0 else float('nan')

        out.update(
            pt_trend_chi2=pt_info['chi2'], pt_trend_bic=pt_info['bic'],
            et_trend_chi2=et_info['chi2'], et_trend_bic=et_info['bic'],
            dchi2_joint_pt_trend=dchi_pt_vs_e, dbic_pt_trend=dbic_pt_vs_e,
            dchi2_joint_pt_trend_eq=dchi_pt_vs_et, dbic_pt_trend_eq=dbic_pt_vs_et,
            dchi2_ground_pt_trend_eq=dchi_grd_pttr_eq,
            dchi2_G_pt_trend_eq=dchi_g_pttr_eq,
            dchi2_AL_pt_trend_eq=dchi_al_pttr_eq,
            dchi2_KMT_pt_trend_eq=dchi_kmt_pttr_eq,
        )

        if cfg['require_equal_freedom_trend'] and dchi_pt_vs_et < float(delta_chi2_min):
            out.update(status='evaluated', reject_stage='failed_point_trend_equal', seconds=time.monotonic() - t_start)
            return out
        if cfg['require_trend_bic_vs_const_ellis'] and not (
            dbic_pt_vs_e >= float(cfg['comp_bic_min']) and dchi_pt_vs_e >= float(cfg['dchi2_pt_trend_raw_min'])
        ):
            out.update(status='evaluated', reject_stage='failed_point_trend_bic', seconds=time.monotonic() - t_start)
            return out

        nc_min = float(cfg['channel_noncontra_min'])
        scope = str(cfg.get('noncontra_scope', 'survey'))
        nc_ok = (
            dchi_grd_pt >= nc_min and dchi_g_pt >= nc_min and dchi_al_pt >= nc_min
            and dchi_grd_pttr_eq >= nc_min and dchi_g_pttr_eq >= nc_min and dchi_al_pttr_eq >= nc_min
        )
        if scope == 'substream' and n_kmt > 0:
            nc_ok = nc_ok and (dchi_kmt_pt >= nc_min and dchi_kmt_pttr_eq >= nc_min)
        if not nc_ok:
            out.update(status='evaluated', reject_stage='failed_channel_noncontradiction', seconds=time.monotonic() - t_start)
            return out

        # Stage 2b: Ground single-night deletion robustness
        nights_e, ci_e, _ = _per_point_chi2_ground(jd, e_info, 'ellis')
        _, ci_pt, _ = _per_point_chi2_ground(jd, pt_info, 'point')
        _, ci_et, _ = _per_point_chi2_ground(jd, et_info, 'ellis')
        night_gap = pd.Series(ci_pt - ci_e).groupby(nights_e).sum()
        night_gap_eq = pd.Series(ci_pt - ci_et).groupby(nights_e).sum()
        del_night_gap = float(night_gap.sum() - night_gap.max())
        del_night_gap_eq = float(night_gap_eq.sum() - night_gap_eq.max())
        out['ground_delete_best_night_gap'] = del_night_gap
        out['ground_delete_best_night_gap_eq'] = del_night_gap_eq
        out['ground_top_night'] = int(night_gap_eq.idxmax())
        if not (del_night_gap_eq > float(cfg['ground_single_night_del_min'])):
            out.update(status='evaluated', reject_stage='failed_ground_single_night', seconds=time.monotonic() - t_start)
            return out

        # Stage 2c: Remaining 7 full-sample competitors (on calibrated errors!)
        pfa, _ = M20.fit_physical_v2(jd, 'point', free_al_frac=True, warm_starts=[p_info, e_info], max_nfev=140, n_grid_seeds=2)
        sk2, _ = M20.fit_physical_v2(jd, 'point', scan_k=2, warm_starts=[p_info, e_info], max_nfev=140, n_grid_seeds=2)
        sk3, _ = M20.fit_physical_v2(jd, 'point', scan_k=3, warm_starts=[p_info, e_info], max_nfev=140, n_grid_seeds=2)
        sm_info, _ = M20.fit_smooth_bump_dip_tied(jd)
        sp_info = M20.fit_spline_null(jd)
        dp_info = M20.fit_double_point_proxy(jd, p_info, p_res)
        po_info = M20.fit_point_plus_orbit(jd, p_info)

        comps = [
            ('point_free_al', pfa),
            ('point_scan_k2', sk2),
            ('point_scan_k3', sk3),
            ('smooth_bump_dip_tied', sm_info),
            ('spline_null', sp_info),
            ('double_point_proxy', dp_info),
            ('point_plus_orbit', po_info),
        ]
        e_ref_bic = min(e_info['bic'], et_info['bic']) if cfg['require_equal_freedom_trend'] else e_info['bic']
        comp_bic_min = float(cfg['comp_bic_min'])
        for cname, cinfo in comps:
            out[f'chi2_{cname}'] = float(cinfo['chi2'])
            out[f'dbic_{cname}'] = float(cinfo['bic'] - e_info['bic'])
            out[f'dbic_ref_{cname}'] = float(cinfo['bic'] - e_ref_bic)
        for cname, cinfo in comps:
            if float(cinfo['bic'] - e_ref_bic) < comp_bic_min:
                out.update(status='evaluated', reject_stage=f'failed_competitor_{cname}', seconds=time.monotonic() - t_start)
                return out

        # Stage 3: Zero-leakage 5-fold bimodal conditional Gaia AL CV
        cv_sc, cv_tab, cv_pars = conditional_al_cv_v2(jd, cfg=cfg)
        out.update(cv_sc)
        if evidence_dir is not None:
            ep = Path(evidence_dir)
            ep.mkdir(parents=True, exist_ok=True)
            cv_tab.to_csv(ep / 'p20_cv_predictions.csv', index=False)
            cv_pars.to_csv(ep / 'p20_fold_parameters.csv', index=False)
            vg = cv_tab.assign(
                null_gap=cv_tab.null_sq_pull - cv_tab.ellis_sq_pull,
                point_gap=cv_tab.point_sq_pull - cv_tab.ellis_sq_pull,
                point_trend_gap=cv_tab.point_trend_sq_pull - cv_tab.ellis_sq_pull,
                smooth_gap=cv_tab.smooth_sq_pull - cv_tab.ellis_sq_pull,
            ).groupby('visit')[['null_gap', 'point_gap', 'point_trend_gap', 'smooth_gap']].mean()
            vg.to_csv(ep / 'p20_visit_gaps.csv')

        if not cv_sc['cv_all_pass']:
            for cname in ('null', 'point', 'point_trend', 'smooth'):
                if not cv_sc[f'cv_{cname}_pass']:
                    out.update(status='evaluated', reject_stage=f'failed_cv_{cname}', seconds=time.monotonic() - t_start)
                    return out

        # Stage 4: LOVO refit on Gaia AL
        lovo = _lovo_refit_v2(jd, e_info, p_info, cfg)
        out.update(lovo)
        if lovo['lovo_status'] != 'evaluated':
            out.update(status='unevaluable', reject_stage='lovo_unevaluable', seconds=time.monotonic() - t_start)
            return out
        if not lovo['lovo_pass']:
            out.update(status='evaluated', reject_stage='failed_lovo', seconds=time.monotonic() - t_start)
            return out

        out.update(status='evaluated', reject_stage='PASS_ALL_GATES', candidate=True, seconds=time.monotonic() - t_start)
        return out
    except Exception as exc:
        out.update(status='error', reject_stage='exception', error=repr(exc), seconds=time.monotonic() - t_start)
        return out
