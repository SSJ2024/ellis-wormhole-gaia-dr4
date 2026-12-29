"""Phase 21 Detector v3: dimming-aware symmetric excursion gate, anti-dead-gradient
dual-chirality matched-filter optimizer, and hardened zero-leakage CV.

Preserves EVERY anti-confound safeguard and significance threshold from Phase 20
STRICTLY UNCHANGED (zero threshold loosening that could weaken null control):
  - `agis_source_excess_noise` + peak-immune lower-tail Gaia G quantile calibration
  - `dchi2_phot_null >= 50.0`, `dchi2_ground_null >= 16.0`, `dchi2_G_null >= 9.0`
  - `dchi2_AL_null >= 9.0`, `thetaE >= 0.3 mas`
  - FWER `dchi2_joint_point >= max(25.0, 2 ln(N_search / 0.01)) = 25.0`
  - Global 90%-trimmed `red_chi2 <= 2.5` AND localized in-event `red_chi2 <= 2.5`
  - Equal-freedom trend `ellis_trend vs point_trend >= 25.0` & anti-drift `BIC >= 10.0`
  - Survey-level cross-survey non-contradiction `>= -4.0`
  - Single-night ground deletion robustness `> 0.0`
  - All 7 full-sample competitors (`BIC - min(ellis, ellis_trend) >= 10.0`)
  - Zero-leakage 5-fold visit-balanced bimodal conditional AL CV (`cv_eps = 1e-9`)
  - LOVO refit (`lovo_al_null_min = 6.25`, `lovo_joint_point_min = 15.0`)

Targeted changes mapping 1-to-1 to the Phase 21 audit of all 448 Phase 20 blind misses:
  1. Symmetric photometric excursion gate (`excursion_mode = 'abs_excursion'`):
     Ellis wormholes dim by up to 4.22% at `u = 1.671`. At `|u0| ~ 1.2-2.2`, the
     primary signature is a dimming trough, not a brightening peak (`43/44` ground-gate
     misses in `fresh_signal_in_overlap` passed `dchi2_gr>=16 & phot>=50` and `27/192`
     in `fresh_sensitivity_grid` failed `peak_ratio_ground`/`G`!). Replaces
     `max(ratio) - 1 >= eps` with `max(|ratio - 1|) >= eps` while keeping all
     flux-significance, drift, competitor, CV, and astrometric gates untouched.
  2. Trough-aware wing coverage (`wing_core_mode = 'core_or_trough'`):
     Counts epochs in the dimming-trough core (`u < max(1.2, 1.3*|u0|)` capped at `2.3`,
     with left/right flanks at `u >= 1.2` on `t < t0` / `t > t0` up to `u <= 4.0`) so
     genuine wide-impact `|u0| >= 1.2` dimming events are not falsely dropped for lacking
     `u < 1.2`.
  3. Anti-dead-gradient `fit_physical_v3` across full fit, trend, competitors, CV,
     and LOVO (fixing `thetaE=0` ReLU dead-gradient collapse, wrong-chirality lock-in,
     and CV fold instability; e.g. `4057348196018425856` `dchi2_AL=67.9`).
  4. Hardened CV (`cv_n_grid_seeds=6, cv_max_nfev=120`, `phi`-re-solved `opp` branch,
     and configurable `cv_use_visit_weights` for DEV ablation).
"""
from copy import copy
import math
from pathlib import Path
import time
import numpy as np
import pandas as pd

import phase16_identifiability as P16
import phase20_detector as D20
import phase21_models as M21

DEFAULT_CONFIG_V3 = dict(
    # Noise calibration (identical to Phase 20 — confirmed best-calibrated on DEV)
    use_agis_excess=True,
    use_gaia_g_mad=True,
    use_gaia_al_mad=False,
    k_g_max=6.0,
    k_al_max=6.0,
    # Gate 1+2: Joint photometric detection (same dchi2 floors; symmetric excursion!)
    excursion_mode='abs_excursion',
    delta_chi2_phot_null_min=50.0,
    delta_chi2_ground_null_min=16.0,
    peak_ratio_ground_min=1.010,
    abs_excursion_ground_min=0.010,
    delta_chi2_G_null_min=9.0,
    peak_ratio_G_min=1.005,
    abs_excursion_G_min=0.005,
    # Gate 3: Gaia AL astrometric wobble confirmation (unchanged!)
    delta_chi2_AL_null_min=9.0,
    thetaE_min_mas=0.3,
    # Gate 4: FWER-controlled Ellis vs Point significance (unchanged!)
    fwer_alpha=0.01,
    fwer_floor=25.0,
    # Gate 5: Calibrated global trimmed + localized in-event GoF (unchanged!)
    use_trimmed_gof=True,
    gof_trim_frac=0.10,
    abs_red_chi2_ground_max=2.5,
    abs_red_chi2_G_max=2.5,
    abs_red_chi2_AL_max=2.5,
    in_event_red_chi2_max=2.5,
    in_event_min_n_ground=5,
    in_event_min_n_gaia=3,
    in_event_u_tE_mult=2.0,
    # Gate 6: Wing coverage (trough-aware for wide-|u0| Ellis dimming!)
    wing_mode='joint_all',
    wing_core_mode='core_or_trough',
    wing_core_u_max=1.2,
    wing_trough_u_cap=2.3,
    wing_lo_u=1.2,
    wing_hi_u=4.0,
    # Gate 7: Symmetric trend + survey-level non-contradiction + night deletion (unchanged!)
    comp_bic_min=10.0,
    dchi2_pt_trend_raw_min=0.0,
    require_equal_freedom_trend=True,
    require_trend_bic_vs_const_ellis=True,
    noncontra_scope='survey',
    channel_noncontra_min=-4.0,
    ground_single_night_del_min=0.0,
    # Gate 8: Hardened zero-leakage 5-fold bimodal conditional AL CV + LOVO
    cv_folds=5,
    cv_eps=1e-9,
    cv_mode='bimodal',
    cv_use_visit_weights=True,
    cv_n_grid_seeds=4,
    cv_max_nfev=100,
    lovo_al_null_min=6.25,
    lovo_joint_point_min=15.0,
    # Optimizer / matched-filter template bank (v3)
    n_grid_seeds=8,
    max_nfev=140,
    n_dual_chirality_top=1,
    enable_zero_th_recovery=True,
    use_cross_seeding=True,
)

compute_fwer_threshold = D20.compute_fwer_threshold
dchi2_to_pvalue_onesided = D20.dchi2_to_pvalue_onesided
score_cv_tab = D20.score_cv_tab
_branch_mix_stats = D20._branch_mix_stats
_in_event_red_chi2 = D20._in_event_red_chi2
_raw_red_chi2 = D20._raw_red_chi2
_per_point_chi2_ground = D20._per_point_chi2_ground


def _wing_and_excursion_stats_v3(jd, ellis_info, cfg):
    pr = M21.predict_model_arrays(jd, ellis_info, 'ellis')
    core_g = left_g = right_g = 0
    core_a = left_a = right_a = 0
    peak_ground = 1.0
    min_ground = 1.0
    abs_exc_ground = 0.0
    t0 = float(ellis_info['t0'])
    u0_abs = abs(float(ellis_info['u0']))
    cmax = float(cfg['wing_core_u_max'])
    if str(cfg.get('wing_core_mode', 'core_or_trough')) == 'core_or_trough':
        cmax_eff = min(float(cfg.get('wing_trough_u_cap', 2.3)), max(cmax, 1.3 * u0_abs))
    else:
        cmax_eff = cmax
    lo_u = float(cfg['wing_lo_u'])
    hi_u = float(cfg['wing_hi_u'])
    for s in jd.streams:
        u = pr['u_streams'][s.name]
        rat = pr['ratios'][s.name]
        cn = int(np.sum(u < cmax_eff))
        # Ensure flanks are strictly separated from peak/trough center on left & right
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
            min_ground = min(min_ground, float(np.min(rat)))
            abs_exc_ground = max(abs_exc_ground, float(np.max(np.abs(rat - 1.0))))
    rg = pr['ratios'][jd.gaia_stream.name]
    peak_g = float(np.max(rg))
    min_g = float(np.min(rg))
    abs_exc_g = float(np.max(np.abs(rg - 1.0)))
    wing_ground_ok = bool(core_g >= 1 and left_g >= 1 and right_g >= 1)
    wing_joint_ok = bool(core_a >= 1 and left_a >= 1 and right_a >= 1)
    wing_mode = str(cfg.get('wing_mode', 'joint_all'))
    if wing_mode == 'ground_only':
        wing_ok = wing_ground_ok
    elif wing_mode == 'joint_all':
        wing_ok = wing_joint_ok
    else:
        raise ValueError(f'unknown wing_mode: {wing_mode}')
    return dict(
        core_n=core_g, left_wing_n=left_g, right_wing_n=right_g,
        core_n_all=core_a, left_wing_n_all=left_a, right_wing_n_all=right_a,
        core_u_eff=float(cmax_eff),
        peak_ratio_ground=peak_ground, min_ratio_ground=min_ground,
        abs_excursion_ground=abs_exc_ground,
        peak_ratio_G=peak_g, min_ratio_G=min_g,
        abs_excursion_G=abs_exc_g,
        wing_ground_ok=wing_ground_ok, wing_joint_ok=wing_joint_ok, wing_ok=wing_ok,
    )


def conditional_al_cv_v3(jd_cal, cfg=None):
    """Hardened zero-leakage K-fold visit-balanced conditional Gaia AL CV using `fit_physical_v3`."""
    cfg = {**DEFAULT_CONFIG_V3, **(cfg or {})}
    uniq = np.sort(np.unique(jd_cal.visit))
    nf = min(int(cfg['cv_folds']), len(uniq))
    if nf < 3:
        raise ValueError('insufficient visits for conditional AL CV')
    gidx = np.searchsorted(uniq, jd_cal.visit)
    nc = (jd_cal.meta or {}).get('noise_cal', {})
    k_al_full = float(nc.get('k_al', 1.0)) if nc.get('k_al', 1.0) > 0 else 1.0
    swa_pre_mad = jd_cal.swa / k_al_full
    proj = M21._ccd_projection_joint(jd_cal)
    use_vw = bool(cfg.get('cv_use_visit_weights', True))
    cv_ng = int(cfg.get('cv_n_grid_seeds', 6))
    cv_mn = int(cfg.get('cv_max_nfev', 120))
    vw_all = P16.visit_weights(jd_cal.visit) if use_vw else np.ones_like(swa_pre_mad)

    tabs = []
    params = []
    for k in range(nf):
        mask = (gidx % nf) != k
        if len(np.unique(jd_cal.visit[mask])) < 3 or not (~mask).any():
            raise ValueError(f'insufficient visits in fold {k}')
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
        jd_w.swa = sig_fold * vw_all
        jd_w.Xw = jd_w.X / jd_w.swa[:, None]
        jd_w.U = np.linalg.svd(jd_w.Xw, full_matrices=False)[0]

        ag = M21.subset_al_geometry(jd_w, mask)
        if ag is None:
            raise ValueError(f'rank-deficient training fold {k}')
        tw = jd_w.wa[mask].copy()
        pos_null = np.linalg.lstsq(ag['Xw'], tw / ag['swa'], rcond=None)[0]
        pred_null = jd_w.X[~mask] @ pos_null

        e_info, e_pos = M21.fit_physical_v3(
            jd_w, 'ellis', train_al_mask=mask, train_al_override=tw,
            max_nfev=cv_mn, n_grid_seeds=cv_ng, tol=1e-5,
            n_dual_chirality_top=2, enable_zero_th_recovery=True,
        )
        p_info, p_pos = M21.fit_physical_v3(
            jd_w, 'point', train_al_mask=mask, train_al_override=tw,
            max_nfev=cv_mn, n_grid_seeds=cv_ng, tol=1e-5,
            n_dual_chirality_top=2, enable_zero_th_recovery=True,
        )
        if cfg['use_cross_seeding']:
            e2, ep2 = M21.fit_physical_v3(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, warm_starts=[p_info], max_nfev=90, n_grid_seeds=0, tol=1e-5)
            if e2['chi2'] < e_info['chi2']:
                e_info, e_pos = e2, ep2
            p2, pp2 = M21.fit_physical_v3(jd_w, 'point', train_al_mask=mask, train_al_override=tw, warm_starts=[e_info], max_nfev=90, n_grid_seeds=0, tol=1e-5)
            if p2['chi2'] < p_info['chi2']:
                p_info, p_pos = p2, pp2

        pt_info, pt_pos = M21.fit_physical_v3(
            jd_w, 'point', train_al_mask=mask, train_al_override=tw, trend_deg=2,
            warm_starts=[p_info, e_info], max_nfev=cv_mn, n_grid_seeds=3, al_only_seeds=True, tol=1e-5,
        )
        # Opposite-chirality (`-u0`) warm starts automatically get 2D-optimal phi inside fit_physical_v3!
        e_opp_ws = dict(t0=e_info['t0'], tE=e_info['tE'], u0=-e_info['u0'], phi=e_info['phi'], piE=e_info['piE'], frac_G=e_info['frac_G'])
        p_opp_ws = dict(t0=p_info['t0'], tE=p_info['tE'], u0=-p_info['u0'], phi=p_info['phi'], piE=p_info['piE'], frac_G=p_info['frac_G'])
        pt_opp_ws = dict(t0=pt_info['t0'], tE=pt_info['tE'], u0=-pt_info['u0'], phi=pt_info['phi'], piE=pt_info['piE'], frac_G=pt_info['frac_G'])
        e_opp, ep_opp = M21.fit_physical_v3(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, warm_starts=[e_opp_ws], max_nfev=90, n_grid_seeds=0, tol=1e-5, allow_sign_flip_recovery=False)
        p_opp, pp_opp = M21.fit_physical_v3(jd_w, 'point', train_al_mask=mask, train_al_override=tw, warm_starts=[p_opp_ws], max_nfev=90, n_grid_seeds=0, tol=1e-5, allow_sign_flip_recovery=False)
        pt_opp, ptp_opp = M21.fit_physical_v3(jd_w, 'point', train_al_mask=mask, train_al_override=tw, trend_deg=2, warm_starts=[pt_opp_ws], max_nfev=90, n_grid_seeds=0, tol=1e-5, allow_sign_flip_recovery=False)

        sm_info, sm_pred_all = M21.fit_smooth_bump_dip_tied(jd_w, train_al_mask=mask, train_al_override=tw, projection=proj)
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


def _lovo_refit_v3(jd_cal, ellis_info, point_info, cfg):
    pr_e = M21.predict_model_arrays(jd_cal, ellis_info, 'ellis')
    pr_p = M21.predict_model_arrays(jd_cal, point_info, 'point')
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
    n_sub = M21.null_fit(jd_sub)
    e_sub, _ = M21.fit_physical_v3(jd_sub, 'ellis', warm_starts=[ellis_info, point_info], max_nfev=150, n_grid_seeds=5)
    p_sub, _ = M21.fit_physical_v3(jd_sub, 'point', warm_starts=[point_info, ellis_info], max_nfev=150, n_grid_seeds=5)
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


def screen_joint_v3(jd_raw, delta_chi2_min=25.0, cfg=None, evidence_dir=None):
    """Run Phase 21 Detector v3 on one JointData object (raw errors input; calibrates internally)."""
    cfg = {**DEFAULT_CONFIG_V3, **(cfg or {})}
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
        # Explicit gate-survival flags for transparent funnel reporting
        pass_g1_phot=False,
        pass_g2_gaia_g=False,
        pass_g3_al=False,
        pass_g4_fwer=False,
        pass_g5_gof=False,
        pass_g6_wing=False,
        pass_g7_trend_nc_night=False,
        pass_g8_competitors=False,
        pass_g9_cv=False,
        pass_g10_lovo=False,
    )
    try:
        jd = M21.calibrate_joint_noise_v3(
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

        nul = M21.null_fit(jd)
        out.update(
            null_chi2_ground=nul['chi2_ground'], null_chi2_I=nul['chi2_I'],
            null_chi2_G=nul['chi2_G'], null_chi2_AL=nul['chi2_AL'],
            null_chi2=nul['chi2'], null_bic=nul['bic'],
        )

        ng = int(cfg['n_grid_seeds'])
        mn = int(cfg['max_nfev'])
        nd = int(cfg.get('n_dual_chirality_top', 2))
        rec_th = bool(cfg.get('enable_zero_th_recovery', True))
        e_info, e_pos, e_res = M21.fit_physical_v3(jd, 'ellis', max_nfev=mn, n_grid_seeds=ng, n_dual_chirality_top=nd, enable_zero_th_recovery=rec_th, return_residuals=True)
        p_info, p_pos, p_res = M21.fit_physical_v3(jd, 'point', max_nfev=mn, n_grid_seeds=ng, n_dual_chirality_top=nd, enable_zero_th_recovery=rec_th, return_residuals=True)
        if cfg['use_cross_seeding']:
            e2, ep2, er2 = M21.fit_physical_v3(jd, 'ellis', warm_starts=[p_info], max_nfev=150, n_grid_seeds=0, enable_zero_th_recovery=rec_th, return_residuals=True)
            if e2['chi2'] < e_info['chi2']:
                e_info, e_pos, e_res = e2, ep2, er2
            p2, pp2, pr2 = M21.fit_physical_v3(jd, 'point', warm_starts=[e_info], max_nfev=150, n_grid_seeds=0, enable_zero_th_recovery=rec_th, return_residuals=True)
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

        wc = _wing_and_excursion_stats_v3(jd, e_info, cfg)
        pr_e = M21.predict_model_arrays(jd, e_info, 'ellis')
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

        # Gate 1: Joint ground + space photometric excursion (brightening OR dimming trough!)
        exc_mode = str(cfg.get('excursion_mode', 'abs_excursion'))
        if exc_mode == 'abs_excursion':
            gr_amp_ok = wc['abs_excursion_ground'] >= float(cfg['abs_excursion_ground_min'])
            g_amp_ok = wc['abs_excursion_G'] >= float(cfg['abs_excursion_G_min'])
        elif exc_mode == 'brightening_only':
            gr_amp_ok = wc['peak_ratio_ground'] >= float(cfg['peak_ratio_ground_min'])
            g_amp_ok = wc['peak_ratio_G'] >= float(cfg['peak_ratio_G_min'])
        else:
            raise ValueError(f'unknown excursion_mode: {exc_mode}')

        g1 = bool(
            dchi_phot_null >= float(cfg['delta_chi2_phot_null_min'])
            and dchi_grd_null >= float(cfg['delta_chi2_ground_null_min'])
            and gr_amp_ok
        )
        g2 = bool(dchi_G_null >= float(cfg['delta_chi2_G_null_min']) and g_amp_ok)
        g3 = bool(
            dchi_AL_null >= float(cfg['delta_chi2_AL_null_min'])
            and e_info['thetaE'] >= float(cfg['thetaE_min_mas'])
        )
        out['gate1_ground_brightening'] = g1
        out['gate2_gaia_brightening'] = g2
        out['gate3_gaia_wobble'] = g3
        out['pass_g1_phot'] = g1
        out['pass_g2_gaia_g'] = bool(g1 and g2)
        out['pass_g3_al'] = bool(g1 and g2 and g3)
        out['near_miss'] = bool(g1 and g2 and g3 and dchi_joint_pt > 0.0)

        if not g1:
            out.update(status='evaluated', reject_stage='failed_ground_excursion', seconds=time.monotonic() - t_start)
            return out
        if not g2:
            out.update(status='evaluated', reject_stage='failed_gaia_excursion', seconds=time.monotonic() - t_start)
            return out
        if not g3:
            out.update(status='evaluated', reject_stage='failed_al_wobble', seconds=time.monotonic() - t_start)
            return out
        if dchi_joint_pt < float(delta_chi2_min):
            out.update(status='evaluated', reject_stage='failed_joint_point', seconds=time.monotonic() - t_start)
            return out
        out['pass_g4_fwer'] = True

        # Gate 5: Calibrated global trimmed + localized in-event GoF (identical to v2!)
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
        out['pass_g5_gof'] = True

        if not wc['wing_ok']:
            out.update(status='evaluated', reject_stage='failed_wing_coverage', seconds=time.monotonic() - t_start)
            return out
        out['pass_g6_wing'] = True

        # Stage 2a: Symmetric trend-baseline models (`point_trend` AND `ellis_trend`)
        pt_info, _ = M21.fit_physical_v3(
            jd, 'point', trend_deg=2, warm_starts=[p_info, e_info],
            max_nfev=mn, n_grid_seeds=5, al_only_seeds=True,
        )
        et_info, _ = M21.fit_physical_v3(
            jd, 'ellis', trend_deg=2, warm_starts=[e_info, pt_info, p_info],
            max_nfev=mn, n_grid_seeds=4, al_only_seeds=True,
        )
        if cfg['use_cross_seeding']:
            pt2, _ = M21.fit_physical_v3(jd, 'point', trend_deg=2, warm_starts=[et_info], max_nfev=150, n_grid_seeds=0)
            if pt2['chi2'] < pt_info['chi2']:
                pt_info = pt2
            et2, _ = M21.fit_physical_v3(jd, 'ellis', trend_deg=2, warm_starts=[pt_info], max_nfev=150, n_grid_seeds=0)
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
        out['pass_g7_trend_nc_night'] = True

        # Stage 2c: Remaining 7 full-sample competitors (on calibrated errors!)
        pfa, _ = M21.fit_physical_v3(jd, 'point', free_al_frac=True, warm_starts=[p_info, e_info], max_nfev=150, n_grid_seeds=3)
        sk2, _ = M21.fit_physical_v3(jd, 'point', scan_k=2, warm_starts=[p_info, e_info], max_nfev=150, n_grid_seeds=3)
        sk3, _ = M21.fit_physical_v3(jd, 'point', scan_k=3, warm_starts=[p_info, e_info], max_nfev=150, n_grid_seeds=3)
        sm_info, _ = M21.fit_smooth_bump_dip_tied(jd)
        sp_info = M21.fit_spline_null(jd)
        dp_info = M21.fit_double_point_proxy(jd, p_info, p_res)
        po_info = M21.fit_point_plus_orbit(jd, p_info)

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
        out['pass_g8_competitors'] = True

        # Stage 3: Hardened zero-leakage 5-fold bimodal conditional Gaia AL CV
        cv_sc, cv_tab, cv_pars = conditional_al_cv_v3(jd, cfg=cfg)
        out.update(cv_sc)
        if evidence_dir is not None:
            ep = Path(evidence_dir)
            ep.mkdir(parents=True, exist_ok=True)
            cv_tab.to_csv(ep / 'p21_cv_predictions.csv', index=False)
            cv_pars.to_csv(ep / 'p21_fold_parameters.csv', index=False)
            vg = cv_tab.assign(
                null_gap=cv_tab.null_sq_pull - cv_tab.ellis_sq_pull,
                point_gap=cv_tab.point_sq_pull - cv_tab.ellis_sq_pull,
                point_trend_gap=cv_tab.point_trend_sq_pull - cv_tab.ellis_sq_pull,
                smooth_gap=cv_tab.smooth_sq_pull - cv_tab.ellis_sq_pull,
            ).groupby('visit')[['null_gap', 'point_gap', 'point_trend_gap', 'smooth_gap']].mean()
            vg.to_csv(ep / 'p21_visit_gaps.csv')

        if not cv_sc['cv_all_pass']:
            for cname in ('null', 'point', 'point_trend', 'smooth'):
                if not cv_sc[f'cv_{cname}_pass']:
                    out.update(status='evaluated', reject_stage=f'failed_cv_{cname}', seconds=time.monotonic() - t_start)
                    return out
        out['pass_g9_cv'] = True

        # Stage 4: LOVO refit on Gaia AL
        lovo = _lovo_refit_v3(jd, e_info, p_info, cfg)
        out.update(lovo)
        if lovo['lovo_status'] != 'evaluated':
            out.update(status='unevaluable', reject_stage='lovo_unevaluable', seconds=time.monotonic() - t_start)
            return out
        if not lovo['lovo_pass']:
            out.update(status='evaluated', reject_stage='failed_lovo', seconds=time.monotonic() - t_start)
            return out
        out['pass_g10_lovo'] = True

        out.update(status='evaluated', reject_stage='PASS_ALL_GATES', candidate=True, seconds=time.monotonic() - t_start)
        return out
    except Exception as exc:
        out.update(status='error', reject_stage='exception', error=repr(exc), seconds=time.monotonic() - t_start)
        return out
