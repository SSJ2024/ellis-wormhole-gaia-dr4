"""Phase 19 multi-survey joint Ellis wormhole detector.

Key scientific & engineering fixes over locked Phase 18 (which remains untouched):
  1. Uses multi-survey `phase19_models` (OGLE I + KMTNet KMTC/KMTS/KMTA I +
     Gaia DR4 G + Gaia DR4 AL) with exact linear `(f_s, f_b)` blending and
     per-transit CCD projection fallback (fixing the 74-80% crash bug).
  2. Symmetric cross-seeded optimization for `ellis` <-> `point` AND
     `ellis_trend` <-> `point_trend` (eliminating Phase 18's asymmetric warm
     starts favoring `point_trend`).
  3. Physics-aware brightening/excursion gate (`peak_ratio_ground_min`,
     `peak_ratio_G_min`, default `1.008` / `1.005` instead of `1.02` / `1.01`)
     so blended moderate-`u0` Ellis wormholes (`u0 ~ 0.9-1.0`) with strong
     `dchi2` are not falsely dropped.
  4. Equal-complexity AND equal-freedom trend comparison:
     - `dchi2_joint(point -> ellis) >= delta_chi2_min` (FWER-controlled)
     - `dchi2_joint(point_trend -> ellis_trend) >= delta_chi2_min` (so real
       stellar drift does not asymmetrically handicap Ellis!)
     - Anti-dimming-drift safeguard: `BIC(point_trend) - BIC(ellis) >= comp_bic_min`
       AND `dchi2_joint(point_trend -> ellis) >= dchi2_pt_trend_raw_min` (default
       configurable & validated strictly on DEV split against `quad_drift`,
       `cubic_drift`, and `sin_spot`!).
  5. Cross-survey non-contradiction (`dchi2_ch >= channel_noncontra_min`) rather
     than demanding independent high `dchi2` from every individual lower-SNR or
     shorter-baseline channel on top of the joint FWER threshold.
  6. Strict zero-leakage 5-fold visit-balanced conditional Gaia AL CV + LOVO
     refit; errors/unevaluable never pass silently.
"""
from copy import copy
import math
from pathlib import Path
import time
import numpy as np
import pandas as pd

import phase16_identifiability as P16
import phase19_models as M

DEFAULT_CONFIG = dict(
    delta_chi2_ground_null_min=50.0,
    peak_ratio_ground_min=1.010,
    delta_chi2_G_null_min=9.0,
    peak_ratio_G_min=1.005,
    delta_chi2_AL_null_min=16.0,
    thetaE_min_mas=0.3,
    comp_bic_min=10.0,
    dchi2_pt_trend_raw_min=0.0,
    require_equal_freedom_trend=True,
    require_trend_bic_vs_const_ellis=True,
    channel_noncontra_min=-4.0,
    abs_red_chi2_ground_max=2.5,
    abs_red_chi2_G_max=2.5,
    abs_red_chi2_AL_max=2.5,
    wing_core_u_max=1.2,
    wing_lo_u=1.2,
    wing_hi_u=3.5,
    ground_single_night_del_min=0.0,
    lovo_al_null_min=9.0,
    lovo_joint_point_min=15.0,
    cv_folds=5,
    cv_eps=1e-9,
    cv_mode='bimodal',
    n_grid_seeds=5,
    max_nfev=150,
    fwer_alpha=0.01,
    fwer_floor=25.0,
    # If true, cross-survey trend check compares ellis_trend vs point_trend when point_trend beats ellis_const in raw chi2 by drift
    use_cross_seeding=True,
)


def compute_fwer_threshold(n_search, alpha=0.01, floor=25.0):
    n = max(int(n_search), 1)
    return float(max(float(floor), 2.0 * math.log(n / float(alpha))))


def _per_point_chi2_ground(jd, info, model_name):
    pr = M.predict_model_arrays(jd, info, model_name)
    parts_t, parts_n, parts_c = [], [], []
    for s in jd.streams:
        if not s.is_ground:
            continue
        r2 = ((s.f - pr['pred_flux'][s.name]) / s.sf) ** 2
        parts_t.append(s.t)
        parts_n.append(s.nights)
        parts_c.append(r2)
    return np.concatenate(parts_n), np.concatenate(parts_c), pr


def _wing_and_peak_stats(jd, ellis_info, cfg):
    pr = M.predict_model_arrays(jd, ellis_info, 'ellis')
    core_n = 0
    left_n = 0
    right_n = 0
    peak_ground = 1.0
    t0 = float(ellis_info['t0'])
    cmax = float(cfg['wing_core_u_max'])
    lo_u = float(cfg['wing_lo_u'])
    hi_u = float(cfg['wing_hi_u'])
    for s in jd.streams:
        u = pr['u_streams'][s.name]
        rat = pr['ratios'][s.name]
        if s.is_ground:
            core_n += int(np.sum(u < cmax))
            left_n += int(np.sum((s.t < t0) & (u >= lo_u) & (u <= hi_u)))
            right_n += int(np.sum((s.t > t0) & (u >= lo_u) & (u <= hi_u)))
            peak_ground = max(peak_ground, float(np.max(rat)))
    peak_g = float(np.max(pr['ratios'][jd.gaia_stream.name]))
    return dict(
        core_n=core_n,
        left_wing_n=left_n,
        right_wing_n=right_n,
        peak_ratio_ground=peak_ground,
        peak_ratio_G=peak_g,
        wing_ok=bool(core_n >= 1 and left_n >= 1 and right_n >= 1),
    )


def score_cv_tab(tab, eps=1e-9, mode='bimodal'):
    comps = ('null', 'point', 'point_trend', 'smooth')
    if tab is None or len(tab) == 0:
        raise ValueError('empty CV table')
    req_sq = {'visit', 'ellis_sq_pull', *(f'{c}_sq_pull' for c in comps)}
    if not req_sq.issubset(tab.columns):
        raise ValueError(f'missing CV columns: {sorted(req_sq - set(tab.columns))}')
    num_sq = ['ellis_sq_pull', *(f'{c}_sq_pull' for c in comps)]
    if not np.isfinite(tab[num_sq].to_numpy(dtype=float)).all():
        raise ValueError('nonfinite CV squared pull')
    use_mix = (mode == 'bimodal') and ('ellis_mix_nll' in tab.columns)
    if use_mix:
        mix_cols = ['ellis_mix_nll', 'point_mix_nll', 'point_trend_mix_nll']
        if not np.isfinite(tab[mix_cols].to_numpy(dtype=float)).all():
            raise ValueError('nonfinite CV mixture NLL')
    # Verify any saved mixture columns match branch columns if present
    from scipy.special import logsumexp
    for m in ('ellis', 'point', 'point_trend'):
        if all(c in tab.columns for c in (f'{m}_mix_nll', f'{m}_opp_sq_pull', f'{m}_w0', f'{m}_w1')):
            w0 = tab[f'{m}_w0'].to_numpy(dtype=float)
            w1 = tab[f'{m}_w1'].to_numpy(dtype=float)
            if not (np.all(np.isfinite(w0)) and np.all(np.isfinite(w1)) and np.allclose(w0 + w1, 1.0, atol=1e-6)):
                raise ValueError(f'invalid CV mixture weights for {m}')
            recomputed = np.zeros(len(tab), dtype=float)
            vis = tab['visit'].to_numpy()
            sq0 = tab[f'{m}_sq_pull'].to_numpy(dtype=float)
            sq1 = tab[f'{m}_opp_sq_pull'].to_numpy(dtype=float)
            for v in np.unique(vis):
                sel = vis == v
                wv0 = max(float(w0[sel][0]), 1e-300)
                wv1 = max(float(w1[sel][0]), 1e-300)
                if wv1 <= 1e-15:
                    recomputed[sel] = float(np.mean(sq0[sel]))
                else:
                    l0 = math.log(wv0) - 0.5 * float(np.sum(sq0[sel]))
                    l1 = math.log(wv1) - 0.5 * float(np.sum(sq1[sel]))
                    recomputed[sel] = -2.0 * float(logsumexp([l0, l1])) / float(sel.sum())
            saved = tab[f'{m}_mix_nll'].to_numpy(dtype=float)
            # Stored per-transit equals visit-level mean NLL across that visit
            if not np.allclose(recomputed, saved, rtol=1e-6, atol=1e-6):
                raise ValueError(f'CV mixture NLL mismatch for {m}')

    out = {}
    all_ok = True
    e_col = 'ellis_mix_nll' if use_mix else 'ellis_sq_pull'
    for c in comps:
        c_col = (f'{c}_mix_nll' if (use_mix and c in ('point', 'point_trend')) else f'{c}_sq_pull')
        z = tab.assign(gap=tab[c_col] - tab[e_col]).groupby('visit').gap.mean()
        if len(z) < 3:
            raise ValueError('insufficient visits in CV table')
        g = float(z.sum())
        w = float(g - z.max())
        ok = bool(g > eps and w > eps)
        all_ok = all_ok and ok
        out[f'cv_{c}_visit_gap'] = g
        out[f'cv_{c}_delete_best_gap'] = w
        out[f'cv_{c}_pos_visits'] = int((z > 0).sum())
        out[f'cv_{c}_neg_visits'] = int((z < 0).sum())
        out[f'cv_{c}_pass'] = ok
        # Always log single-mode stats alongside for complete transparency
        zs = tab.assign(gap=tab[f'{c}_sq_pull'] - tab['ellis_sq_pull']).groupby('visit').gap.mean()
        out[f'cv_{c}_single_visit_gap'] = float(zs.sum())
        out[f'cv_{c}_single_delete_best_gap'] = float(zs.sum() - zs.max())
    out['cv_mode'] = 'bimodal' if use_mix else 'single'
    out['cv_all_pass'] = bool(all_ok)
    return out


def _branch_mix_stats(jd_w, mask, obs, sig, i0, p0, i1, p1, mname, trend_deg=0):
    """Exact visit-level Boltzmann-weighted discrete-sign (±u0) predictive NLL (zero leakage)."""
    from scipy.special import logsumexp
    pr0 = M.predict_al_heldout(jd_w, i0, p0, mname, ~mask)
    sq0 = ((obs - pr0) / sig) ** 2
    if i1 is None or (np.sign(i0['u0']) == np.sign(i1['u0'])):
        return pr0, sq0, pr0, sq0, np.ones_like(obs), np.zeros_like(obs), sq0
    pr1 = M.predict_al_heldout(jd_w, i1, p1, mname, ~mask)
    sq1 = ((obs - pr1) / sig) ** 2
    # Ensure i0 is the lower-chi2 (MAP) branch
    if i1['chi2'] < i0['chi2']:
        i0, p0, pr0, sq0, i1, p1, pr1, sq1 = i1, p1, pr1, sq1, i0, p0, pr0, sq0
    lw = np.array([-0.5 * float(i0['chi2']), -0.5 * float(i1['chi2'])], dtype=float)
    lw -= float(logsumexp(lw))
    w0_val, w1_val = float(math.exp(lw[0])), float(math.exp(lw[1]))
    vis = jd_w.visit[~mask]
    mix_nll = np.zeros_like(obs)
    for v in np.unique(vis):
        sel = vis == v
        if w1_val <= 1e-15:
            mix_nll[sel] = float(np.mean(sq0[sel]))
        else:
            l0 = math.log(max(w0_val, 1e-300)) - 0.5 * float(np.sum(sq0[sel]))
            l1 = math.log(max(w1_val, 1e-300)) - 0.5 * float(np.sum(sq1[sel]))
            mix_nll[sel] = -2.0 * float(logsumexp([l0, l1])) / float(sel.sum())
    return pr0, sq0, pr1, sq1, np.full_like(obs, w0_val), np.full_like(obs, w1_val), mix_nll


def conditional_al_cv(jd, cfg=None, full_ellis=None, full_point=None):
    """Zero-leakage K-fold visit-balanced conditional Gaia AL CV.

    All ground (OGLE + KMTNet) and Gaia G photometry are conditioned on; each
    fold passes ONLY training-fold Gaia AL values (`wa[mask].copy()`) to every
    fitter. Held-out AL never enters grid ranking, warm starts, optimization,
    nuisance projection, or thetaE.

    Evaluates the discrete mirror branch (`-u0`) symmetrically for `ellis`,
    `point`, and `point_trend` using ONLY training-fold chi2 Boltzmann weights,
    preventing single-mode noise-driven chirality flips when the peak visit is
    held out while preserving identical rules for every model.
    """
    cfg = {**DEFAULT_CONFIG, **(cfg or {})}
    uniq = np.sort(np.unique(jd.visit))
    nf = min(int(cfg['cv_folds']), len(uniq))
    if nf < 3:
        raise ValueError('insufficient visits for conditional AL CV')
    gidx = np.searchsorted(uniq, jd.visit)
    raw_swa = jd.swa.copy()
    jd_w = copy(jd)
    jd_w.swa = raw_swa * P16.visit_weights(jd.visit)
    jd_w.Xw = jd_w.X / jd_w.swa[:, None]
    jd_w.U = np.linalg.svd(jd_w.Xw, full_matrices=False)[0]
    proj = M._ccd_projection_joint(jd_w)

    tabs = []
    params = []
    for k in range(nf):
        mask = (gidx % nf) != k
        if len(np.unique(jd.visit[mask])) < 3 or not (~mask).any():
            raise ValueError(f'insufficient visits in fold {k}')
        ag = M.subset_al_geometry(jd_w, mask)
        if ag is None:
            raise ValueError(f'rank-deficient training fold {k}')
        tw = jd_w.wa[mask].copy()
        pos_null = np.linalg.lstsq(ag['Xw'], tw / ag['swa'], rcond=None)[0]
        pred_null = jd_w.X[~mask] @ pos_null

        e_info, e_pos = M.fit_physical(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=120, n_grid_seeds=3)
        p_info, p_pos = M.fit_physical(jd_w, 'point', train_al_mask=mask, train_al_override=tw, max_nfev=120, n_grid_seeds=3)
        # Symmetric cross-seeding using ONLY training-fold fits (zero leakage!)
        if cfg['use_cross_seeding']:
            e_info2, e_pos2 = M.fit_physical(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, warm_starts=[p_info], max_nfev=100, n_grid_seeds=0)
            if e_info2['chi2'] < e_info['chi2']:
                e_info, e_pos = e_info2, e_pos2
            p_info2, p_pos2 = M.fit_physical(jd_w, 'point', train_al_mask=mask, train_al_override=tw, warm_starts=[e_info], max_nfev=100, n_grid_seeds=0)
            if p_info2['chi2'] < p_info['chi2']:
                p_info, p_pos = p_info2, p_pos2

        pt_info, pt_pos = M.fit_physical(
            jd_w, 'point', train_al_mask=mask, train_al_override=tw, trend_deg=2,
            warm_starts=[p_info, e_info], max_nfev=130, n_grid_seeds=2, al_only_seeds=True,
        )
        # Opposite-chirality branch (`-u0`) fit symmetrically for all 3 lensing models
        e_opp_ws = dict(t0=e_info['t0'], tE=e_info['tE'], u0=-e_info['u0'], phi=e_info['phi'], piE=e_info['piE'], frac_G=e_info['frac_G'])
        p_opp_ws = dict(t0=p_info['t0'], tE=p_info['tE'], u0=-p_info['u0'], phi=p_info['phi'], piE=p_info['piE'], frac_G=p_info['frac_G'])
        pt_opp_ws = dict(t0=pt_info['t0'], tE=pt_info['tE'], u0=-pt_info['u0'], phi=pt_info['phi'], piE=pt_info['piE'], frac_G=pt_info['frac_G'])
        e_opp, ep_opp = M.fit_physical(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, warm_starts=[e_opp_ws], max_nfev=100, n_grid_seeds=0)
        p_opp, pp_opp = M.fit_physical(jd_w, 'point', train_al_mask=mask, train_al_override=tw, warm_starts=[p_opp_ws], max_nfev=100, n_grid_seeds=0)
        pt_opp, ptp_opp = M.fit_physical(jd_w, 'point', train_al_mask=mask, train_al_override=tw, trend_deg=2, warm_starts=[pt_opp_ws], max_nfev=100, n_grid_seeds=0)

        sm_info, sm_pred_all = M.fit_smooth_bump_dip_tied(jd_w, train_al_mask=mask, train_al_override=tw, projection=proj)
        pred_sm = sm_pred_all[~mask]

        obs = jd_w.wa[~mask]
        sig = raw_swa[~mask]
        e_pack = _branch_mix_stats(jd_w, mask, obs, sig, e_info, e_pos, e_opp, ep_opp, 'ellis')
        p_pack = _branch_mix_stats(jd_w, mask, obs, sig, p_info, p_pos, p_opp, pp_opp, 'point')
        pt_pack = _branch_mix_stats(jd_w, mask, obs, sig, pt_info, pt_pos, pt_opp, ptp_opp, 'point', trend_deg=2)

        t = pd.DataFrame(dict(
            transit_id=jd_w.transit_id[~mask],
            visit=jd_w.visit[~mask],
            fold=int(k),
            observed_al=obs,
            sigma_al=sig,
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
            fold=int(k), n_train=int(mask.sum()), n_test=int((~mask).sum()),
            ellis_chi2=e_info['chi2'], ellis_opp_chi2=e_opp['chi2'],
            ellis_t0=e_info['t0'], ellis_tE=e_info['tE'], ellis_u0=e_info['u0'], ellis_thetaE=e_info['thetaE'], ellis_piE=e_info['piE'],
            point_chi2=p_info['chi2'], point_opp_chi2=p_opp['chi2'],
            point_t0=p_info['t0'], point_tE=p_info['tE'], point_u0=p_info['u0'], point_thetaE=p_info['thetaE'], point_piE=p_info['piE'],
            pt_trend_chi2=pt_info['chi2'], pt_trend_opp_chi2=pt_opp['chi2'],
            pt_trend_t0=pt_info['t0'], pt_trend_tE=pt_info['tE'], pt_trend_u0=pt_info['u0'], pt_trend_thetaE=pt_info['thetaE'], pt_trend_piE=pt_info['piE'],
            smooth_t0=sm_info['t0'], smooth_width=sm_info['width'], smooth_lag=sm_info['lag'],
        ))
    tab = pd.concat(tabs, ignore_index=True)
    if len(tab) != len(jd.ta) or not pd.Series(tab.transit_id).is_unique:
        raise ValueError('CV prediction table coverage mismatch')
    cv_mode = str(cfg.get('cv_mode', 'bimodal'))
    sc = score_cv_tab(tab, eps=float(cfg['cv_eps']), mode=cv_mode)
    sc['cv_folds'] = int(nf)
    return sc, tab, pd.DataFrame(params)


def _lovo_refit(jd, ellis_info, point_info, cfg):
    pr_e = M.predict_model_arrays(jd, ellis_info, 'ellis')
    pr_p = M.predict_model_arrays(jd, point_info, 'point')
    pos_e = np.array([ellis_info[f'pos{i}'] for i in range(5)], dtype=float)
    pos_p = np.array([point_info[f'pos{i}'] for i in range(5)], dtype=float)
    r_e = ((jd.wa - (jd.X @ pos_e + pr_e['shift_al'])) / jd.swa) ** 2
    r_p = ((jd.wa - (jd.X @ pos_p + pr_p['shift_al'])) / jd.swa) ** 2
    vgap = pd.Series(r_p - r_e).groupby(jd.visit).sum()
    top_visit = int(vgap.idxmax())
    keep = jd.visit != top_visit
    if int(keep.sum()) < 15 or np.linalg.matrix_rank(jd.X[keep]) < 5:
        return dict(lovo_status='unevaluable', lovo_top_visit=top_visit, lovo_pass=False)
    jd_sub = copy(jd)
    jd_sub.ta = jd.ta[keep]
    jd_sub.wa = jd.wa[keep]
    jd_sub.swa = jd.swa[keep]
    jd_sub.ae = jd.ae[keep]
    jd_sub.an = jd.an[keep]
    jd_sub.sin_a = jd.sin_a[keep]
    jd_sub.cos_a = jd.cos_a[keep]
    jd_sub.psi = jd.psi[keep]
    jd_sub.X = jd.X[keep]
    jd_sub.Xw = jd_sub.X / jd_sub.swa[:, None]
    jd_sub.U = np.linalg.svd(jd_sub.Xw, full_matrices=False)[0]
    jd_sub.visit = jd.visit[keep]
    jd_sub.transit_id = jd.transit_id[keep]
    n_sub = M.null_fit(jd_sub)
    e_sub, _ = M.fit_physical(jd_sub, 'ellis', warm_starts=[ellis_info, point_info], max_nfev=120, n_grid_seeds=2)
    p_sub, _ = M.fit_physical(jd_sub, 'point', warm_starts=[point_info, ellis_info], max_nfev=120, n_grid_seeds=2)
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


def screen_joint(jd, delta_chi2_min=25.0, cfg=None, evidence_dir=None, run_stage2_always=False):
    """Run the Phase 19 multi-survey joint Ellis wormhole detector on one JointData object."""
    cfg = {**DEFAULT_CONFIG, **(cfg or {})}
    t_start = time.monotonic()
    n_ground = sum(len(s.t) for s in jd.streams if s.is_ground)
    n_kmt = sum(len(s.t) for s in jd.streams if s.survey == 'KMTNet')
    n_ogle = sum(len(s.t) for s in jd.streams if s.survey == 'OGLE')
    out = dict(
        source_id=jd.source_id,
        event=jd.event,
        n_streams=int(jd.n_streams),
        n_ogle=int(n_ogle),
        n_kmt=int(n_kmt),
        n_ground=int(n_ground),
        n_G=int(len(jd.gaia_stream.t)),
        n_AL=int(len(jd.ta)),
        n_visits=int(len(np.unique(jd.visit))),
        delta_chi2_min=float(delta_chi2_min),
        status='error',
        reject_stage='',
        candidate=False,
        near_miss=False,
    )
    try:
        nul = M.null_fit(jd)
        out.update(
            null_chi2_ground=nul['chi2_ground'], null_chi2_I=nul['chi2_I'],
            null_chi2_G=nul['chi2_G'], null_chi2_AL=nul['chi2_AL'],
            null_chi2=nul['chi2'], null_bic=nul['bic'],
        )
        # Stage 1: strictly symmetric full-data joint Ellis and Point-lens fits
        ng = int(cfg['n_grid_seeds'])
        mn = int(cfg['max_nfev'])
        e_info, e_pos, e_res = M.fit_physical(jd, 'ellis', max_nfev=mn, n_grid_seeds=ng, return_residuals=True)
        p_info, p_pos, p_res = M.fit_physical(jd, 'point', max_nfev=mn, n_grid_seeds=ng, return_residuals=True)
        if cfg['use_cross_seeding']:
            e2, ep2, er2 = M.fit_physical(jd, 'ellis', warm_starts=[p_info], max_nfev=120, n_grid_seeds=0, return_residuals=True)
            if e2['chi2'] < e_info['chi2']:
                e_info, e_pos, e_res = e2, ep2, er2
            p2, pp2, pr2 = M.fit_physical(jd, 'point', warm_starts=[e_info], max_nfev=120, n_grid_seeds=0, return_residuals=True)
            if p2['chi2'] < p_info['chi2']:
                p_info, p_pos, p_res = p2, pp2, pr2

        dchi_grd_null = float(nul['chi2_ground'] - e_info['chi2_ground'])
        dchi_I_null = float(nul['chi2_I'] - e_info['chi2_I'])
        dchi_G_null = float(nul['chi2_G'] - e_info['chi2_G'])
        dchi_AL_null = float(nul['chi2_AL'] - e_info['chi2_AL'])
        dchi_joint_pt = float(p_info['chi2'] - e_info['chi2'])
        dchi_grd_pt = float(p_info['chi2_ground'] - e_info['chi2_ground'])
        dchi_g_pt = float(p_info['chi2_G'] - e_info['chi2_G'])
        dchi_al_pt = float(p_info['chi2_AL'] - e_info['chi2_AL'])
        dchi_kmt_pt = float(p_info['chi2_KMT'] - e_info['chi2_KMT']) if n_kmt > 0 else float('nan')
        wc = _wing_and_peak_stats(jd, e_info, cfg)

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
            dchi2_ground_null=dchi_grd_null, dchi2_I_null=dchi_I_null,
            dchi2_G_null=dchi_G_null, dchi2_AL_null=dchi_AL_null,
            dchi2_joint_point=dchi_joint_pt,
            dchi2_ground_point=dchi_grd_pt, dchi2_G_point=dchi_g_pt,
            dchi2_AL_point=dchi_al_pt, dchi2_KMT_point=dchi_kmt_pt,
            red_chi2_ground=float(e_info['chi2_ground'] / max(n_ground, 1)),
            red_chi2_I=float(e_info['chi2_I'] / max(n_ogle, 1)),
            red_chi2_G=float(e_info['chi2_G'] / max(len(jd.gaia_stream.t), 1)),
            red_chi2_AL=float(e_info['chi2_AL'] / max(len(jd.ta), 1)),
            **{f'wing_{k}': v for k, v in wc.items()},
        )

        # Gate 1: Ground photometric detection (OGLE + KMTNet combined)
        g1 = bool(dchi_grd_null >= float(cfg['delta_chi2_ground_null_min']) and wc['peak_ratio_ground'] >= float(cfg['peak_ratio_ground_min']))
        # Gate 2: Gaia G brightening confirmation
        g2 = bool(dchi_G_null >= float(cfg['delta_chi2_G_null_min']) and wc['peak_ratio_G'] >= float(cfg['peak_ratio_G_min']))
        # Gate 3: Gaia AL astrometric wobble confirmation
        g3 = bool(dchi_AL_null >= float(cfg['delta_chi2_AL_null_min']) and e_info['thetaE'] >= float(cfg['thetaE_min_mas']))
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
        if not (
            out['red_chi2_ground'] <= float(cfg['abs_red_chi2_ground_max'])
            and out['red_chi2_G'] <= float(cfg['abs_red_chi2_G_max'])
            and out['red_chi2_AL'] <= float(cfg['abs_red_chi2_AL_max'])
        ):
            out.update(status='evaluated', reject_stage='failed_abs_chi2', seconds=time.monotonic() - t_start)
            return out
        if not wc['wing_ok']:
            out.update(status='evaluated', reject_stage='failed_wing_coverage', seconds=time.monotonic() - t_start)
            return out

        # Stage 2a: Symmetric trend-baseline models (`point_trend` AND `ellis_trend`)
        pt_info, _ = M.fit_physical(
            jd, 'point', trend_deg=2, warm_starts=[p_info, e_info],
            max_nfev=mn, n_grid_seeds=3, al_only_seeds=True,
        )
        et_info, _ = M.fit_physical(
            jd, 'ellis', trend_deg=2, warm_starts=[e_info, pt_info, p_info],
            max_nfev=mn, n_grid_seeds=2, al_only_seeds=True,
        )
        if cfg['use_cross_seeding']:
            pt2, _ = M.fit_physical(jd, 'point', trend_deg=2, warm_starts=[et_info], max_nfev=120, n_grid_seeds=0)
            if pt2['chi2'] < pt_info['chi2']:
                pt_info = pt2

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

        # Equal-freedom Ellis+trend vs Point+trend check (eliminates drift asymmetry!)
        if cfg['require_equal_freedom_trend'] and dchi_pt_vs_et < float(delta_chi2_min):
            out.update(status='evaluated', reject_stage='failed_point_trend_equal', seconds=time.monotonic() - t_start)
            return out
        # Constant-Ellis vs Point+trend safeguard (prevents drifting point lens beating constant Ellis)
        if cfg['require_trend_bic_vs_const_ellis'] and not (
            dbic_pt_vs_e >= float(cfg['comp_bic_min']) and dchi_pt_vs_e >= float(cfg['dchi2_pt_trend_raw_min'])
        ):
            out.update(status='evaluated', reject_stage='failed_point_trend_bic', seconds=time.monotonic() - t_start)
            return out

        # Cross-survey non-contradiction (joint dchi2 already enforces FWER significance!)
        nc_min = float(cfg['channel_noncontra_min'])
        if not (
            dchi_grd_pt >= nc_min and dchi_g_pt >= nc_min and dchi_al_pt >= nc_min
            and dchi_grd_pttr_eq >= nc_min and dchi_g_pttr_eq >= nc_min and dchi_al_pttr_eq >= nc_min
            and (n_kmt == 0 or (dchi_kmt_pt >= nc_min and dchi_kmt_pttr_eq >= nc_min))
        ):
            out.update(status='evaluated', reject_stage='failed_channel_noncontradiction', seconds=time.monotonic() - t_start)
            return out

        # Stage 2b: Ground single-night deletion robustness (combined OGLE + KMTNet)
        nights_e, ci_e, _ = _per_point_chi2_ground(jd, e_info, 'ellis')
        _, ci_pt, _ = _per_point_chi2_ground(jd, pt_info, 'point')
        night_gap = pd.Series(ci_pt - ci_e).groupby(nights_e).sum()
        del_night_gap = float(night_gap.sum() - night_gap.max())
        # Also equal-freedom night deletion
        _, ci_et, _ = _per_point_chi2_ground(jd, et_info, 'ellis')
        night_gap_eq = pd.Series(ci_pt - ci_et).groupby(nights_e).sum()
        del_night_gap_eq = float(night_gap_eq.sum() - night_gap_eq.max())
        out['ground_delete_best_night_gap'] = del_night_gap
        out['ground_delete_best_night_gap_eq'] = del_night_gap_eq
        out['ground_top_night'] = int(night_gap_eq.idxmax())
        if not (del_night_gap_eq > float(cfg['ground_single_night_del_min'])):
            out.update(status='evaluated', reject_stage='failed_ground_single_night', seconds=time.monotonic() - t_start)
            return out

        # Stage 2c: Remaining full-sample competitors
        pfa, _ = M.fit_physical(jd, 'point', free_al_frac=True, warm_starts=[p_info, e_info], max_nfev=130, n_grid_seeds=1)
        sk2, _ = M.fit_physical(jd, 'point', scan_k=2, warm_starts=[p_info, e_info], max_nfev=130, n_grid_seeds=1)
        sk3, _ = M.fit_physical(jd, 'point', scan_k=3, warm_starts=[p_info, e_info], max_nfev=130, n_grid_seeds=1)
        sm_info, _ = M.fit_smooth_bump_dip_tied(jd)
        sp_info = M.fit_spline_null(jd)
        dp_info = M.fit_double_point_proxy(jd, p_info, p_res)
        po_info = M.fit_point_plus_orbit(jd, p_info)

        comps = [
            ('point_free_al', pfa),
            ('point_scan_k2', sk2),
            ('point_scan_k3', sk3),
            ('smooth_bump_dip_tied', sm_info),
            ('spline_null', sp_info),
            ('double_point_proxy', dp_info),
            ('point_plus_orbit', po_info),
        ]
        # Compare against best Ellis BIC (const baseline ellis, or ellis_trend if drift strongly improves ellis!)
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

        # Stage 3: Zero-leakage 5-fold visit-balanced conditional Gaia AL CV
        cv_sc, cv_tab, cv_pars = conditional_al_cv(jd, cfg=cfg, full_ellis=e_info, full_point=p_info)
        out.update(cv_sc)
        if evidence_dir is not None:
            ep = Path(evidence_dir)
            ep.mkdir(parents=True, exist_ok=True)
            cv_tab.to_csv(ep / 'p19_cv_predictions.csv', index=False)
            cv_pars.to_csv(ep / 'p19_fold_parameters.csv', index=False)
            vg = cv_tab.assign(
                null_gap=cv_tab.null_sq_pull - cv_tab.ellis_sq_pull,
                point_gap=cv_tab.point_sq_pull - cv_tab.ellis_sq_pull,
                point_trend_gap=cv_tab.point_trend_sq_pull - cv_tab.ellis_sq_pull,
                smooth_gap=cv_tab.smooth_sq_pull - cv_tab.ellis_sq_pull,
            ).groupby('visit')[['null_gap', 'point_gap', 'point_trend_gap', 'smooth_gap']].mean()
            vg.to_csv(ep / 'p19_visit_gaps.csv')

        if not cv_sc['cv_all_pass']:
            for cname in ('null', 'point', 'point_trend', 'smooth'):
                if not cv_sc[f'cv_{cname}_pass']:
                    out.update(status='evaluated', reject_stage=f'failed_cv_{cname}', seconds=time.monotonic() - t_start)
                    return out

        # Stage 4: LOVO refit on Gaia AL
        lovo = _lovo_refit(jd, e_info, p_info, cfg)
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
