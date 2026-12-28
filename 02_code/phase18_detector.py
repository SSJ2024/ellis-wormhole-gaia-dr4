"""Phase 18 locked joint OGLE-IV + Gaia DR4 Ellis wormhole detector.

Requires BOTH photometric brightening (OGLE I + Gaia G) AND astrometric
wobble/centroid deflection (Gaia AL), and demands positive joint + per-channel
Ellis preference over point-lens, trend-baseline point-lens, free-AL-blend point,
scan harmonics (k=2,3), tied smooth bump+dip, cubic B-spline, double-point
binary proxy, and point+astrometric-orbit competitors, plus OGLE single-night
deletion robustness, wing sampling, zero-leakage 5-fold visit-balanced
conditional Gaia AL CV, and leave-one-visit-out (LOVO) refitting.

Strict cascading AND gate: never promotes a rejection; errors/unevaluable never
pass silently.
"""
from copy import copy
import math
from pathlib import Path
import time
import numpy as np
import pandas as pd

import lens
import phase8_detector as P8
import phase16_identifiability as P16
import phase18_models as M

# Pre-registered Phase 18 thresholds (must match 03_validation/phase18/PROTOCOL.md)
DELTA_CHI2_I_NULL_MIN = 50.0
PEAK_RATIO_I_MIN = 1.02
DELTA_CHI2_G_NULL_MIN = 9.0
PEAK_RATIO_G_MIN = 1.01
DELTA_CHI2_AL_NULL_MIN = 16.0
THETA_E_MIN_MAS = 0.3
COMP_BIC_MIN = 10.0
CHANNEL_DELTA_I_PT_MIN = 5.0
CHANNEL_DELTA_G_PT_MIN = -4.0
CHANNEL_DELTA_AL_PT_MIN = 3.0
ABS_REDUCED_CHI2_MAX = 2.5
LOVO_AL_NULL_MIN = 9.0
LOVO_JOINT_POINT_MIN = 15.0
OGLE_SINGLE_NIGHT_DEL_MIN = 0.0
WING_CORE_U_MAX = 1.2
WING_LO_U = 1.2
WING_HI_U = 3.5
CV_FOLDS = 5
EPS = 1e-9


def compute_fwer_threshold(n_search, alpha=0.01):
    """Bonferroni/FWER chi2 threshold for `n_search` searched events at family-wise alpha."""
    n = max(int(n_search), 1)
    return float(max(25.0, 2.0 * math.log(n / float(alpha))))


def _per_point_chi2_i(jd, info, model_name, trend_deg=0):
    bm_i, _, _, ui, _, _ = M.predict_model_arrays(jd, info, model_name)
    if trend_deg == 2:
        tb = jd.trend_i
        co = np.array([info['base_I'], info['trend_I_1'], info['trend_I_2']], dtype=float)
        pred = co[0] * bm_i + tb @ co[1:]
    else:
        pred = info['base_I'] * bm_i
    return ((jd.fi - pred) / jd.sfi) ** 2, bm_i, ui


def _wing_coverage(jd, ellis_info):
    bm_i, bm_g, _, ui, _, _ = M.predict_model_arrays(jd, ellis_info, 'ellis')
    core_n = int(np.sum(ui < WING_CORE_U_MAX))
    left_wing_n = int(np.sum((jd.ti < ellis_info['t0']) & (ui >= WING_LO_U) & (ui <= WING_HI_U)))
    right_wing_n = int(np.sum((jd.ti > ellis_info['t0']) & (ui >= WING_LO_U) & (ui <= WING_HI_U)))
    peak_i = float(np.max(bm_i))
    peak_g = float(np.max(bm_g))
    ok = bool(core_n >= 1 and left_wing_n >= 1 and right_wing_n >= 1)
    return dict(
        core_n=core_n, left_wing_n=left_wing_n, right_wing_n=right_wing_n,
        peak_ratio_I=peak_i, peak_ratio_G=peak_g, wing_ok=ok,
    )


def score_cv_tab(tab, eps=EPS):
    """Equal-visit mean squared-pull gap & delete-best-visit gap for all 4 comparators."""
    comps = ('null', 'point', 'point_trend', 'smooth')
    if tab is None or len(tab) == 0:
        raise ValueError('empty CV table')
    req = {'visit', 'ellis_sq_pull', *(f'{c}_sq_pull' for c in comps)}
    if not req.issubset(tab.columns):
        raise ValueError(f'missing CV columns: {sorted(req - set(tab.columns))}')
    num_cols = ['ellis_sq_pull', *(f'{c}_sq_pull' for c in comps)]
    if not np.isfinite(tab[num_cols].to_numpy(dtype=float)).all():
        raise ValueError('nonfinite CV squared pull')
    out = {}
    all_ok = True
    for c in comps:
        z = tab.assign(gap=tab[f'{c}_sq_pull'] - tab['ellis_sq_pull']).groupby('visit').gap.mean()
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
    out['cv_all_pass'] = bool(all_ok)
    return out


def conditional_al_cv(jd, n_folds=CV_FOLDS, full_ellis=None, full_point=None):
    """Zero-leakage K-fold visit-balanced conditional Gaia AL cross-validation.

    All OGLE I and Gaia G are conditioned on; each fold passes ONLY training-fold
    Gaia AL values (`wa[mask].copy()`) to every model fitter. Held-out AL never
    enters grid ranking, warm starting, optimization, nuisance projection, or thetaE.
    """
    uniq = np.sort(np.unique(jd.visit))
    nf = min(int(n_folds), len(uniq))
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
        # Null model on training AL only
        pos_null = np.linalg.lstsq(ag['Xw'], tw / ag['swa'], rcond=None)[0]
        pred_null = jd_w.X[~mask] @ pos_null
        # Independent training-AL-only fits (NO full-sample AL warm starts!)
        e_info, e_pos = M.fit_physical(jd_w, 'ellis', train_al_mask=mask, train_al_override=tw, max_nfev=120, n_grid_seeds=2)
        p_info, p_pos = M.fit_physical(jd_w, 'point', train_al_mask=mask, train_al_override=tw, max_nfev=120, n_grid_seeds=2)
        pt_info, pt_pos = M.fit_physical(
            jd_w, 'point', train_al_mask=mask, train_al_override=tw, trend_deg=2,
            warm_starts=[p_info, e_info], max_nfev=130, n_grid_seeds=2, al_only_seeds=True,
        )
        sm_info, sm_pred_all = M.fit_smooth_bump_dip_tied(jd_w, train_al_mask=mask, train_al_override=tw, projection=proj)

        pred_e = M.predict_al_heldout(jd_w, e_info, e_pos, 'ellis', ~mask)
        pred_p = M.predict_al_heldout(jd_w, p_info, p_pos, 'point', ~mask)
        pred_pt = M.predict_al_heldout(jd_w, pt_info, pt_pos, 'point', ~mask)
        pred_sm = sm_pred_all[~mask]

        obs = jd_w.wa[~mask]
        sig = raw_swa[~mask]
        t = pd.DataFrame(dict(
            transit_id=jd_w.transit_id[~mask],
            visit=jd_w.visit[~mask],
            fold=int(k),
            observed_al=obs,
            sigma_al=sig,
            null_pred_al=pred_null,
            ellis_pred_al=pred_e,
            point_pred_al=pred_p,
            point_trend_pred_al=pred_pt,
            smooth_pred_al=pred_sm,
        ))
        for name in ('null', 'ellis', 'point', 'point_trend', 'smooth'):
            t[f'{name}_sq_pull'] = ((obs - t[f'{name}_pred_al']) / sig) ** 2
        tabs.append(t)
        params.append(dict(
            fold=int(k), n_train=int(mask.sum()), n_test=int((~mask).sum()),
            ellis_t0=e_info['t0'], ellis_tE=e_info['tE'], ellis_u0=e_info['u0'], ellis_thetaE=e_info['thetaE'], ellis_piE=e_info['piE'],
            point_t0=p_info['t0'], point_tE=p_info['tE'], point_u0=p_info['u0'], point_thetaE=p_info['thetaE'], point_piE=p_info['piE'],
            pt_trend_t0=pt_info['t0'], pt_trend_tE=pt_info['tE'], pt_trend_u0=pt_info['u0'], pt_trend_thetaE=pt_info['thetaE'], pt_trend_piE=pt_info['piE'],
            smooth_t0=sm_info['t0'], smooth_width=sm_info['width'], smooth_lag=sm_info['lag'],
        ))
    tab = pd.concat(tabs, ignore_index=True)
    if len(tab) != len(jd.ta) or not pd.Series(tab.transit_id).is_unique:
        raise ValueError('CV prediction table coverage mismatch')
    sc = score_cv_tab(tab)
    sc['cv_folds'] = int(nf)
    return sc, tab, pd.DataFrame(params)


def _lovo_refit(jd, ellis_info, point_info):
    """Drop the single Gaia visit contributing most to AL (point - ellis) and refit."""
    _, _, sh_e, _, _, _ = M.predict_model_arrays(jd, ellis_info, 'ellis')
    _, _, sh_p, _, _, _ = M.predict_model_arrays(jd, point_info, 'point')
    pos_e = np.array([ellis_info[f'pos{i}'] for i in range(5)], dtype=float)
    pos_p = np.array([point_info[f'pos{i}'] for i in range(5)], dtype=float)
    r_e = ((jd.wa - (jd.X @ pos_e + sh_e)) / jd.swa) ** 2
    r_p = ((jd.wa - (jd.X @ pos_p + sh_p)) / jd.swa) ** 2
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
    e_sub, _ = M.fit_physical(jd_sub, 'ellis', warm_starts=[ellis_info], max_nfev=120, n_grid_seeds=1)
    p_sub, _ = M.fit_physical(jd_sub, 'point', warm_starts=[point_info], max_nfev=120, n_grid_seeds=1)
    al_imp = float(n_sub['chi2_AL'] - e_sub['chi2_AL'])
    j_delta = float(p_sub['chi2'] - e_sub['chi2'])
    ok = bool(al_imp >= LOVO_AL_NULL_MIN and j_delta >= LOVO_JOINT_POINT_MIN)
    return dict(
        lovo_status='evaluated',
        lovo_top_visit=top_visit,
        lovo_al_improvement=al_imp,
        lovo_joint_delta_point=j_delta,
        lovo_ellis_thetaE=float(e_sub['thetaE']),
        lovo_pass=ok,
    )


def screen_joint(jd, delta_chi2_min=25.0, evidence_dir=None):
    """Run the locked Phase 18 joint OGLE+Gaia Ellis detector on one JointData object."""
    t_start = time.monotonic()
    out = dict(
        source_id=jd.source_id,
        event=jd.event,
        n_I=int(len(jd.ti)),
        n_G=int(len(jd.tg)),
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
            null_chi2_I=nul['chi2_I'], null_chi2_G=nul['chi2_G'],
            null_chi2_AL=nul['chi2_AL'], null_chi2=nul['chi2'], null_bic=nul['bic'],
        )
        # Stage 1: symmetric full-data joint Ellis and Point-lens fits
        e_info, e_pos, e_res = M.fit_physical(jd, 'ellis', max_nfev=150, n_grid_seeds=3, return_residuals=True)
        p_info, p_pos, p_res = M.fit_physical(jd, 'point', max_nfev=150, n_grid_seeds=3, return_residuals=True)

        dchi_I_null = float(nul['chi2_I'] - e_info['chi2_I'])
        dchi_G_null = float(nul['chi2_G'] - e_info['chi2_G'])
        dchi_AL_null = float(nul['chi2_AL'] - e_info['chi2_AL'])
        dchi_joint_pt = float(p_info['chi2'] - e_info['chi2'])
        wc = _wing_coverage(jd, e_info)

        out.update(
            ellis_chi2=e_info['chi2'], ellis_chi2_I=e_info['chi2_I'], ellis_chi2_G=e_info['chi2_G'],
            ellis_chi2_AL=e_info['chi2_AL'], ellis_bic=e_info['bic'],
            ellis_t0=e_info['t0'], ellis_tE=e_info['tE'], ellis_u0=e_info['u0'],
            ellis_phi=e_info['phi'], ellis_piE=e_info['piE'],
            ellis_frac_I=e_info['frac_I'], ellis_frac_G=e_info['frac_G'], ellis_thetaE=e_info['thetaE'],
            ellis_pie_zero=e_info['pie_zero_limit'], ellis_artificial_cap=e_info['artificial_cap'],
            ellis_t0_edge=e_info['t0_edge'],
            point_chi2=p_info['chi2'], point_chi2_I=p_info['chi2_I'], point_chi2_G=p_info['chi2_G'],
            point_chi2_AL=p_info['chi2_AL'], point_bic=p_info['bic'],
            point_t0=p_info['t0'], point_tE=p_info['tE'], point_u0=p_info['u0'],
            point_thetaE=p_info['thetaE'], point_piE=p_info['piE'],
            point_frac_I=p_info['frac_I'], point_frac_G=p_info['frac_G'],
            dchi2_I_null=dchi_I_null, dchi2_G_null=dchi_G_null, dchi2_AL_null=dchi_AL_null,
            dchi2_joint_point=dchi_joint_pt,
            dchi2_I_point=float(p_info['chi2_I'] - e_info['chi2_I']),
            dchi2_G_point=float(p_info['chi2_G'] - e_info['chi2_G']),
            dchi2_AL_point=float(p_info['chi2_AL'] - e_info['chi2_AL']),
            red_chi2_I=float(e_info['chi2_I'] / len(jd.ti)),
            red_chi2_G=float(e_info['chi2_G'] / len(jd.tg)),
            red_chi2_AL=float(e_info['chi2_AL'] / len(jd.ta)),
            **{f'wing_{k}': v for k, v in wc.items()},
        )

        # Gate 1: OGLE I brightening
        g1 = bool(dchi_I_null >= DELTA_CHI2_I_NULL_MIN and wc['peak_ratio_I'] >= PEAK_RATIO_I_MIN)
        # Gate 2: Gaia G brightening confirmation
        g2 = bool(dchi_G_null >= DELTA_CHI2_G_NULL_MIN and wc['peak_ratio_G'] >= PEAK_RATIO_G_MIN)
        # Gate 3: Gaia AL astrometric wobble confirmation
        g3 = bool(dchi_AL_null >= DELTA_CHI2_AL_NULL_MIN and e_info['thetaE'] >= THETA_E_MIN_MAS)
        out['gate1_ogle_brightening'] = g1
        out['gate2_gaia_brightening'] = g2
        out['gate3_gaia_wobble'] = g3
        out['near_miss'] = bool(g1 and g2 and g3 and dchi_joint_pt > 0.0)

        if not g1:
            out.update(status='evaluated', reject_stage='failed_ogle_brightening', seconds=time.monotonic() - t_start)
            return out
        if not g2:
            out.update(status='evaluated', reject_stage='failed_gaia_brightening', seconds=time.monotonic() - t_start)
            return out
        if not g3:
            out.update(status='evaluated', reject_stage='failed_al_wobble', seconds=time.monotonic() - t_start)
            return out
        if dchi_joint_pt < delta_chi2_min:
            out.update(status='evaluated', reject_stage='failed_joint_point', seconds=time.monotonic() - t_start)
            return out
        if not (out['red_chi2_I'] <= ABS_REDUCED_CHI2_MAX and out['red_chi2_G'] <= ABS_REDUCED_CHI2_MAX and out['red_chi2_AL'] <= ABS_REDUCED_CHI2_MAX):
            out.update(status='evaluated', reject_stage='failed_abs_chi2', seconds=time.monotonic() - t_start)
            return out
        if not wc['wing_ok']:
            out.update(status='evaluated', reject_stage='failed_wing_coverage', seconds=time.monotonic() - t_start)
            return out

        # Stage 2a: point_trend (smooth quadratic stellar baseline in I & G + point lens)
        pt_info, pt_pos = M.fit_physical(
            jd, 'point', trend_deg=2, warm_starts=[p_info, e_info],
            max_nfev=150, n_grid_seeds=3, al_only_seeds=True,
        )
        dchi_pt = float(pt_info['chi2'] - e_info['chi2'])
        dbic_pt = float(pt_info['bic'] - e_info['bic'])
        dchi_i_pt = float(pt_info['chi2_I'] - e_info['chi2_I'])
        dchi_g_pt = float(pt_info['chi2_G'] - e_info['chi2_G'])
        dchi_al_pt = float(pt_info['chi2_AL'] - e_info['chi2_AL'])
        out.update(
            pt_trend_chi2=pt_info['chi2'], pt_trend_bic=pt_info['bic'],
            dchi2_joint_pt_trend=dchi_pt, dbic_pt_trend=dbic_pt,
            dchi2_I_pt_trend=dchi_i_pt, dchi2_G_pt_trend=dchi_g_pt, dchi2_AL_pt_trend=dchi_al_pt,
        )
        if not (dchi_pt >= delta_chi2_min and dbic_pt >= COMP_BIC_MIN):
            out.update(status='evaluated', reject_stage='failed_point_trend', seconds=time.monotonic() - t_start)
            return out
        if not (dchi_i_pt >= CHANNEL_DELTA_I_PT_MIN and dchi_g_pt >= CHANNEL_DELTA_G_PT_MIN and dchi_al_pt >= CHANNEL_DELTA_AL_PT_MIN):
            out.update(status='evaluated', reject_stage='failed_channel_consistency', seconds=time.monotonic() - t_start)
            return out

        # Stage 2b: OGLE single-night deletion robustness (prevents 1 bad night from driving wing evidence)
        ci_e, _, _ = _per_point_chi2_i(jd, e_info, 'ellis', trend_deg=0)
        ci_pt, _, _ = _per_point_chi2_i(jd, pt_info, 'point', trend_deg=2)
        night_gap = pd.Series(ci_pt - ci_e).groupby(jd.ogle_nights).sum()
        del_night_gap = float(night_gap.sum() - night_gap.max())
        out['ogle_delete_best_night_gap'] = del_night_gap
        out['ogle_top_night'] = int(night_gap.idxmax())
        if not (del_night_gap > OGLE_SINGLE_NIGHT_DEL_MIN):
            out.update(status='evaluated', reject_stage='failed_ogle_single_night', seconds=time.monotonic() - t_start)
            return out

        # Stage 2c: Remaining full-sample competitors
        pfa, _ = M.fit_physical(jd, 'point', free_al_frac=True, warm_starts=[p_info, e_info], max_nfev=130, n_grid_seeds=1)
        sk2, _ = M.fit_physical(jd, 'point', scan_k=2, warm_starts=[p_info, e_info], max_nfev=130, n_grid_seeds=1)
        sk3, _ = M.fit_physical(jd, 'point', scan_k=3, warm_starts=[p_info, e_info], max_nfev=130, n_grid_seeds=1)
        sm_info, _ = M.fit_smooth_bump_dip_tied(jd)
        sp_info = M.fit_spline_ig_null(jd)
        dp_info = M.fit_double_point_proxy(jd, p_info, p_res)
        po_info = M.fit_point_plus_orbit(jd, p_info)

        comps = [
            ('point_free_al', pfa),
            ('point_scan_k2', sk2),
            ('point_scan_k3', sk3),
            ('smooth_bump_dip_tied', sm_info),
            ('spline_IG_null', sp_info),
            ('double_point_proxy', dp_info),
            ('point_plus_orbit', po_info),
        ]
        for cname, cinfo in comps:
            out[f'chi2_{cname}'] = float(cinfo['chi2'])
            out[f'dbic_{cname}'] = float(cinfo['bic'] - e_info['bic'])
        for cname, cinfo in comps:
            if float(cinfo['bic'] - e_info['bic']) < COMP_BIC_MIN:
                out.update(status='evaluated', reject_stage=f'failed_competitor_{cname}', seconds=time.monotonic() - t_start)
                return out

        # Stage 3: Zero-leakage 5-fold visit-balanced conditional Gaia AL CV
        cv_sc, cv_tab, cv_pars = conditional_al_cv(jd, n_folds=CV_FOLDS, full_ellis=e_info, full_point=p_info)
        out.update(cv_sc)
        if evidence_dir is not None:
            ep = Path(evidence_dir)
            ep.mkdir(parents=True, exist_ok=True)
            cv_tab.to_csv(ep / 'p18_cv_predictions.csv', index=False)
            cv_pars.to_csv(ep / 'p18_fold_parameters.csv', index=False)
            vg = cv_tab.assign(
                null_gap=cv_tab.null_sq_pull - cv_tab.ellis_sq_pull,
                point_gap=cv_tab.point_sq_pull - cv_tab.ellis_sq_pull,
                point_trend_gap=cv_tab.point_trend_sq_pull - cv_tab.ellis_sq_pull,
                smooth_gap=cv_tab.smooth_sq_pull - cv_tab.ellis_sq_pull,
            ).groupby('visit')[['null_gap', 'point_gap', 'point_trend_gap', 'smooth_gap']].mean()
            vg.to_csv(ep / 'p18_visit_gaps.csv')

        if not cv_sc['cv_all_pass']:
            for cname in ('null', 'point', 'point_trend', 'smooth'):
                if not cv_sc[f'cv_{cname}_pass']:
                    out.update(status='evaluated', reject_stage=f'failed_cv_{cname}', seconds=time.monotonic() - t_start)
                    return out

        # Stage 4: LOVO refit on Gaia AL
        lovo = _lovo_refit(jd, e_info, p_info)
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
