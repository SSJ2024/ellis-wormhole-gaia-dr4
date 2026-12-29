"""Phase 21 Task 2: Comprehensive per-injection root-cause audit of Phase 20 blind misses.

Audits ALL 448 Phase 20 blind Ellis trials (`orig_p19_benchmark_64`, `fresh_benchmark`,
`fresh_sensitivity_grid`, `fresh_signal_in_overlap`) plus ALL 795 explicit-null trials
and summary noise diagnostics on real BWSB (613 primary / 884 extended) and OCVS (219)
controls. Clearly labels SIMULATED vs REAL-SKY rows everywhere.

Strictly read-only with respect to Phases 1-20 frozen modules and archives.
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

import dev_fit as F
import phase19_blind as B19
import phase19_ephem as E19
import phase20_detector as D20
import phase20_models as M20

ROOT = Path(__file__).resolve().parents[1]


def _intra_visit_mad_al(visit, wa, swa, min_pairs=8):
    diffs = []
    for v in np.unique(visit):
        sel = np.flatnonzero(visit == v)
        if len(sel) < 2:
            continue
        wv = wa[sel]
        sv = swa[sel]
        for i in range(len(sel) - 1):
            se = math.hypot(float(sv[i]), float(sv[i + 1]))
            if se > 0.0:
                diffs.append(abs(float(wv[i + 1] - wv[i])) / se)
    if len(diffs) < min_pairs:
        return float('nan'), len(diffs)
    return float(1.4826 * np.median(diffs)), len(diffs)


def _eval_oracle_and_noise(jd_raw, jd_cal, npz_pack, row):
    """Exact oracle Ellis evaluation on raw and Phase 20 calibrated noise models."""
    t0 = float(row['true_t0'])
    tE = float(row['true_tE'])
    u0 = float(row['true_u0'])
    phi = float(row['true_phi'])
    piE = float(row['true_piE'])
    th = float(row['true_thetaE'])
    sgn = float(np.sign(u0) or 1.0)
    par5 = np.array([t0, math.log(tE), math.log(abs(u0)), phi, piE], dtype=float)
    fn = F.MODELS['ellis']

    wa_bg = npz_pack['wa_bg']
    wa_inj = npz_pack['wa']
    al_shift = npz_pack['al_shift']

    # Raw vs calibrated AL background residuals
    ra_bg_raw = jd_raw.pro(wa_bg / jd_raw.swa)
    ra_bg_cal = jd_cal.pro(wa_bg / jd_cal.swa)
    bg_chi2_al_raw = float(ra_bg_raw @ ra_bg_raw)
    bg_chi2_al_cal = float(ra_bg_cal @ ra_bg_cal)
    n_al = len(jd_cal.ta)

    # Intra-visit white noise scale on raw vs calibrated AL background
    pos_bg_raw = np.linalg.lstsq(jd_raw.Xw, wa_bg / jd_raw.swa, rcond=None)[0]
    iv_raw, n_iv = _intra_visit_mad_al(jd_raw.visit, wa_bg - jd_raw.X @ pos_bg_raw, jd_raw.swa)
    pos_bg_cal = np.linalg.lstsq(jd_cal.Xw, wa_bg / jd_cal.swa, rcond=None)[0]
    iv_cal, _ = _intra_visit_mad_al(jd_cal.visit, wa_bg - jd_cal.X @ pos_bg_cal, jd_cal.swa)
    mad_bg_raw = float(1.4826 * np.median(np.abs((wa_bg - jd_raw.X @ pos_bg_raw) / jd_raw.swa)))
    mad_bg_cal = float(1.4826 * np.median(np.abs((wa_bg - jd_cal.X @ pos_bg_cal) / jd_cal.swa)))
    # Also test what MAD is with formal + 0.15 floor + 0.5*e_agis (to check for over-inflation)
    e_agis = float((jd_cal.meta or {}).get('noise_cal', {}).get('e_agis_mas', 0.0))

    # Calibrated AL oracle & SNR^2
    ra_or_cal = jd_cal.pro((wa_inj - al_shift) / jd_cal.swa)
    or_chi2_al_cal = float(ra_or_cal @ ra_or_cal)
    ra_or_raw = jd_raw.pro((wa_inj - al_shift) / jd_raw.swa)
    or_chi2_al_raw = float(ra_or_raw @ ra_or_raw)

    # Exact projected AL signal SNR^2 (calibrated vs raw)
    sa_proj_cal = jd_cal.pro(al_shift / jd_cal.swa)
    snr2_al_cal = float(sa_proj_cal @ sa_proj_cal)
    sa_proj_raw = jd_raw.pro(al_shift / jd_raw.swa)
    snr2_al_raw = float(sa_proj_raw @ sa_proj_raw)

    # Realized AL dchi2 at oracle trajectory (fixed true shift vs null, AND linear thetaE fit vs null)
    ya_cal = jd_cal.pro(wa_inj / jd_cal.swa)
    null_chi2_al_cal = float(ya_cal @ ya_cal)
    or_dchi2_al_fixed = null_chi2_al_cal - or_chi2_al_cal
    if snr2_al_cal > 1e-12:
        th_scale = max(0.0, float((sa_proj_cal @ ya_cal) / snr2_al_cal))
        or_dchi2_al_lin = float(null_chi2_al_cal - float(np.sum((ya_cal - th_scale * sa_proj_cal) ** 2)))
        or_thetaE_lin = th * th_scale
    else:
        or_dchi2_al_lin = 0.0
        or_thetaE_lin = 0.0

    # Check if true signal SNR^2 is dominated by 1 single visit (relevant for CV/LOVO!)
    r_al_null_i = ya_cal ** 2
    r_al_or_i = ra_or_cal ** 2
    s_al_i = sa_proj_cal ** 2
    v_snr = pd.Series(s_al_i).groupby(jd_cal.visit).sum()
    top_v_snr_frac = float(v_snr.max() / max(float(v_snr.sum()), 1e-12)) if len(v_snr) else 0.0
    snr2_al_lovo = float(v_snr.sum() - v_snr.max()) if len(v_snr) > 1 else 0.0
    v_dchi = pd.Series(r_al_null_i - r_al_or_i).groupby(jd_cal.visit).sum()
    or_lovo_dchi_al = float(v_dchi.sum() - v_dchi.max()) if len(v_dchi) > 1 else 0.0
    # Leave-one-out visit refit approximation: true shift after dropping top visit
    top_v = int(v_snr.idxmax()) if len(v_snr) else -1
    keep = jd_cal.visit != top_v
    if int(keep.sum()) >= 6 and np.linalg.matrix_rank(jd_cal.X[keep]) >= 5:
        Xw_k = jd_cal.X[keep] / jd_cal.swa[keep, None]
        Uk = np.linalg.svd(Xw_k, full_matrices=False)[0]
        sk = al_shift[keep] / jd_cal.swa[keep]
        sk = sk - Uk @ (Uk.T @ sk)
        snr2_al_lovo_reproj = float(sk @ sk)
    else:
        snr2_al_lovo_reproj = float('nan')

    # Visit-weighted AL comparison (remember phase20 uses jd_cal.swa directly on full fit, visit_weights in CV!)
    vw = jd_cal.swa * D20.P16.visit_weights(jd_cal.visit)
    Xw_v = jd_cal.X / vw[:, None]
    Uv = np.linalg.svd(Xw_v, full_matrices=False)[0]
    sv_p = al_shift / vw
    sv_p = sv_p - Uv @ (Uv.T @ sv_p)
    snr2_al_visit_weighted = float(sv_p @ sv_p)

    # Photometry oracle & SNR^2 (calibrated)
    or_chi2_gr = 0.0
    or_chi2_g = 0.0
    bg_chi2_g_raw = 0.0
    bg_chi2_g_cal = 0.0
    snr2_gr = 0.0
    snr2_g = 0.0
    peak_rat_gr = 1.0
    min_rat_gr = 1.0
    peak_rat_g = 1.0
    min_rat_g = 1.0
    core_gr = left_gr = right_gr = 0
    core_all = left_all = right_all = 0
    min_dt_gr = float('inf')
    min_dt_g = float('inf')
    n_gr = 0
    n_g = 0
    for s_raw, s_cal in zip(jd_raw.streams, jd_cal.streams):
        sk = B19._safe_key(s_cal.name)
        f_bg = npz_pack[f'f_bg_{sk}']
        f_inj = npz_pack[f'f_{sk}']
        rat = npz_pack[f'ratio_{sk}']
        base = float(npz_pack[f'base_{sk}'])
        sig_f = base * (rat - 1.0)
        _, _, u = F.track(s_cal.t, s_cal.p_e, s_cal.p_n, par5, sgn)
        m, _ = fn(u)
        r_or, _, _ = M20.solve_fs_fb_bounded(m, f_inj / s_cal.sf, s_cal.sf)
        c_or = float(r_or @ r_or)
        # Signal SNR^2
        g_u = 1.0 / s_cal.sf
        g_n = g_u / np.linalg.norm(g_u)
        zs = sig_f / s_cal.sf
        zs_p = zs - (g_n @ zs) * g_n
        sn2 = float(zs_p @ zs_p)

        cn = int(np.sum(u < 1.2))
        ln = int(np.sum((s_cal.t < t0) & (u >= 1.2) & (u <= 3.5)))
        rn = int(np.sum((s_cal.t > t0) & (u >= 1.2) & (u <= 3.5)))
        core_all += cn
        left_all += ln
        right_all += rn

        if s_cal.is_ground:
            or_chi2_gr += c_or
            snr2_gr += sn2
            n_gr += len(s_cal.t)
            peak_rat_gr = max(peak_rat_gr, float(np.max(rat)))
            min_rat_gr = min(min_rat_gr, float(np.min(rat)))
            core_gr += cn
            left_gr += ln
            right_gr += rn
            if len(s_cal.t):
                min_dt_gr = min(min_dt_gr, float(np.min(np.abs(s_cal.t - t0))))
        else:
            or_chi2_g = c_or
            snr2_g = sn2
            n_g = len(s_cal.t)
            peak_rat_g = float(np.max(rat))
            min_rat_g = float(np.min(rat))
            min_dt_g = float(np.min(np.abs(s_cal.t - t0))) if len(s_cal.t) else float('inf')
            g_ur = 1.0 / s_raw.sf
            f0_r = max(0.0, float((g_ur @ (f_bg / s_raw.sf)) / (g_ur @ g_ur)))
            bg_chi2_g_raw = float(np.sum(((f_bg - f0_r) / s_raw.sf) ** 2))
            f0_c = max(0.0, float((g_u @ (f_bg / s_cal.sf)) / (g_u @ g_u)))
            bg_chi2_g_cal = float(np.sum(((f_bg - f0_c) / s_cal.sf) ** 2))

    or_chi2_tot = or_chi2_gr + or_chi2_g + or_chi2_al_cal
    n_vis = int(len(np.unique(jd_cal.visit)))
    vis_in_1tE = int(len(np.unique(jd_cal.visit[np.abs(jd_cal.ta - t0) <= tE])))
    vis_in_2tE = int(len(np.unique(jd_cal.visit[np.abs(jd_cal.ta - t0) <= 2.0 * tE])))

    # Compute exact noiseless Ellis-vs-Point discriminability in photometry & AL?
    # Use fast approximate difference via linear matched check at true params vs best fit already in val_scores.
    return dict(
        n_al=n_al, n_visits=n_vis, e_agis_check=e_agis,
        bg_red_chi2_al_raw=bg_chi2_al_raw / max(n_al, 1),
        bg_red_chi2_al_cal=bg_chi2_al_cal / max(n_al, 1),
        bg_red_chi2_g_raw=bg_chi2_g_raw / max(n_g, 1),
        bg_red_chi2_g_cal=bg_chi2_g_cal / max(n_g, 1),
        al_iv_mad_raw=iv_raw, al_iv_mad_cal=iv_cal,
        al_full_mad_raw=mad_bg_raw, al_full_mad_cal=mad_bg_cal,
        or_chi2_gr=or_chi2_gr, or_chi2_g=or_chi2_g, or_chi2_al_cal=or_chi2_al_cal,
        or_chi2_al_raw=or_chi2_al_raw, or_chi2_total=or_chi2_tot,
        or_red_chi2_gr=or_chi2_gr / max(n_gr, 1),
        or_red_chi2_g=or_chi2_g / max(n_g, 1),
        or_red_chi2_al_cal=or_chi2_al_cal / max(n_al, 1),
        or_dchi2_al_fixed=or_dchi2_al_fixed,
        or_dchi2_al_lin=or_dchi2_al_lin,
        or_thetaE_lin=or_thetaE_lin,
        snr2_gr=snr2_gr, snr2_g=snr2_g,
        snr2_al_cal=snr2_al_cal, snr2_al_raw=snr2_al_raw,
        snr2_al_visit_weighted=snr2_al_visit_weighted,
        top_v_snr_frac=top_v_snr_frac,
        snr2_al_lovo=snr2_al_lovo,
        snr2_al_lovo_reproj=snr2_al_lovo_reproj,
        or_lovo_dchi_al=or_lovo_dchi_al,
        true_peak_rat_gr=peak_rat_gr, true_min_rat_gr=min_rat_gr,
        true_peak_rat_g=peak_rat_g, true_min_rat_g=min_rat_g,
        true_core_gr=core_gr, true_left_gr=left_gr, true_right_gr=right_gr,
        true_core_all=core_all, true_left_all=left_all, true_right_all=right_all,
        min_dt_gr_d=min_dt_gr, min_dt_g_d=min_dt_g,
        vis_in_1tE=vis_in_1tE, vis_in_2tE=vis_in_2tE,
        max_abs_al_shift_mas=float(np.max(np.abs(al_shift))),
    )


def _classify_p20_miss(r):
    """Assign mutually-exclusive primary root cause + secondary tags for Phase 20 blind misses."""
    if bool(r['candidate']):
        return 'PASS', ''
    rs = str(r['reject_stage'])
    sec = []
    fit_gap = float(r['ellis_chi2'] - r['or_chi2_total'])
    dt0 = abs(float(r['ellis_t0'] - r['true_t0']))
    tE_true = max(float(r['true_tE']), 1.0)
    sign_flip = (np.sign(r['ellis_u0']) != np.sign(r['true_u0']))
    opt_bad = (fit_gap > 15.0) or (dt0 > 0.25 * tE_true)
    if opt_bad:
        sec.append('optimizer_gap')
    if sign_flip:
        sec.append('chirality_flip')
    if float(r['snr2_al_cal']) < 9.0:
        sec.append('low_true_al_snr')
    if float(r['e_agis_mas']) > 0.3:
        sec.append('high_agis_excess')
    if float(r['true_peak_rat_gr']) < 1.010:
        sec.append('dimming_dominated_gr')
    if float(r['true_peak_rat_g']) < 1.005:
        sec.append('dimming_dominated_g')
    if float(r['top_v_snr_frac']) > 0.5:
        sec.append('single_visit_al_conc')

    if rs == 'failed_al_wobble':
        if opt_bad:
            prim = 'fit_failure_optimizer'
        elif float(r['snr2_al_cal']) < 9.0:
            if float(r['snr2_al_raw']) >= 9.0 and float(r['e_agis_mas']) > 0.0:
                prim = 'al_snr_agis_excess_noise'
            elif int(r['vis_in_1tE']) == 0:
                prim = 'sampling_cadence_no_gaia_visit'
            else:
                prim = 'al_snr_intrinsic_small_thetaE_or_u0'
        elif float(r['or_dchi2_al_lin']) >= 9.0:
            prim = 'al_joint_param_or_chirality_loss'
        else:
            prim = 'al_noise_fluctuation_down'
    elif rs == 'failed_ground_brightening':
        if opt_bad:
            prim = 'fit_failure_optimizer'
        elif float(r['dchi2_ground_null']) >= 16.0 and float(r['dchi2_phot_null']) >= 50.0 and float(r['wing_peak_ratio_ground']) < 1.010:
            prim = 'peak_ratio_gate_dimming_dominated'
        elif float(r['snr2_gr']) < 16.0:
            prim = 'phot_snr_ground_low'
        elif int(r['true_core_gr']) == 0:
            prim = 'sampling_cadence_ground_gap'
        else:
            prim = 'phot_ground_other'
    elif rs == 'failed_gaia_brightening':
        if opt_bad:
            prim = 'fit_failure_optimizer'
        elif float(r['dchi2_G_null']) >= 9.0 and float(r['wing_peak_ratio_G']) < 1.005:
            prim = 'peak_ratio_gate_gaia_dimming'
        elif float(r['snr2_g']) < 9.0:
            prim = 'phot_snr_gaia_low'
        else:
            prim = 'phot_gaia_other'
    elif rs.startswith('failed_cv_'):
        if float(r['top_v_snr_frac']) > 0.50:
            prim = 'cv_single_visit_al_concentration'
        elif float(r['dchi2_AL_null']) < 16.0:
            prim = 'cv_marginal_al_snr'
        else:
            prim = 'cv_model_or_fold_instability'
    elif rs == 'failed_lovo':
        if float(r['snr2_al_lovo_reproj']) < 6.25:
            prim = 'lovo_single_visit_al_concentration'
        else:
            prim = 'lovo_noise_or_refit'
    elif rs == 'failed_point_trend_equal':
        prim = 'trend_degeneracy_equal_freedom'
    elif rs == 'failed_point_trend_bic':
        prim = 'trend_bic_anti_drift_veto'
    elif rs in ('failed_abs_chi2_cal', 'failed_in_event_chi2'):
        prim = 'residual_gof_background_or_fit'
    elif rs == 'failed_wing_coverage':
        prim = 'sampling_cadence_missing_wing'
    elif rs == 'failed_joint_point':
        prim = 'low_ellis_vs_point_dchi2'
    elif rs == 'failed_channel_noncontradiction':
        prim = 'cross_survey_noncontradiction'
    elif rs.startswith('failed_competitor_'):
        prim = 'competitor_confusion'
    else:
        prim = f'other_{rs}'
    return prim, ','.join(sec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--p19-work', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--p20-work', default='/home/antigravity/ellis_p20_work')
    ap.add_argument('--out-dir', default=str(ROOT / '03_validation/phase21/audit'))
    args = ap.parse_args()

    W19 = Path(args.p19_work).resolve()
    W20 = Path(args.p20_work).resolve()
    O = Path(args.out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)

    val = pd.read_csv(W20 / 'blind/val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    dr = pd.read_csv(W20 / 'blind/draws.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    # Merge true_phi and extra truth columns not present in val_scores
    add_cols = [c for c in dr.columns if c not in val.columns and c not in ('gal_l', 'gal_b')]
    ellis_suites = ['orig_p19_benchmark_64', 'fresh_benchmark', 'fresh_sensitivity_grid', 'fresh_signal_in_overlap']
    ve = val[val.suite.isin(ellis_suites)].merge(dr[['source_id', 'trial'] + add_cols], on=['source_id', 'trial'], how='left')

    inj_dir = W20 / 'blind/injections'
    rows = []
    for sid, g in ve.groupby('source_id', sort=True):
        rec0 = g.iloc[0].to_dict()
        jd_raw = B19.load_real_joint(W19, rec0, include_kmtnet=True)
        jd_cal = M20.calibrate_joint_noise(jd_raw)
        for _, r in g.iterrows():
            rd = r.to_dict()
            with np.load(inj_dir / f'{sid}_{rd["trial"]}.npz', allow_pickle=False) as z:
                pack = {k: z[k].copy() for k in z.files}
            ev = _eval_oracle_and_noise(jd_raw, jd_cal, pack, rd)
            rd.update(ev)
            rd['fit_gap_total'] = float(rd['ellis_chi2'] - rd['or_chi2_total'])
            rd['fit_gap_gr'] = float(rd['ellis_chi2_ground'] - rd['or_chi2_gr'])
            rd['fit_gap_g'] = float(rd['ellis_chi2_G'] - rd['or_chi2_g'])
            rd['fit_gap_al'] = float(rd['ellis_chi2_AL'] - rd['or_chi2_al_cal'])
            rd['abs_dt0_d'] = abs(float(rd['ellis_t0'] - rd['true_t0']))
            rd['data_domain'] = 'SIMULATED_INJECTION_ON_REAL_CADENCE'
            prim, sec = _classify_p20_miss(rd)
            rd['primary_cause'] = prim
            rd['secondary_tags'] = sec
            rows.append(rd)

    aud = pd.DataFrame(rows)
    aud.to_csv(O / 'phase20_all_448_ellis_audit.csv', index=False)
    aud.to_parquet(O / 'phase20_all_448_ellis_audit.parquet', index=False)

    # Also summarize explicit null background noise calibration (especially OCVS real vs synthetic)
    en = val[val.suite.str.startswith('explicit_null_')].copy()
    en['data_domain'] = np.where(en.suite.eq('explicit_null_ocvs'), 'REAL_SKY_OCVS_CONTROL', 'SIMULATED_EXPLICIT_NULL_ON_REAL_CADENCE')
    en.to_csv(O / 'phase20_explicit_null_795_summary.csv', index=False)

    # Also inspect real-sky discovery BWSB noise calibration (g18 & g185) - summary ONLY, no tuning on candidates!
    disc = pd.read_csv(W20 / 'discovery/discovery_scores.csv', dtype={'source_id': str}, low_memory=False)
    disc_diag_rows = []
    for _, r in disc.iterrows():
        disc_diag_rows.append(dict(
            source_id=r['source_id'], event=r['event'], bwsb_g18=bool(r['bwsb_g18']),
            bwsb_g185=bool(r['bwsb_g185']), e_agis_mas=r['e_agis_mas'], k_g_cal=r['k_g_cal'],
            mad_g_raw=r['mad_g_raw'], raw_red_chi2_AL=r['raw_red_chi2_AL'],
            red_chi2_AL=r['red_chi2_AL'], trim_red_chi2_AL=r['trim_red_chi2_AL'],
            raw_red_chi2_G=r['raw_red_chi2_G'], red_chi2_G=r['red_chi2_G'],
            dchi2_ground_null=r['dchi2_ground_null'], dchi2_G_null=r['dchi2_G_null'],
            dchi2_AL_null=r['dchi2_AL_null'], dchi2_joint_point=r['dchi2_joint_point'],
            reject_stage=r['reject_stage'], data_domain='REAL_SKY_BWSB_DISCOVERY',
        ))
    dd = pd.DataFrame(disc_diag_rows)
    dd.to_csv(O / 'phase20_real_discovery_noise_diag.csv', index=False)

    # Build CV instability diagnostic across all benchmark trials that have evidence files
    ev_root = W20 / 'blind/evidence'
    cv_diag = []
    if ev_root.exists():
        for _, r in aud[aud.reject_stage.str.startswith('failed_cv_') | aud.candidate].iterrows():
            fp = ev_root / f'{r["source_id"]}_{r["trial"]}' / 'p20_fold_parameters.csv'
            if not fp.exists():
                continue
            fpdf = pd.read_csv(fp)
            th_spread = float(fpdf['ellis_thetaE'].max() / max(fpdf['ellis_thetaE'].min(), 1e-6))
            th_max_ratio = float(fpdf['ellis_thetaE'].max() / max(float(r['true_thetaE']), 1e-6))
            dt0_max = float((fpdf['ellis_t0'] - float(r['true_t0'])).abs().max())
            n_sgn_flip = int((np.sign(fpdf['ellis_u0']) != np.sign(float(r['true_u0']))).sum())
            cv_diag.append(dict(
                source_id=r['source_id'], trial=r['trial'], suite=r['suite'],
                candidate=bool(r['candidate']), reject_stage=r['reject_stage'],
                true_thetaE=float(r['true_thetaE']), dchi2_AL_null=float(r['dchi2_AL_null']),
                top_v_snr_frac=float(r['top_v_snr_frac']), snr2_al_cal=float(r['snr2_al_cal']),
                fold_thetaE_min=float(fpdf['ellis_thetaE'].min()),
                fold_thetaE_max=float(fpdf['ellis_thetaE'].max()),
                fold_thetaE_spread=th_spread,
                fold_thetaE_max_over_true=th_max_ratio,
                fold_dt0_max_d=dt0_max,
                n_fold_sign_flips=n_sgn_flip,
                cv_null_gap=float(r['cv_null_visit_gap']),
                cv_point_gap=float(r['cv_point_visit_gap']),
            ))
    cvd = pd.DataFrame(cv_diag)
    if len(cvd):
        cvd.to_csv(O / 'phase20_cv_fold_stability_audit.csv', index=False)

    # Produce crisp summary JSON
    misses = aud[~aud.candidate.astype(bool)]
    summary = dict(
        data_label_note='Simulated Ellis injections on real Gaia DR4 + OGLE-IV + KMTNet cadences (NOT real-sky detections).',
        total_audited=int(len(aud)),
        total_hits=int(aud.candidate.sum()),
        total_misses=int(len(misses)),
        misses_by_suite_and_cause={
            s: g.primary_cause.value_counts().to_dict()
            for s, g in misses.groupby('suite')
        },
        all_by_suite_and_cause={
            s: g.primary_cause.value_counts().to_dict()
            for s, g in aud.groupby('suite')
        },
        th4_benchmark_misses_by_cause={
            s: g[(g.true_thetaE == 4.0) & (~g.candidate)].primary_cause.value_counts().to_dict()
            for s, g in aud[aud.suite.isin(['orig_p19_benchmark_64', 'fresh_benchmark'])].groupby('suite')
        },
        th10_benchmark_misses_by_cause={
            s: g[(g.true_thetaE == 10.0) & (~g.candidate)].primary_cause.value_counts().to_dict()
            for s, g in aud[aud.suite.isin(['orig_p19_benchmark_64', 'fresh_benchmark'])].groupby('suite')
        },
        noise_calibration_bg_medians={
            'all_448_bg_red_chi2_al_raw_med': float(aud.bg_red_chi2_al_raw.median()),
            'all_448_bg_red_chi2_al_cal_med': float(aud.bg_red_chi2_al_cal.median()),
            'all_448_al_iv_mad_raw_med': float(aud.al_iv_mad_raw.median()),
            'all_448_al_iv_mad_cal_med': float(aud.al_iv_mad_cal.median()),
            'all_448_al_full_mad_raw_med': float(aud.al_full_mad_raw.median()),
            'all_448_al_full_mad_cal_med': float(aud.al_full_mad_cal.median()),
            'all_448_bg_red_chi2_g_raw_med': float(aud.bg_red_chi2_g_raw.median()),
            'all_448_bg_red_chi2_g_cal_med': float(aud.bg_red_chi2_g_cal.median()),
            'agis_gt0_bg_al_iv_mad_cal_med': float(aud.loc[aud.e_agis_mas > 0, 'al_iv_mad_cal'].median()),
            'agis_gt0_bg_al_full_mad_cal_med': float(aud.loc[aud.e_agis_mas > 0, 'al_full_mad_cal'].median()),
            'agis_gt0_bg_red_chi2_al_cal_med': float(aud.loc[aud.e_agis_mas > 0, 'bg_red_chi2_al_cal'].median()),
            'agis_gt0_bg_red_chi2_al_raw_med': float(aud.loc[aud.e_agis_mas > 0, 'bg_red_chi2_al_raw'].median()),
            'agis_gt0_e_agis_med_mas': float(aud.loc[aud.e_agis_mas > 0, 'e_agis_mas'].median()),
            'agis_gt0p5_bg_red_chi2_al_cal_med': float(aud.loc[aud.e_agis_mas > 0.5, 'bg_red_chi2_al_cal'].median()),
            'agis_gt0p5_bg_red_chi2_al_raw_med': float(aud.loc[aud.e_agis_mas > 0.5, 'bg_red_chi2_al_raw'].median()),
        },
        optimizer_gap_stats={
            s: dict(
                n_gap_gt_15=int((g.fit_gap_total > 15.0).sum()),
                n_gap_gt_50=int((g.fit_gap_total > 50.0).sum()),
                n_dt0_gt_0p25tE=int((g.abs_dt0_d > 0.25 * g.true_tE).sum()),
                n_sign_flip=int((np.sign(g.ellis_u0) != np.sign(g.true_u0)).sum()),
                med_fit_gap=float(g.fit_gap_total.median()),
                max_fit_gap=float(g.fit_gap_total.max()),
            )
            for s, g in aud.groupby('suite')
        },
        overlap_dimming_stats={
            'n_total': int((aud.suite == 'fresh_signal_in_overlap').sum()),
            'n_fail_gr_gate': int(((aud.suite == 'fresh_signal_in_overlap') & (aud.reject_stage == 'failed_ground_brightening')).sum()),
            'n_fail_gr_gate_but_dchi_gr_ge16_phot_ge50': int((
                (aud.suite == 'fresh_signal_in_overlap')
                & (aud.reject_stage == 'failed_ground_brightening')
                & (aud.dchi2_ground_null >= 16.0)
                & (aud.dchi2_phot_null >= 50.0)
            ).sum()),
            'n_fail_gr_gate_but_dchi_gr_ge50': int((
                (aud.suite == 'fresh_signal_in_overlap')
                & (aud.reject_stage == 'failed_ground_brightening')
                & (aud.dchi2_ground_null >= 50.0)
            ).sum()),
            'n_fail_gr_gate_and_dchi_al_ge9': int((
                (aud.suite == 'fresh_signal_in_overlap')
                & (aud.reject_stage == 'failed_ground_brightening')
                & (aud.dchi2_AL_null >= 9.0)
            ).sum()),
            'n_fail_gr_gate_and_dchi_al_ge9_and_dchi_pt_ge25': int((
                (aud.suite == 'fresh_signal_in_overlap')
                & (aud.reject_stage == 'failed_ground_brightening')
                & (aud.dchi2_AL_null >= 9.0)
                & (aud.dchi2_joint_point >= 25.0)
            ).sum()),
            'n_fail_gr_gate_and_snr2_al_ge9': int((
                (aud.suite == 'fresh_signal_in_overlap')
                & (aud.reject_stage == 'failed_ground_brightening')
                & (aud.snr2_al_cal >= 9.0)
            ).sum()),
        },
        real_sky_discovery_diag_g18={
            'n': int(dd.bwsb_g18.sum()),
            'data_domain': 'REAL_SKY_BWSB_G18',
            'med_e_agis_mas': float(dd.loc[dd.bwsb_g18, 'e_agis_mas'].median()),
            'med_raw_red_chi2_AL': float(dd.loc[dd.bwsb_g18, 'raw_red_chi2_AL'].median()),
            'med_cal_red_chi2_AL': float(dd.loc[dd.bwsb_g18, 'red_chi2_AL'].median()),
            'med_trim_red_chi2_AL': float(dd.loc[dd.bwsb_g18, 'trim_red_chi2_AL'].median()),
            'med_k_g_cal': float(dd.loc[dd.bwsb_g18, 'k_g_cal'].median()),
        },
    )
    (O / 'phase20_audit_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
