"""Detector v4. Reuses the frozen v3 optimizer and confound controls, replacing
separate initial G/AL threshold conjunction with a signed joint likelihood criterion.
No real discovery labels, injection metadata, or truth parameters are accepted."""
from pathlib import Path
import time
import numpy as np
import pandas as pd
import phase21_models as M21
from phase21_detector import (DEFAULT_CONFIG_V3, _wing_and_excursion_stats_v3,
    _in_event_red_chi2, _raw_red_chi2, _per_point_chi2_ground,
    conditional_al_cv_v3, _lovo_refit_v3, dchi2_to_pvalue_onesided)

DEFAULT_CONFIG_V4 = {**DEFAULT_CONFIG_V3, "joint_null_min": 59.0}

def joint_gate(cfg, ground, gaia_g, al, ground_abs_excursion, theta):
    # 59 = the previous minimum joint improvement 50 phot + 9 AL.
    # Ground and physical-amplitude anchors plus noncontradiction remain;
    # held-out AL and LOVO must still pass later.
    return bool(np.isfinite([ground, gaia_g, al, ground_abs_excursion, theta]).all()
        and ground + gaia_g + al >= cfg["joint_null_min"]
        and ground >= cfg["delta_chi2_ground_null_min"]
        and ground_abs_excursion >= cfg["abs_excursion_ground_min"]
        and gaia_g >= cfg["channel_noncontra_min"]
        and al >= 0.0 and theta >= cfg["thetaE_min_mas"])

def save_fit(path, jd, e_info, p_info):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    arrays = dict(ta=jd.ta, observed_al=jd.wa, sigma_al=jd.swa,
                  design_al=jd.X, visit=jd.visit, transit_id=jd.transit_id,
                  stream_names=np.asarray([s.name for s in jd.streams]))
    for model, info in (("ellis",e_info),("point",p_info)):
        pred=M21.predict_model_arrays(jd,info,model)
        pos=np.asarray([info[f"pos{i}"] for i in range(5)])
        arrays[f"{model}_pred_al"]=jd.X@pos+pred["shift_al"]
        arrays[f"{model}_pos"]=pos
        for i,s in enumerate(jd.streams):
            arrays[f"s{i}_time"]=s.t; arrays[f"s{i}_flux"]=s.f; arrays[f"s{i}_sigma"]=s.sf
            arrays[f"s{i}_{model}_pred"]=pred["pred_flux"][s.name]
            arrays[f"s{i}_{model}_ratio"]=pred["ratios"][s.name]
    np.savez_compressed(path,**arrays)

def screen_joint_v4(jd_raw, delta_chi2_min=25.0, cfg=None, evidence_dir=None, fit_path=None):
    """Run frozen Detector v4: joint epoch likelihood, then unchanged confound vetoes."""
    cfg = {**DEFAULT_CONFIG_V4, **(cfg or {})}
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
            legacy_nominal_p_not_calibrated=dchi2_to_pvalue_onesided(dchi_joint_pt),
            dchi2_ground_point=dchi_grd_pt, dchi2_G_point=dchi_g_pt,
            dchi2_AL_point=dchi_al_pt, dchi2_KMT_point=dchi_kmt_pt,
            red_chi2_ground=rc_gr, red_chi2_I=rc_i, red_chi2_G=rc_g, red_chi2_AL=rc_al,
            **raw_rc,
            **in_ev,
            **{f'wing_{k}': v for k, v in wc.items()},
        )

        # Legacy channel gates retained only as diagnostics. Brightening OR dimming.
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
        out['legacy_ground_pass'] = g1
        out['legacy_gaia_g_pass'] = g2
        out['legacy_al_pass'] = g3
        joint_null = dchi_phot_null + dchi_AL_null
        joint_ok = joint_gate(cfg, dchi_grd_null, dchi_G_null, dchi_AL_null,
                              wc['abs_excursion_ground'], e_info['thetaE'])
        out.update(joint_null_dchi2=joint_null, joint_evidence_pass=joint_ok)
        # V4 permits information pooling; these legacy names are diagnostics only.
        out['near_miss'] = bool(joint_ok and dchi_joint_pt > 0.0)
        if fit_path is not None:
            save_fit(fit_path, jd, e_info, p_info)
        if not joint_ok:
            out.update(status='evaluated', reject_stage='failed_joint_epoch_evidence', seconds=time.monotonic()-t_start)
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
