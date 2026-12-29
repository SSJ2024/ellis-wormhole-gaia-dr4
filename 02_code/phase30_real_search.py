"""Phase 30 Stage D: Conditional one-shot real-data search using frozen Detector v5.

ONLY executes if STAGE_A_LOCK.sha256, STAGE_B_LOCK.sha256, SIM_LOCK.sha256 ALL verify
AND sim_gate/summary.json has real_data_unseal_allowed == True.

Scores ALL Stage-B qualified isolated stars (joint_rich_primary == True AND f_frac_16as >= 0.80)
with zero tuning on real data:
  1. Every unique qualified (source_id, band) FULL curve.
  2. Every qualified locked ±3*tE window.
Runs frozen Detector v4 strictly as a secondary diagnostic on the top residuals / any v5
curve with dchi2_joint_point >= 10 or candidate == True.
"""
import argparse, json, math, os, pathlib, platform, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
import scipy

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase19_ephem as E19
import phase19_models as M19
import phase22_detector as D22
import phase28_stage_b as B28
import phase29_real_search as R29
import phase30_detector as D30
from prepare import arr, fit_agis, matrix, DAY_NS

P22_CFG = pathlib.Path('03_validation/phase22/phase22_config.json')
FLOOR_F_G = 0.005
FLOOR_A_G = 0.15


def load_gaia_legacy_v4_from_df(aa_df, pp_df, ra, dec):
    """Load real Gaia DR4 using legacy Phase 22-29 CCD filter strictly for v4 diagnostic comparison."""
    ccd_rows = []
    for r in aa_df.itertuples(index=False):
        t = arr(r.obs_time_tcb) / DAY_NS
        tb = t + float(r.obs_time_bary_corr) / DAY_NS
        phi = np.deg2rad(arr(r.scan_pos_angle))
        w = arr(r.centroid_pos_al)
        sig = arr(r.centroid_pos_error_al)
        flag = arr(r.ccd_proc_flags)
        agis = arr(r.used_by_agis_al, bool)
        tf = int(r.transit_proc_flags) & 65535
        en = float(r.agis_source_excess_noise)
        clean_tr = not (
            bool(tf & 32768) or ((tf >> 4) & 7) == 0 or not np.isfinite(r.obs_time_bary_corr)
            or bool(r.multipeak) or bool(r.blended) or not np.isfinite(en) or en < 0
        )
        for i in range(10):
            cf = int(flag[i]) & 65535 if np.isfinite(flag[i]) else 65535
            cl = (
                clean_tr and i > 0 and (cf & 15) in (0, 4, 9) and not (cf & (32 | 1024))
                and np.isfinite([tb[i], phi[i], w[i], sig[i], r.parallax_factor_al, r.parallax_factor_ac]).all()
                and sig[i] > 0 and abs(w[i]) < 1e5
            )
            ccd_rows.append(dict(
                transit_id=str(r.transit_id), ccd=i, t_native=t[i], t=tb[i], w=w[i], sigma=sig[i],
                sin=np.sin(phi[i]), cos=np.cos(phi[i]), scan_deg=np.rad2deg(phi[i]),
                parallax_factor_al=float(r.parallax_factor_al), parallax_factor_ac=float(r.parallax_factor_ac),
                excess_noise=en, agis=bool(agis[i]), transit_flag=tf, ccd_flag=cf, clean=cl,
            ))
    ccd = pd.DataFrame(ccd_rows)
    coef, n_agis = fit_agis(ccd)
    clean = ccd[ccd['clean']].copy()
    if len(clean) >= 5:
        resid = clean['w'].to_numpy() - matrix(clean) @ coef
        scat = float(np.std(resid, ddof=1))
        if math.isfinite(scat) and scat > 0:
            clean = clean.loc[np.abs(resid - np.median(resid)) <= 5.0 * scat].copy()
    ccd['selected'] = ccd.index.isin(clean.index)
    e_agis = float(np.median(clean['excess_noise'])) if len(clean) else 0.0
    tr_rows = []
    for tid, g in clean.groupby('transit_id'):
        wt = 1.0 / (g['sigma'].to_numpy() ** 2)
        wt /= wt.sum()
        row = {k: float(np.dot(wt, g[k])) for k in ['t', 't_native', 'w', 'sin', 'cos', 'parallax_factor_al', 'parallax_factor_ac']}
        row['sigma'] = float(1.0 / np.sqrt(np.sum(1.0 / (g['sigma'].to_numpy() ** 2))))
        row['n_ccd'] = len(g)
        row['transit_id'] = str(tid)
        tr_rows.append(row)
    ga = pd.DataFrame(tr_rows).sort_values('t').reset_index(drop=True)
    gp = pp_df[pp_df['transit_id'].astype(str).isin(set(ga['transit_id']))].copy()
    gp['transit_id'] = gp['transit_id'].astype(str)
    gp = gp.merge(ga[['transit_id', 't']], on='transit_id', how='inner')
    gp['dt_s'] = (gp['g_obs_time'] - gp['t']) * 86400.0
    gp = gp[np.isfinite(gp['g_obs_time']) & np.isfinite(gp['g_flux']) & np.isfinite(gp['g_flux_error']) & (gp['g_flux'] > 0) & (gp['g_flux_error'] > 0) & (gp['g_n_obs'] > 0) & (gp['dt_s'].abs() < 90.0)].copy()
    gp = gp.sort_values('g_obs_time').reset_index(drop=True)
    ga = ga[ga['transit_id'].isin(set(gp['transit_id']))].sort_values('t').reset_index(drop=True)
    pe_ga, pn_ga = E19.earth_parallax_en(ga['t'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    pe_gp, pn_gp = E19.earth_parallax_en(gp['g_obs_time'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    ga['p_e'] = pe_ga; ga['p_n'] = pn_ga
    gp['p_e'] = pe_gp; gp['p_n'] = pn_gp
    return ga, gp, ccd, e_agis, int(n_agis)


def score_curve_task(args):
    rd_str, out_str, task_type, field, sid, asid, band, f16, ra, dec, gmag, t0c, te = args
    rd = pathlib.Path(rd_str)
    out_dir = pathlib.Path(out_str)
    cfg = json.loads(P22_CFG.read_text())
    try:
        od_all, o_info = R29.load_asassn_real_band(
            rd / 'raw_asassn', field, sid, band, ra, dec,
            t0_ref=t0c if task_type == 'WINDOW_3TE' else None,
            tE_ref=te if task_type == 'WINDOW_3TE' else None,
        )
        if task_type == 'WINDOW_3TE':
            od = od_all[np.abs(od_all['t'] - t0c) <= 3.0 * te].reset_index(drop=True)
            tag = f'REAL_{field}_{band}_t0{t0c}_tE{te}'
            fit_name = f'{field}_{sid}_{band}_t0{t0c}_tE{te}.npz'
        else:
            od = od_all
            tag = f'REAL_{field}_{band}_FULL'
            fit_name = f'{field}_{sid}_{band}_FULL.npz'

        aa = pd.read_csv(rd / 'raw_gaia' / f'{field}_{sid}_gaia_al.response', dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(rd / 'raw_gaia' / f'{field}_{sid}_gaia_g.response', dtype={'source_id': str, 'transit_id': str})
        ga, gp, ccd, e_agis, n_agis, gstats = D30.load_gaia_real_v5(aa, pp, ra, dec)
        jd = M19.build_joint_data(
            sid, tag, od, gp, ga,
            floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
            meta=dict(field=field, band=band, f_frac_16as=f16, asassn_star_id=asid,
                      agis_source_excess_noise_mas=e_agis, e_agis_mas=e_agis, n_agis_ccds=n_agis,
                      data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4_V5'),
        )
        jd.streams[0].survey = 'ASASSN_V3'
        jd.streams[0].band = band
        jd.ccd_df = ccd
        fit_path = (out_dir / 'fits' / fit_name) if (task_type == 'FULL_BAND_CURVE') else None
        ts = time.monotonic()
        res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=fit_path)
        return dict(
            mode=task_type, field=field, gaia_source_id=sid, asassn_star_id=asid,
            band=band, t0_tcb='' if t0c is None else t0c, tE_days='' if te is None else te,
            f_frac_16as=f16, gaia_g_mag=gmag, n_ground_used=len(od),
            **o_info, **gstats, **res,
            runner_seconds=round(time.monotonic() - ts, 3),
            data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4_V5',
        )
    except Exception as e:
        return dict(
            mode=task_type, field=field, gaia_source_id=sid, asassn_star_id=asid,
            band=band, t0_tcb='' if t0c is None else t0c, tE_days='' if te is None else te,
            f_frac_16as=f16, gaia_g_mag=gmag, status='error', candidate=False,
            reject_stage=f'loader_error:{e}', dchi2_joint_point=float('nan'),
            data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4_V5',
        )


def exact_one_sided_95_ub(n_stars):
    if n_stars <= 0:
        return 1.0
    return 1.0 - (0.05 ** (1.0 / n_stars))


def run(results_dir, workers=4):
    rd = pathlib.Path(results_dir)
    B28.verify_sha_lock(rd, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(rd, 'STAGE_B_LOCK.sha256')
    B28.verify_sha_lock(rd / 'sim_gate', 'SIM_LOCK.sha256')
    sim_summary = json.loads((rd / 'sim_gate' / 'summary.json').read_text())
    if not sim_summary.get('real_data_unseal_allowed'):
        raise RuntimeError('REFUSED: Stage C validation gate did not authorize unsealing real data!')

    out_dir = rd / 'real_search'
    (out_dir / 'fits').mkdir(parents=True, exist_ok=True)

    jq = pd.read_csv(rd / 'joint_qualified_windows.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})
    qual = jq[jq['f_frac_16as'] >= 0.80].copy().reset_index(drop=True)
    cohort = pd.read_csv(rd / 'cohort_lock.csv', dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    all_sids = set(cohort.index)
    unsealed_sids = sorted(set(qual['gaia_source_id'].astype(str)))
    sealed_sids = sorted(all_sids - set(unsealed_sids))

    # 1. Full-band (source_id, band) tasks
    pairs = sorted({(str(r.field), str(r.gaia_source_id), str(r.asassn_star_id), str(r.best_band), float(r.f_frac_16as)) for r in qual.itertuples(index=False)})
    full_jobs = []
    for field, sid, asid, band, f16 in pairs:
        m = cohort.loc[sid]
        full_jobs.append((str(rd), str(out_dir), 'FULL_BAND_CURVE', field, sid, asid, band, f16, float(m['gaia_ra']), float(m['gaia_dec']), float(m['gaia_g_mag']), None, None))

    # 2. Locked ±3*tE window tasks
    win_jobs = []
    for r in qual.itertuples(index=False):
        field = str(r.field); sid = str(r.gaia_source_id); asid = str(r.asassn_star_id)
        band = str(r.best_band); t0c = int(r.t0_tcb); te = int(r.tE_days); f16 = float(r.f_frac_16as)
        m = cohort.loc[sid]
        win_jobs.append((str(rd), str(out_dir), 'WINDOW_3TE', field, sid, asid, band, f16, float(m['gaia_ra']), float(m['gaia_dec']), float(m['gaia_g_mag']), t0c, te))

    print(f'[REAL-D] Unsealing {len(unsealed_sids)} isolated stars ({len(sealed_sids)} remain sealed): '
          f'{len(full_jobs)} full-band curves + {len(win_jobs)} locked windows.', flush=True)

    full_records = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(score_curve_task, j) for j in full_jobs]
        for i, f in enumerate(as_completed(futs), 1):
            full_records.append(f.result())
            if i % 20 == 0 or i == len(full_jobs):
                print(f'[REAL-FULL] {i}/{len(full_jobs)}', flush=True)

    win_records = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(score_curve_task, j) for j in win_jobs]
        for i, f in enumerate(as_completed(futs), 1):
            win_records.append(f.result())
            if i % 50 == 0 or i == len(win_jobs):
                print(f'[REAL-WIN] {i}/{len(win_jobs)}', flush=True)

    df_full = pd.DataFrame(full_records).sort_values(['field', 'gaia_source_id', 'band']).reset_index(drop=True)
    df_win = pd.DataFrame(win_records).sort_values(['field', 'gaia_source_id', 'band', 't0_tcb', 'tE_days']).reset_index(drop=True)
    df_full.to_csv(out_dir / 'real_full_band_scores.csv', index=False)
    df_win.to_csv(out_dir / 'real_window_scores.csv', index=False)

    # 3. Secondary diagnostic: run frozen Detector v4 on any v5 curve with dchi2_pt >= 10, candidate, or top 5 residuals
    cand_or_hi = df_full[(df_full['candidate'] == True) | (df_full['dchi2_joint_point'] >= 10.0)]
    top5 = df_full.sort_values('dchi2_joint_point', ascending=False).head(5)
    diag_keys = sorted({(r.field, r.gaia_source_id, r.band) for r in pd.concat([cand_or_hi, top5]).itertuples(index=False)})
    cfg = json.loads(P22_CFG.read_text())
    diag_rows = []
    for field, sid, band in diag_keys:
        m = cohort.loc[sid]
        ra, dec = float(m['gaia_ra']), float(m['gaia_dec'])
        od, _ = R29.load_asassn_real_band(rd / 'raw_asassn', field, sid, band, ra, dec)
        aa = pd.read_csv(rd / 'raw_gaia' / f'{field}_{sid}_gaia_al.response', dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(rd / 'raw_gaia' / f'{field}_{sid}_gaia_g.response', dtype={'source_id': str, 'transit_id': str})
        ga4, gp4, ccd4, e4, n4 = load_gaia_legacy_v4_from_df(aa, pp, ra, dec)
        jd4 = M19.build_joint_data(sid, f'V4DIAG_{field}_{band}', od, gp4, ga4, floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
                                   meta=dict(agis_source_excess_noise_mas=e4, e_agis_mas=e4, n_agis_ccds=n4))
        jd4.streams[0].survey = 'ASASSN_V3'; jd4.streams[0].band = band; jd4.ccd_df = ccd4
        r4 = D22.screen_joint_v4(jd4, delta_chi2_min=25.0, cfg=cfg)
        v5r = df_full[(df_full['gaia_source_id'] == sid) & (df_full['band'] == band)].iloc[0]
        diag_rows.append(dict(
            field=field, gaia_source_id=sid, band=band, gaia_g_mag=float(m['gaia_g_mag']),
            f_frac_16as=float(v5r['f_frac_16as']),
            n_ga_v4=len(ga4), n_ga_v5=int(v5r['n_AL']),
            v4_null_chi2_AL=round(float(r4['null_chi2_AL']), 3), v5_null_chi2_AL=round(float(v5r['null_chi2_AL']), 3),
            v4_dchi2_AL_null=round(float(r4['dchi2_AL_null']), 3), v5_dchi2_AL_null=round(float(v5r['dchi2_AL_null']), 3),
            v4_dchi2_G_null=round(float(r4['dchi2_G_null']), 3), v5_dchi2_G_null=round(float(v5r['dchi2_G_null']), 3),
            v4_dchi2_grd_null=round(float(r4['dchi2_ground_null']), 3), v5_dchi2_grd_null=round(float(v5r['dchi2_ground_null']), 3),
            v4_dchi2_joint_pt=round(float(r4['dchi2_joint_point']), 3), v5_dchi2_joint_pt=round(float(v5r['dchi2_joint_point']), 3),
            v4_candidate=bool(r4['candidate']), v5_candidate=bool(v5r['candidate']),
            v4_reject=str(r4['reject_stage']), v5_reject=str(v5r['reject_stage']),
        ))
    pd.DataFrame(diag_rows).to_csv(out_dir / 'v4_diagnostic_comparison.csv', index=False)

    n_cand_full = int(df_full['candidate'].sum())
    n_cand_win = int(df_win['candidate'].sum())
    n_err_full = int(df_full['status'].ne('evaluated').sum())
    n_err_win = int(df_win['status'].ne('evaluated').sum())
    n_cand_stars = len(set(df_full[df_full['candidate']]['gaia_source_id']) | set(df_win[df_win['candidate']]['gaia_source_id']))
    ub95 = exact_one_sided_95_ub(len(unsealed_sids)) if n_cand_stars == 0 else None

    summary = dict(
        data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4_ONE_SHOT_FROZEN_V5',
        environment=dict(
            python=platform.python_version(), platform=platform.platform(),
            numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
            openblas_num_threads=os.environ.get('OPENBLAS_NUM_THREADS', ''),
            omp_num_threads=os.environ.get('OMP_NUM_THREADS', ''),
        ),
        detector='phase30_detector.screen_joint_v5 (GDR4 NSS cf in {0,8192}, n_ccd>=2; frozen v4 thresholds, delta_chi2_min=25.0)',
        unsealed_stars=len(unsealed_sids),
        sealed_stars_remaining=len(sealed_sids),
        full_band_curves_scored=len(df_full),
        full_band_errors=n_err_full,
        full_band_candidates=n_cand_full,
        locked_windows_scored=len(df_win),
        locked_window_errors=n_err_win,
        locked_window_candidates=n_cand_win,
        candidate_stars=n_cand_stars,
        exact_onesided_95_iid_ub=round(ub95, 5) if ub95 is not None else None,
        exact_onesided_95_iid_ub_pct=round(100.0 * ub95, 2) if ub95 is not None else None,
        full_band_reject_stages=df_full['reject_stage'].value_counts().to_dict(),
        locked_window_reject_stages=df_win['reject_stage'].value_counts().to_dict(),
        v4_diagnostic_curves=len(diag_rows),
        v4_diagnostic_candidates=sum(d['v4_candidate'] for d in diag_rows),
        survey_ready=False,
        detection_claim=False if n_cand_stars == 0 else 'PENDING_INDEPENDENT_VETTING',
    )
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== PHASE 30 STAGE D REAL-DATA SEARCH COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)
    if diag_rows:
        print('\n--- Top residual / v4 diagnostic comparison ---')
        print(pd.DataFrame(diag_rows).to_string(index=False))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', type=pathlib.Path, default=pathlib.Path('03_validation/phase30/results'))
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    run(args.results, workers=args.workers)
