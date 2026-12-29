"""Phase 29 Stage D: Conditional one-shot real-data search on crowding-qualified (f_frac_16as >= 0.50) joint-rich windows.

ONLY executes if sim_gate/summary.json confirms real_data_unseal_allowed == True AND SIM_LOCK.sha256 passes.
Unseals ONLY the 3 crowding-qualified stars (14 locked windows; 5 distinct (source_id, band) curves:
3 V-band + 2 g-band). The remaining 72 Phase 28 witnesses remain 100% SEALED.

Uses frozen Detector v4 (phase22_detector.screen_joint_v4, phase22_config.json, delta_chi2_min=25.0)
with zero tuning on real data.
"""
import argparse, csv, hashlib, io, json, math, os, pathlib, platform, sys, time, zipfile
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
from prepare import arr, fit_agis, DAY_NS

P28_RAW_ZIP = pathlib.Path('archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip')
P28_COHORT = pathlib.Path('03_validation/phase28/results/cohort_lock.csv')
P22_CFG = pathlib.Path('03_validation/phase22/phase22_config.json')
ASASSN_Q5_MASK = 0x617
FLOOR_F_OPT = 0.005
FLOOR_F_G = 0.005
FLOOR_A_G = 0.15


def load_asassn_real_band(raw_dir, tile, sid, band, ra, dec, t0_ref=None, tE_ref=None):
    """Load real ASAS-SN V3 reduced-image flux for ONE qualified (source_id, band) curve."""
    path = raw_dir / f'{tile}_{sid}_asassn_lc.response'
    text = path.read_bytes().decode('utf-8', 'replace')
    body = [ln for ln in text.splitlines() if ln and not ln.startswith('#')]
    rows = []
    for r in csv.DictReader(body):
        if r['band'].strip() != band:
            continue
        det = str(r['detected']).strip().lower() in ('true', '1', 't')
        if not det:
            continue
        try:
            q = int(r['quality'], 0) if r['quality'] != '' else 0
            bjd = float(r['bjd'])
            mag = float(r['mag'])
            me = float(r['mag_err'])
            flx = float(r['flux'])
            fe = float(r['flux_err'])
        except (ValueError, TypeError):
            continue
        if (q & ASASSN_Q5_MASK) != 0:
            continue
        if not (math.isfinite(bjd) and math.isfinite(mag) and math.isfinite(me) and math.isfinite(flx) and math.isfinite(fe)):
            continue
        if not (0.0 < me < 1.0 and fe > 0.0 and flx > 0.0):
            continue
        mjd = bjd - 2400000.5
        rows.append((mjd, flx, fe, me, r['curve'].strip(), r['aperture'].strip()))
    df = pd.DataFrame(rows, columns=['mjd', 'flux_mjy', 'flux_err_mjy', 'mag_err', 'curve', 'aperture'])
    # Deduplicate exact timestamp (keep smallest error)
    df = df.sort_values(['mjd', 'flux_err_mjy']).drop_duplicates(subset=['mjd'], keep='first').sort_values('mjd').reset_index(drop=True)
    # 0.5-day inverse-variance binning (matching Phase 19 KMTNet convention)
    bins = np.floor(df['mjd'].to_numpy(float) * 2.0).astype(np.int64)
    mjd_b, f_b, fe_b = [], [], []
    for b_id in np.unique(bins):
        m = bins == b_id
        fl_v = df['flux_mjy'].to_numpy(float)[m]
        er_v = df['flux_err_mjy'].to_numpy(float)[m]
        w = 1.0 / (er_v ** 2)
        mjd_b.append(float(np.sum(df['mjd'].to_numpy(float)[m] * w) / np.sum(w)))
        f_b.append(float(np.sum(fl_v * w) / np.sum(w)))
        fe_b.append(float(np.sqrt(1.0 / np.sum(w))))
    mjd_arr = np.asarray(mjd_b, dtype=float)
    f_arr = np.asarray(f_b, dtype=float)
    fe_arr = np.asarray(fe_b, dtype=float)
    t_arr = mjd_arr - 55197.0

    # Baseline reference: median outside target window if given, else overall median
    if t0_ref is not None and tE_ref is not None:
        out_m = np.abs(t_arr - float(t0_ref)) > float(tE_ref)
        f_ref = float(np.median(f_arr[out_m])) if int(out_m.sum()) >= 20 else float(np.median(f_arr))
    else:
        f_ref = float(np.median(f_arr))
    f_rel = f_arr / f_ref
    fe_rel = np.hypot(fe_arr / f_ref, FLOOR_F_OPT * np.maximum(f_rel, 1.0))

    # Consecutive-pair MAD white-noise scale factor (Yee+ 2012, identical to Phase 19)
    k_p2p, n_pairs = E19.p2p_norm_mad(t_arr, f_rel, fe_rel, max_dt_d=5.0, min_pairs=15)
    mad_scale = float(np.clip(max(1.0, k_p2p), 1.0, 20.0)) if np.isfinite(k_p2p) else 1.0
    fe_cal = fe_rel * mad_scale

    # Exact Gaia TCB days passed to earth_parallax_en (do NOT add JD_GAIA_EPOCH!)
    pe, pn = E19.earth_parallax_en(t_arr, ra, dec, observer_au_scale=1.0)
    od = pd.DataFrame(dict(
        hjd=mjd_arr + 2400000.5, t=t_arr, flux=f_rel, flux_err=fe_cal, p_e=pe, p_n=pn,
    ))
    return od, dict(n_raw_clean=len(df), n_binned=len(od), f_ref_mjy=f_ref, k_p2p=k_p2p, n_p2p_pairs=n_pairs, mad_scale=mad_scale)


def load_gaia_real(tile, sid, ra, dec):
    """Load real Gaia DR4 epoch astrometry & photometry from archived Phase 28 receipts, matching prepare.py."""
    with zipfile.ZipFile(P28_RAW_ZIP) as zf:
        with zf.open(f'raw_gaia/{tile}_{sid}_gaia_al.response') as f:
            aa = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
        with zf.open(f'raw_gaia/{tile}_{sid}_gaia_g.response') as f:
            pp = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})

    ccd_rows = []
    for r in aa.itertuples(index=False):
        t = arr(r.obs_time_tcb) / DAY_NS
        tb = t + float(r.obs_time_bary_corr) / DAY_NS
        phi = np.deg2rad(arr(r.scan_pos_angle))
        w = arr(r.centroid_pos_al)
        sig = arr(r.centroid_pos_error_al)
        flag = arr(r.ccd_proc_flags)
        agis = arr(r.used_by_agis_al, bool)
        tf = int(r.transit_proc_flags) & 65535
        en = float(r.agis_source_excess_noise)
        clean_tr = not (bool(tf & 32768) or ((tf >> 4) & 7) == 0 or not np.isfinite(r.obs_time_bary_corr) or bool(r.multipeak) or bool(r.blended) or not np.isfinite(en) or en < 0)
        for i in range(10):
            cf = int(flag[i]) & 65535 if np.isfinite(flag[i]) else 65535
            cl = clean_tr and i > 0 and (cf & 15) in (0, 4, 9) and not (cf & (32 | 1024)) and np.isfinite([tb[i], phi[i], w[i], sig[i], r.parallax_factor_al, r.parallax_factor_ac]).all() and sig[i] > 0 and abs(w[i]) < 1e5
            ccd_rows.append(dict(
                transit_id=str(r.transit_id), ccd=i, t_native=t[i], t=tb[i], w=w[i], sigma=sig[i],
                sin=np.sin(phi[i]), cos=np.cos(phi[i]), scan_deg=np.rad2deg(phi[i]),
                parallax_factor_al=float(r.parallax_factor_al), parallax_factor_ac=float(r.parallax_factor_ac),
                excess_noise=en, agis=bool(agis[i]), transit_flag=tf, ccd_flag=cf, clean=cl,
            ))
    ccd = pd.DataFrame(ccd_rows)
    coef, n_agis = fit_agis(ccd)
    clean = ccd[ccd['clean']].copy()
    from prepare import matrix
    resid = clean['w'].to_numpy() - matrix(clean) @ coef
    scat = float(np.std(resid, ddof=1))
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

    gp = pp[pp['transit_id'].isin(set(ga['transit_id']))].copy()
    gp = gp.merge(ga[['transit_id', 't']], on='transit_id', how='inner')
    gp['dt_s'] = (gp['g_obs_time'] - gp['t']) * 86400.0
    gp = gp[np.isfinite(gp['g_obs_time']) & np.isfinite(gp['g_flux']) & np.isfinite(gp['g_flux_error']) & (gp['g_flux'] > 0) & (gp['g_flux_error'] > 0) & (gp['g_n_obs'] > 0) & (gp['dt_s'].abs() < 90.0)].copy()
    gp = gp.sort_values('g_obs_time').reset_index(drop=True)
    ga = ga[ga['transit_id'].isin(set(gp['transit_id']))].sort_values('t').reset_index(drop=True)

    # Exact Gaia TCB days to earth_parallax_en
    pe_ga, pn_ga = E19.earth_parallax_en(ga['t'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    pe_gp, pn_gp = E19.earth_parallax_en(gp['g_obs_time'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    ga['p_e'] = pe_ga; ga['p_n'] = pn_ga
    gp['p_e'] = pe_gp; gp['p_n'] = pn_gp
    return ga, gp, ccd, e_agis, n_agis


def run(results_dir):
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
    qual = jq[jq['f_frac_16as'] >= 0.50].copy().reset_index(drop=True)
    cohort = pd.read_csv(P28_COHORT, dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    cfg = json.loads(P22_CFG.read_text())

    # 1. Score all 5 unique (source_id, band) FULL curves (exact 1-shot frozen Detector v4)
    pairs = sorted({(str(r.tile), str(r.gaia_source_id), str(r.asassn_star_id), str(r.best_band), float(r.f_frac_16as)) for r in qual.itertuples(index=False)})
    full_records = []
    for tile, sid, asid, band, f16 in pairs:
        meta = cohort.loc[sid]
        ra, dec = float(meta['gaia_ra']), float(meta['gaia_dec'])
        od, o_info = load_asassn_real_band(rd / 'raw_asassn', tile, sid, band, ra, dec)
        ga, gp, ccd, e_agis, n_agis = load_gaia_real(tile, sid, ra, dec)
        jd = M19.build_joint_data(
            sid, f'REAL_{tile}_{band}_FULL', od, gp, ga,
            floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
            meta=dict(tile=tile, band=band, f_frac_16as=f16, asassn_star_id=asid,
                      agis_source_excess_noise_mas=e_agis, e_agis_mas=e_agis, n_agis_ccds=n_agis,
                      data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4'),
        )
        jd.streams[0].survey = 'ASASSN_V3'
        jd.streams[0].band = band
        jd.ccd_df = ccd
        fit_path = out_dir / 'fits' / f'{tile}_{sid}_{band}_FULL.npz'
        t0 = time.monotonic()
        res = D22.screen_joint_v4(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=fit_path)
        rec = dict(
            mode='FULL_BAND_CURVE', tile=tile, gaia_source_id=sid, asassn_star_id=asid,
            band=band, t0_tcb='', tE_days='', f_frac_16as=f16, gaia_g_mag=float(meta['gaia_g_mag']),
            **o_info, n_agis_ccds=n_agis, **res,
            runner_seconds=round(time.monotonic() - t0, 3),
            data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4',
        )
        full_records.append(rec)
        print(f'[REAL-FULL] {tile} {sid} {band} f16={f16:.3f}: status={res["status"]} cand={res["candidate"]} reject={res["reject_stage"]} dchi2_pt={res.get("dchi2_joint_point")}', flush=True)

    # 2. Score each of the 14 locked joint-rich windows with ground sliced to [t0-3*tE, t0+3*tE] (out-of-window baseline retained via full Gaia + +-3*tE ground)
    win_records = []
    for r in qual.itertuples(index=False):
        tile = str(r.tile); sid = str(r.gaia_source_id); asid = str(r.asassn_star_id)
        band = str(r.best_band); t0c = int(r.t0_tcb); te = int(r.tE_days); f16 = float(r.f_frac_16as)
        meta = cohort.loc[sid]
        ra, dec = float(meta['gaia_ra']), float(meta['gaia_dec'])
        od_all, o_info = load_asassn_real_band(rd / 'raw_asassn', tile, sid, band, ra, dec, t0_ref=t0c, tE_ref=te)
        # Keep ±3*tE ground window (includes >=10 outside nights per 12/3/3/10 rule + local baseline!)
        od = od_all[np.abs(od_all['t'] - t0c) <= 3.0 * te].reset_index(drop=True)
        ga, gp, ccd, e_agis, n_agis = load_gaia_real(tile, sid, ra, dec)
        jd = M19.build_joint_data(
            sid, f'REAL_{tile}_{band}_t0{t0c}_tE{te}', od, gp, ga,
            floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
            meta=dict(tile=tile, band=band, t0_tcb=t0c, tE_days=te, f_frac_16as=f16, asassn_star_id=asid,
                      agis_source_excess_noise_mas=e_agis, e_agis_mas=e_agis, n_agis_ccds=n_agis,
                      data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4'),
        )
        jd.streams[0].survey = 'ASASSN_V3'
        jd.streams[0].band = band
        jd.ccd_df = ccd
        fit_path = out_dir / 'fits' / f'{tile}_{sid}_{band}_t0{t0c}_tE{te}.npz'
        ts = time.monotonic()
        res = D22.screen_joint_v4(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=fit_path)
        rec = dict(
            mode='WINDOW_3TE', tile=tile, gaia_source_id=sid, asassn_star_id=asid,
            band=band, t0_tcb=t0c, tE_days=te, f_frac_16as=f16, gaia_g_mag=float(meta['gaia_g_mag']),
            n_ground_window=len(od), **o_info, n_agis_ccds=n_agis, **res,
            runner_seconds=round(time.monotonic() - ts, 3),
            data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4',
        )
        win_records.append(rec)
        print(f'[REAL-WIN] {tile} {sid} {band} t0={t0c} tE={te}: status={res["status"]} cand={res["candidate"]} reject={res["reject_stage"]} dchi2_pt={res.get("dchi2_joint_point")}', flush=True)

    full_df = pd.DataFrame(full_records)
    win_df = pd.DataFrame(win_records)
    full_df.to_csv(out_dir / 'real_full_band_scores.csv', index=False)
    win_df.to_csv(out_dir / 'real_window_scores.csv', index=False)

    summary = dict(
        data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4_ONE_SHOT_FROZEN_V4',
        environment=dict(
            python=platform.python_version(), platform=platform.platform(),
            numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
            openblas_num_threads=os.environ.get('OPENBLAS_NUM_THREADS', ''),
            omp_num_threads=os.environ.get('OMP_NUM_THREADS', ''),
        ),
        detector='phase22_detector.screen_joint_v4 (frozen phase22_config.json, delta_chi2_min=25.0)',
        unsealed_stars=len({p[1] for p in pairs}),
        sealed_stars_remaining=75 - len({p[1] for p in pairs}),
        full_band_curves_scored=len(full_df),
        full_band_errors=int(full_df['status'].ne('evaluated').sum()),
        full_band_candidates=int(full_df['candidate'].sum()),
        locked_windows_scored=len(win_df),
        locked_window_errors=int(win_df['status'].ne('evaluated').sum()),
        locked_window_candidates=int(win_df['candidate'].sum()),
        full_band_reject_stages=full_df['reject_stage'].value_counts().to_dict(),
        locked_window_reject_stages=win_df['reject_stage'].value_counts().to_dict(),
        detection_claim=bool(full_df['candidate'].sum() > 0 or win_df['candidate'].sum() > 0),
    )
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== PHASE 29 REAL-DATA SEARCH COMPLETE ===')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', type=pathlib.Path, default=pathlib.Path('03_validation/phase29/results'))
    args = ap.parse_args()
    run(args.results)
