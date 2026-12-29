"""Phase 30 Detector v5: Gaia DR4 official NSS CCD flag filter (cf in {0, 8192}) and multi-CCD (>=2 AF) guard.

Leaves frozen phase22_detector.py and phase22_config.json strictly untouched.
Reuses every statistical detection & anti-confound threshold of Detector v4 unchanged,
adding ONLY the preregistered Gaia DR4 AF CCD quality guard motivated by Phase 29
Stage D (transit 117411436704600158, ccd_proc_flags=528=0x210) and ESA GDR4 NSS
preprocessing (arXiv:2612.02820v1):
  - Retain ONLY AF CCDs (i in 1..9) with ccd_proc_flags in {0, 8192}.
  - Require >= 2 retained AF CCDs per transit.
  - Do NOT filter on used_by_agis_al (preserves large genuine astrometric microlensing excursions).
  - Pair epoch G photometry strictly with surviving clean AL transit_ids (|dt| < 90 s).
"""
import math
import pathlib
import statistics
import numpy as np
import pandas as pd

import phase19_ephem as E19
import phase22_detector as D22
from prepare import arr, fit_agis, matrix, DAY_NS

ALLOWED_CCD_FLAGS_V5 = (0, 8192)  # 0x0 nominal, 0x2000 benign AF1 flag (GDR4 NSS, arXiv:2612.02820v1)
MIN_AF_CCDS_V5 = 2


def is_clean_ccd_flag_v5(cf):
    return int(cf) in ALLOWED_CCD_FLAGS_V5


def gaia_transits_v5(a_rows, g_rows, sid):
    """Signal-blind Gaia DR4 paired transit extractor with Detector v5 CCD guard (no centroid/flux read)."""
    if not a_rows or not g_rows:
        raise ValueError('empty epoch response')
    for table in (a_rows, g_rows):
        if any(x['source_id'] != sid for x in table) or len({x['transit_id'] for x in table}) != len(table):
            raise ValueError('mixed IDs or duplicates')
    al = {}
    n_dropped_flag_or_single = 0
    for r in a_rows:
        try:
            tf = int(r['transit_proc_flags']) & 65535
            corr = float(r['obs_time_bary_corr'])
            en = float(r['agis_source_excess_noise'])
            mp = str(r['multipeak']).strip().lower() in ('true', '1', 't')
            bl = str(r['blended']).strip().lower() in ('true', '1', 't')
            if (tf & 32768) or ((tf >> 4) & 7) == 0 or mp or bl or not math.isfinite(corr) or not math.isfinite(en) or en < 0:
                continue
            t = [float(z.strip()) if z.strip().lower() not in ('', 'null', 'none') else math.nan for z in r['obs_time_tcb'].strip('()[]').split(',')]
            phi = [float(z.strip()) if z.strip().lower() not in ('', 'null', 'none') else math.nan for z in r['scan_pos_angle'].strip('()[]').split(',')]
            sig = [float(z.strip()) if z.strip().lower() not in ('', 'null', 'none') else math.nan for z in r['centroid_pos_error_al'].strip('()[]').split(',')]
            fl = [float(z.strip()) if z.strip().lower() not in ('', 'null', 'none') else math.nan for z in r['ccd_proc_flags'].strip('()[]').split(',')]
            if not (len(t) == len(phi) == len(sig) == len(fl) == 10):
                continue
            selected = []
            for i in range(1, 10):
                if not all(math.isfinite(v) for v in (t[i], phi[i], sig[i], fl[i])) or sig[i] <= 0:
                    continue
                cf = int(fl[i]) & 65535
                if not is_clean_ccd_flag_v5(cf):
                    continue
                selected.append(((t[i] + corr) / DAY_NS, math.radians(phi[i]), 1.0 / (sig[i] ** 2)))
            if len(selected) < MIN_AF_CCDS_V5:
                if selected or any(math.isfinite(fl[i]) for i in range(1, 10)):
                    n_dropped_flag_or_single += 1
                continue
            wt = sum(x[2] for x in selected)
            tbar = sum(x[0] * x[2] for x in selected) / wt
            ang = math.degrees(math.atan2(sum(math.sin(x[1]) * x[2] for x in selected), sum(math.cos(x[1]) * x[2] for x in selected))) % 180.0
            al[r['transit_id']] = (tbar, ang, math.sqrt(1.0 / wt + en ** 2), len(selected), en)
        except (ValueError, TypeError, KeyError, OverflowError):
            continue
    gp = {}
    for r in g_rows:
        try:
            t = float(r['g_obs_time']); err = float(r['g_flux_error']); n = float(r['g_n_obs'])
        except (ValueError, TypeError):
            continue
        if all(math.isfinite(v) for v in (t, err, n)) and err > 0 and n > 0:
            gp[r['transit_id']] = (t, err, int(n))
    rows = []
    for k, (t, ang, sig, n, en) in al.items():
        if k not in gp or abs(t - gp[k][0]) * 86400.0 >= 90.0:
            continue
        gt, ge, gn = gp[k]
        rows.append(dict(
            source_id=sid, transit_id=k, al_tcb_day=t, scan_axial_deg=ang,
            al_sigma_mas=sig, n_ccd=n, excess_noise_mas=en,
            g_tcb_day=gt, g_flux_error=ge, g_n_obs=gn,
        ))
    return sorted(rows, key=lambda r: (r['al_tcb_day'], int(r['transit_id']))), len(al), len(gp), n_dropped_flag_or_single


def load_gaia_real_v5(aa_df, pp_df, ra, dec):
    """Build real Gaia DR4 (ga, gp, ccd, e_agis, n_agis, stats) using Detector v5 AF CCD filter."""
    ccd_rows = []
    n_tr_dropped_v5 = 0
    n_tr_clean_header = 0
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
        if clean_tr:
            n_tr_clean_header += 1
        tr_clean_count = 0
        for i in range(10):
            cf = int(flag[i]) & 65535 if np.isfinite(flag[i]) else 65535
            cl = (
                clean_tr and i > 0 and is_clean_ccd_flag_v5(cf)
                and np.isfinite([tb[i], phi[i], w[i], sig[i], r.parallax_factor_al, r.parallax_factor_ac]).all()
                and sig[i] > 0 and abs(w[i]) < 1e5
            )
            if cl:
                tr_clean_count += 1
            ccd_rows.append(dict(
                transit_id=str(r.transit_id), ccd=i, t_native=t[i], t=tb[i], w=w[i], sigma=sig[i],
                sin=np.sin(phi[i]), cos=np.cos(phi[i]), scan_deg=np.rad2deg(phi[i]),
                parallax_factor_al=float(r.parallax_factor_al), parallax_factor_ac=float(r.parallax_factor_ac),
                excess_noise=en, agis=bool(agis[i]), transit_flag=tf, ccd_flag=cf, clean=cl,
            ))
        if clean_tr and tr_clean_count < MIN_AF_CCDS_V5:
            n_tr_dropped_v5 += 1

    ccd = pd.DataFrame(ccd_rows)
    # Require >= MIN_AF_CCDS_V5 per transit BEFORE AGIS residual clip
    clean0 = ccd[ccd['clean']].copy()
    good_tids_pre = clean0.groupby('transit_id').size()
    good_tids_pre = set(good_tids_pre[good_tids_pre >= MIN_AF_CCDS_V5].index)
    ccd['clean'] = ccd['clean'] & ccd['transit_id'].isin(good_tids_pre)

    coef, n_agis = fit_agis(ccd)
    clean = ccd[ccd['clean']].copy()
    if len(clean) >= 5:
        resid = clean['w'].to_numpy() - matrix(clean) @ coef
        scat = float(np.std(resid, ddof=1))
        if math.isfinite(scat) and scat > 0:
            clean = clean.loc[np.abs(resid - np.median(resid)) <= 5.0 * scat].copy()
    # Enforce >= MIN_AF_CCDS_V5 after 5-sigma clip as well
    counts_post = clean.groupby('transit_id').size()
    keep_tids_post = set(counts_post[counts_post >= MIN_AF_CCDS_V5].index)
    clean = clean[clean['transit_id'].isin(keep_tids_post)].copy()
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
    ga = pd.DataFrame(tr_rows).sort_values('t').reset_index(drop=True) if tr_rows else pd.DataFrame(columns=['transit_id', 't'])

    gp = pp_df[pp_df['transit_id'].astype(str).isin(set(ga['transit_id']))].copy()
    gp['transit_id'] = gp['transit_id'].astype(str)
    gp = gp.merge(ga[['transit_id', 't']], on='transit_id', how='inner')
    gp['dt_s'] = (gp['g_obs_time'] - gp['t']) * 86400.0
    gp = gp[
        np.isfinite(gp['g_obs_time']) & np.isfinite(gp['g_flux']) & np.isfinite(gp['g_flux_error'])
        & (gp['g_flux'] > 0) & (gp['g_flux_error'] > 0) & (gp['g_n_obs'] > 0) & (gp['dt_s'].abs() < 90.0)
    ].copy()
    gp = gp.sort_values('g_obs_time').reset_index(drop=True)
    ga = ga[ga['transit_id'].isin(set(gp['transit_id']))].sort_values('t').reset_index(drop=True)

    # Exact Gaia TCB days to earth_parallax_en (do NOT add JD_GAIA_EPOCH!)
    pe_ga, pn_ga = E19.earth_parallax_en(ga['t'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    pe_gp, pn_gp = E19.earth_parallax_en(gp['g_obs_time'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    ga['p_e'] = pe_ga; ga['p_n'] = pn_ga
    gp['p_e'] = pe_gp; gp['p_n'] = pn_gp
    stats = dict(
        n_tr_clean_header=n_tr_clean_header,
        n_tr_dropped_v5_flags_or_single=n_tr_dropped_v5,
        n_ga_paired=len(ga),
        n_agis_ccds=int(n_agis),
    )
    return ga, gp, ccd, e_agis, int(n_agis), stats


def screen_joint_v5(jd_raw, delta_chi2_min=25.0, cfg=None, evidence_dir=None, fit_path=None):
    """Run Detector v5: identical statistical gates to frozen Detector v4, enforcing v5 CCD provenance."""
    res = D22.screen_joint_v4(jd_raw, delta_chi2_min=delta_chi2_min, cfg=cfg, evidence_dir=evidence_dir, fit_path=fit_path)
    res['detector_version'] = 'v5_gdr4_nss_ccd_0_8192_nccd2'
    return res
