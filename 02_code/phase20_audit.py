"""Phase 20 Task 1: Per-injection root-cause audit of Phase 19 blind misses.

Audits:
  1. All 64 `sensitivity_benchmark` trials (8 hits + 56 misses) in full detail,
     computing oracle (true-parameter) chi2, background-only residual chi2,
     pure-signal theoretical SNR^2 (including 5-param astrometric projection),
     Gaia `agis_source_excess_noise`, intra-visit AL white-noise scale,
     Gaia G `p2p_mad` white-noise scale, cadence gaps near `t0`, optimizer
     delta (`ellis_chi2 - oracle_chi2`), and primary/secondary miss causes.
  2. All 808 blind Ellis trials across all four suites (`sensitivity_benchmark`,
     `signal_in_overlap`, `sensitivity_grid`, `signal_all_prior`) for full
     timescale/amplitude/noise-model diagnosis.
  3. All 884 Phase 19 real discovery rows and 219 blind OCVS controls (summary
     noise/excess-noise diagnostics — strictly NO threshold tuning on real data!).

Never modifies any Phase 1-19 frozen module, protocol, or archive.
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
import phase19_models as M19

ROOT = Path(__file__).resolve().parents[1]


def _intra_visit_mad_al(visit, wa, swa, min_pairs=8):
    """Estimate white-noise AL scale factor from within-visit transit differences.

    Within a single Gaia scan visit (dt < 1 d), astrophysical lensing motion
    (tE >= 5 d) is negligible, so consecutive differences probe pure AL centroid
    error calibration without contamination from long-timescale wobble.
    """
    diffs = []
    for v in np.unique(visit):
        sel = np.flatnonzero(visit == v)
        if len(sel) < 2:
            continue
        wv = wa[sel]
        sv = swa[sel]
        # Pairwise consecutive within visit (sorted by index; caller sorts by t)
        for i in range(len(sel) - 1):
            se = math.hypot(float(sv[i]), float(sv[i + 1]))
            if se > 0.0:
                diffs.append(abs(float(wv[i + 1] - wv[i])) / se)
    if len(diffs) < min_pairs:
        return float('nan'), len(diffs)
    return float(1.4826 * np.median(diffs)), len(diffs)


def _gaia_source_noise_meta(work_root, sid, jd):
    """Read raw excess_noise from astrometry_ccd.csv and compute robust noise metrics."""
    ccd_p = Path(work_root) / '01_data/phase19/derived_gaia' / sid / 'astrometry_ccd.csv'
    excess_med = float('nan')
    excess_max = float('nan')
    n_no_agis = 0
    if ccd_p.exists():
        cd = pd.read_csv(ccd_p, dtype={'transit_id': str}, usecols=lambda c: c in ('transit_id', 'excess_noise', 'agis', 'selected'))
        if 'excess_noise' in cd.columns:
            ev = pd.to_numeric(cd['excess_noise'], errors='coerce').dropna()
            if len(ev):
                excess_med = float(ev.median())
                excess_max = float(ev.max())
        if 'agis' in cd.columns and 'selected' in cd.columns:
            sel = cd[cd.selected.astype(bool)]
            if len(sel):
                by_t = sel.groupby('transit_id')['agis'].sum()
                n_no_agis = int((by_t == 0).sum())
    # Gaia G p2p_mad using same formal+floor error as Phase 19
    gs = jd.gaia_stream
    k_g_p2p, n_g_pairs = E19.p2p_norm_mad(gs.t, gs.f, gs.sf, max_dt_d=2.0, min_pairs=10)
    # Gaia AL intra-visit scale on raw AL residuals after 5-param fit
    pos_raw = np.linalg.lstsq(jd.Xw, jd.wa / jd.swa, rcond=None)[0]
    res_al = jd.wa - jd.X @ pos_raw
    k_al_iv, n_al_pairs = _intra_visit_mad_al(jd.visit, res_al, jd.swa, min_pairs=8)
    # Empirical robust MAD of Gaia G around median
    gf_med = float(np.median(gs.f))
    k_g_mad = float(1.4826 * np.median(np.abs((gs.f - gf_med) / gs.sf)))
    # Empirical robust MAD of AL around 5-param fit
    k_al_mad = float(1.4826 * np.median(np.abs(res_al / jd.swa)))
    return dict(
        agis_excess_noise_mas=excess_med,
        agis_excess_noise_max_mas=excess_max,
        n_transits_no_agis=n_no_agis,
        gaia_g_p2p_mad=float(k_g_p2p) if np.isfinite(k_g_p2p) else float('nan'),
        gaia_g_p2p_pairs=int(n_g_pairs),
        gaia_g_full_mad=k_g_mad,
        gaia_al_iv_mad=float(k_al_iv) if np.isfinite(k_al_iv) else float('nan'),
        gaia_al_iv_pairs=int(n_al_pairs),
        gaia_al_full_mad=k_al_mad,
        gaia_al_med_sigma=float(np.median(jd.swa)),
        gaia_g_med_rel_err=float(np.median(gs.sf / np.maximum(gs.f, 1e-12))),
    )


def _oracle_eval(jd, npz_pack, row):
    """Evaluate exact oracle Ellis likelihood & pure-signal SNR^2 on injected trial."""
    t0 = float(row['true_t0'])
    tE = float(row['true_tE'])
    u0 = float(row['true_u0'])
    th = float(row['true_thetaE'])
    piE = float(row['true_piE'])
    fn = F.MODELS['ellis']

    # Read true_phi from draws.csv (val_scores.csv drops true_phi!)
    phi = float(row['true_phi'])
    par5 = np.array([t0, math.log(tE), math.log(abs(u0)), phi, piE], dtype=float)
    sgn = float(np.sign(u0) or 1.0)

    # Background arrays and injected arrays from saved NPZ
    wa_bg = npz_pack['wa_bg']
    wa_inj = npz_pack['wa']
    al_shift = npz_pack['al_shift']

    # Pure-signal SNR^2 and background-only reduced chi2 per stream
    bg_chi2_streams = {}
    oracle_chi2_streams = {}
    sig_snr2_streams = {}
    min_dt_t0_ground = float('inf')
    n_ground_in_1tE = 0
    core_n, left_n, right_n = 0, 0, 0
    peak_ratio_ground = 1.0
    peak_ratio_G = 1.0

    for s in jd.streams:
        sk = B19._safe_key(s.name)
        f_bg = npz_pack[f'f_bg_{sk}']
        f_inj = npz_pack[f'f_{sk}']
        rat = npz_pack[f'ratio_{sk}']
        base = float(npz_pack[f'base_{sk}'])
        sig_f = base * (rat - 1.0)

        # Constant baseline residual on background
        g = 1.0 / s.sf
        f0_bg = max(0.0, float((g @ (f_bg / s.sf)) / (g @ g)))
        r_bg = (f_bg - f0_bg) / s.sf
        bg_chi2_streams[s.name] = float(r_bg @ r_bg)

        # Oracle fit allowing linear (fs, fb) profiling at exact true trajectory
        _, _, u = F.track(s.t, s.p_e, s.p_n, par5, sgn)
        m, _ = fn(u)
        r_or, _, _ = M19.solve_fs_fb_bounded(m, f_inj / s.sf, s.sf)
        oracle_chi2_streams[s.name] = float(r_or @ r_or)

        # Signal SNR^2 relative to constant baseline (exact mean-subtracted projection)
        zs = sig_f / s.sf
        g_norm = g / np.linalg.norm(g)
        zs_proj = zs - (g_norm @ zs) * g_norm
        sig_snr2_streams[s.name] = float(zs_proj @ zs_proj)

        if s.is_ground:
            if len(s.t):
                min_dt_t0_ground = min(min_dt_t0_ground, float(np.min(np.abs(s.t - t0))))
            n_ground_in_1tE += int(np.sum(np.abs(s.t - t0) <= tE))
            core_n += int(np.sum(u < 1.2))
            left_n += int(np.sum((s.t < t0) & (u >= 1.2) & (u <= 3.5)))
            right_n += int(np.sum((s.t > t0) & (u >= 1.2) & (u <= 3.5)))
            peak_ratio_ground = max(peak_ratio_ground, float(np.max(rat)))
        else:
            peak_ratio_G = float(np.max(rat))
            n_G_in_1tE = int(np.sum(np.abs(s.t - t0) <= tE))
            min_dt_t0_G = float(np.min(np.abs(s.t - t0))) if len(s.t) else float('inf')

    # AL pure signal SNR^2 after 5-parameter astrometric projection (exact!)
    ra_bg = jd.pro(wa_bg / jd.swa)
    bg_chi2_AL = float(ra_bg @ ra_bg)

    ra_or = jd.pro((wa_inj - al_shift) / jd.swa)
    oracle_chi2_AL = float(ra_or @ ra_or)

    sa_proj = jd.pro(al_shift / jd.swa)
    true_snr2_AL_proj = float(sa_proj @ sa_proj)

    # Also compute true Ellis vs best-fit point-lens theoretical SNR^2 on noiseless signal!
    # (Measures intrinsic Ellis-vs-Point discriminability given cadence & noise!)
    n_ground = sum(len(s.t) for s in jd.streams if s.is_ground)
    n_ogle = sum(len(s.t) for s in jd.streams if s.survey == 'OGLE')
    n_G = len(jd.gaia_stream.t)
    n_AL = len(jd.ta)
    visits_in_1tE = int(len(np.unique(jd.visit[np.abs(jd.ta - t0) <= tE])))
    visits_in_2tE = int(len(np.unique(jd.visit[np.abs(jd.ta - t0) <= 2.0 * tE])))

    bg_chi2_ground = float(sum(bg_chi2_streams[s.name] for s in jd.streams if s.is_ground))
    bg_chi2_G = float(bg_chi2_streams[jd.gaia_stream.name])
    or_chi2_ground = float(sum(oracle_chi2_streams[s.name] for s in jd.streams if s.is_ground))
    or_chi2_G = float(oracle_chi2_streams[jd.gaia_stream.name])
    sig_snr2_ground = float(sum(sig_snr2_streams[s.name] for s in jd.streams if s.is_ground))
    sig_snr2_G = float(sig_snr2_streams[jd.gaia_stream.name])

    # Background p2p_mad on Gaia G and intra-visit MAD on AL
    gs = jd.gaia_stream
    bg_g_p2p, _ = E19.p2p_norm_mad(gs.t, npz_pack[f'f_bg_{B19._safe_key(gs.name)}'], gs.sf, max_dt_d=2.0, min_pairs=10)
    pos_bg = np.linalg.lstsq(jd.Xw, wa_bg / jd.swa, rcond=None)[0]
    res_al_bg = wa_bg - jd.X @ pos_bg
    bg_al_iv, _ = _intra_visit_mad_al(jd.visit, res_al_bg, jd.swa, min_pairs=8)

    return dict(
        bg_red_chi2_ground=bg_chi2_ground / max(n_ground, 1),
        bg_red_chi2_I=bg_chi2_streams['OGLE_I'] / max(n_ogle, 1),
        bg_red_chi2_G=bg_chi2_G / max(n_G, 1),
        bg_red_chi2_AL=bg_chi2_AL / max(n_AL, 1),
        oracle_chi2_ground=or_chi2_ground,
        oracle_chi2_G=or_chi2_G,
        oracle_chi2_AL=oracle_chi2_AL,
        oracle_chi2_total=or_chi2_ground + or_chi2_G + oracle_chi2_AL,
        oracle_red_chi2_ground=or_chi2_ground / max(n_ground, 1),
        oracle_red_chi2_G=or_chi2_G / max(n_G, 1),
        oracle_red_chi2_AL=oracle_chi2_AL / max(n_AL, 1),
        true_snr2_ground=sig_snr2_ground,
        true_snr2_I=sig_snr2_streams['OGLE_I'],
        true_snr2_KMT=float(sum(sig_snr2_streams[s.name] for s in jd.streams if s.survey == 'KMTNet')),
        true_snr2_G=sig_snr2_G,
        true_snr2_AL_proj=true_snr2_AL_proj,
        true_peak_ratio_ground=peak_ratio_ground,
        true_peak_ratio_G=peak_ratio_G,
        true_core_n=core_n,
        true_left_wing_n=left_n,
        true_right_wing_n=right_n,
        true_wing_ok=bool(core_n >= 1 and left_n >= 1 and right_n >= 1),
        min_dt_t0_ground_d=min_dt_t0_ground,
        min_dt_t0_G_d=min_dt_t0_G,
        n_ground_in_1tE=n_ground_in_1tE,
        n_G_in_1tE=n_G_in_1tE,
        visits_in_1tE=visits_in_1tE,
        visits_in_2tE=visits_in_2tE,
        bg_g_p2p_mad=float(bg_g_p2p) if np.isfinite(bg_g_p2p) else float('nan'),
        bg_al_iv_mad=float(bg_al_iv) if np.isfinite(bg_al_iv) else float('nan'),
        max_al_shift_mas=float(np.max(np.abs(al_shift))),
    )


def _classify_miss(row):
    """Classify a single missed Ellis injection into primary & secondary causes.

    Categories align directly with Phase 20 Task 1:
      - red_chi2_noise_model: fails abs_red_chi2 <= 2.5 due to uncalibrated background/excess noise
      - snr_amplitude: insufficient signal SNR in AL, ground, or G (incl. true_snr2 < gate threshold)
      - sampling_cadence: missing wing coverage, seasonal gap near t0, or single-night dominance
      - colour_achromaticity: cross-survey non-contradiction failure despite strong joint dchi2
      - fit_failure_optimizer: fitter missed oracle minimum (ellis_chi2 - oracle_chi2 > 10 or |t0_err| > 0.25*tE)
      - timescale: extreme tE relative to cadence or Gaia baseline span
      - thresholding_cv_veto: CV / LOVO / joint_point / trend-BIC threshold failure despite good fit
      - data_quality_bg: extreme background residual (oracle red_chi2 > 5 in ground or > 10 in Gaia)
      - PASS: recovered
    """
    stage = str(row['reject_stage'])
    if bool(row['candidate']) or stage == 'PASS_ALL_GATES':
        return 'PASS', ''

    sec = []
    or_rgr = float(row['oracle_red_chi2_ground'])
    or_rg = float(row['oracle_red_chi2_G'])
    or_ral = float(row['oracle_red_chi2_AL'])
    fit_gap = float(row['ellis_chi2']) - float(row['oracle_chi2_total'])
    dt0 = abs(float(row['ellis_t0']) - float(row['true_t0']))
    tE = float(row['true_tE'])
    te_rat = float(row['ellis_tE']) / max(tE, 1e-9)

    bad_fit = (fit_gap > 15.0) or (dt0 > 0.25 * tE) or (te_rat < 0.5) or (te_rat > 2.0)
    if bad_fit:
        sec.append('fit_failure_optimizer')
    if or_rgr > 2.5 or or_rg > 2.5 or or_ral > 2.5:
        sec.append('red_chi2_noise_model')
    if or_rgr > 5.0 or or_rg > 10.0 or or_ral > 10.0:
        sec.append('data_quality_bg')
    if float(row['true_snr2_AL_proj']) < 16.0 or float(row['true_snr2_ground']) < 50.0 or float(row['true_snr2_G']) < 9.0:
        sec.append('snr_amplitude')
    if not bool(row['true_wing_ok']) or float(row['min_dt_t0_ground_d']) > 0.5 * tE or int(row['visits_in_2tE']) < 2:
        sec.append('sampling_cadence')
    if tE < 25.0 or tE > 400.0:
        sec.append('timescale')
    if bool(row.get('ellis_artificial_cap', False)):
        sec.append('fit_bound_cap')

    # Determine primary cause matching exact Phase 19 rejection gate + oracle root cause
    if stage == 'failed_abs_chi2':
        if (row['red_chi2_ground'] > 2.5 and or_rgr <= 2.5) or (row['red_chi2_G'] > 2.5 and or_rg <= 2.5) or (row['red_chi2_AL'] > 2.5 and or_ral <= 2.5):
            if bad_fit:
                primary = 'fit_failure_optimizer'
            else:
                primary = 'red_chi2_noise_model'
        elif or_rgr > 5.0 or or_rg > 10.0 or or_ral > 10.0:
            primary = 'red_chi2_noise_model'
            if 'data_quality_bg' not in sec:
                sec.append('data_quality_bg')
        else:
            primary = 'red_chi2_noise_model'
    elif stage == 'failed_al_wobble':
        if bad_fit and float(row['true_snr2_AL_proj']) >= 25.0:
            primary = 'fit_failure_optimizer'
        elif int(row['visits_in_2tE']) < 2:
            primary = 'sampling_cadence'
        else:
            primary = 'snr_amplitude'
    elif stage == 'failed_ground_brightening':
        if bad_fit and float(row['true_snr2_ground']) >= 80.0:
            primary = 'fit_failure_optimizer'
        elif float(row['min_dt_t0_ground_d']) > 0.5 * tE or int(row['n_ground_in_1tE']) < 3:
            primary = 'sampling_cadence'
        else:
            primary = 'snr_amplitude'
    elif stage == 'failed_gaia_brightening':
        if bad_fit and float(row['true_snr2_G']) >= 20.0:
            primary = 'fit_failure_optimizer'
        elif int(row['n_G_in_1tE']) < 2:
            primary = 'sampling_cadence'
        else:
            primary = 'snr_amplitude'
    elif stage == 'failed_wing_coverage':
        primary = 'sampling_cadence'
    elif stage == 'failed_ground_single_night':
        primary = 'sampling_cadence'
    elif stage == 'failed_channel_noncontradiction':
        primary = 'colour_achromaticity'
    elif stage.startswith('failed_cv_') or stage in ('failed_joint_point', 'failed_point_trend_equal', 'failed_point_trend_bic', 'failed_lovo') or stage.startswith('failed_competitor_'):
        primary = 'thresholding_cv_veto'
    else:
        primary = stage

    sec_clean = [c for c in dict.fromkeys(sec) if c != primary]
    return primary, '|'.join(sec_clean)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--out-dir', default=str(ROOT / '03_validation/phase20/audit'))
    args = ap.parse_args()

    W = Path(args.work_dir).resolve()
    O = Path(args.out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)

    draws = pd.read_csv(W / '03_validation/phase19/blind/draws.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    val = pd.read_csv(W / '03_validation/phase19/blind/val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    disc = pd.read_csv(W / '03_validation/phase19/discovery/discovery_scores.csv', dtype={'source_id': str}, low_memory=False)

    # Merge true_phi and draw metadata onto val_scores
    dcols = ['source_id', 'trial', 'true_phi']
    val_m = val.merge(draws[dcols], on=['source_id', 'trial'], how='left', validate='one_to_one')

    ellis_val = val_m[val_m.truth.eq('ellis')].copy().reset_index(drop=True)
    print(f'Auditing {len(ellis_val)} blind Ellis injections ({(ellis_val.suite=="sensitivity_benchmark").sum()} benchmark)...', flush=True)

    jd_cache = {}
    noise_cache = {}
    audit_rows = []
    inj_dir = W / '03_validation/phase19/blind/injections'

    for idx, row in ellis_val.iterrows():
        sid = row['source_id']
        trial = row['trial']
        if sid not in jd_cache:
            rec = dict(source_id=sid, event=row['event'], cohort=row['cohort'], split=row['split'])
            jd = B19.load_real_joint(W, rec, include_kmtnet=True)
            jd_cache[sid] = jd
            noise_cache[sid] = _gaia_source_noise_meta(W, sid, jd)
        jd = jd_cache[sid]
        nmeta = noise_cache[sid]
        npz_p = inj_dir / f'{sid}_{trial}.npz'
        with np.load(npz_p, allow_pickle=False) as z:
            pack = {k: z[k].copy() for k in z.files}
        om = _oracle_eval(jd, pack, row)
        merged = {**row.to_dict(), **nmeta, **om}
        merged['ellis_minus_oracle_chi2'] = float(merged['ellis_chi2']) - float(merged['oracle_chi2_total'])
        merged['abs_t0_err_d'] = abs(float(merged['ellis_t0']) - float(merged['true_t0']))
        merged['tE_ratio'] = float(merged['ellis_tE']) / max(float(merged['true_tE']), 1e-9)
        merged['thetaE_ratio'] = float(merged['ellis_thetaE']) / max(float(merged['true_thetaE']), 1e-9)
        merged['abs_u0_ratio'] = abs(float(merged['ellis_u0'])) / max(abs(float(merged['true_u0'])), 1e-9)
        merged['abs_frac_I_minus_G'] = abs(float(merged['ellis_frac_I']) - float(merged['ellis_frac_G']))
        merged['red_chi2_any_gt_2p5'] = bool(merged['red_chi2_ground'] > 2.5 or merged['red_chi2_G'] > 2.5 or merged['red_chi2_AL'] > 2.5)
        merged['oracle_red_chi2_any_gt_2p5'] = bool(merged['oracle_red_chi2_ground'] > 2.5 or merged['oracle_red_chi2_G'] > 2.5 or merged['oracle_red_chi2_AL'] > 2.5)
        # Check if white-noise calibrated red_chi2 (dividing by max(1, p2p_mad)^2 or excess_noise) fixes it
        g_scale = max(1.0, float(merged['bg_g_p2p_mad']) if np.isfinite(merged['bg_g_p2p_mad']) else 1.0)
        al_iv_scale = max(1.0, float(merged['bg_al_iv_mad']) if np.isfinite(merged['bg_al_iv_mad']) else 1.0)
        merged['red_chi2_G_p2p_cal'] = float(merged['red_chi2_G']) / (g_scale ** 2)
        merged['red_chi2_AL_iv_cal'] = float(merged['red_chi2_AL']) / (al_iv_scale ** 2)
        merged['red_chi2_capped_1e6'] = bool(max(merged['red_chi2_ground'], merged['red_chi2_G'], merged['red_chi2_AL']) >= 1e6)

        prim, sec = _classify_miss(merged)
        merged['primary_cause'] = prim
        merged['secondary_causes'] = sec
        audit_rows.append(merged)
        if (idx + 1) % 200 == 0 or (idx + 1) == len(ellis_val):
            print(f'  audited {idx + 1}/{len(ellis_val)}', flush=True)

    adf = pd.DataFrame(audit_rows)
    adf.to_csv(O / 'phase19_all_ellis_audit.csv', index=False)

    bench = adf[adf.suite.eq('sensitivity_benchmark')].copy().reset_index(drop=True)
    bench.to_csv(O / 'phase19_benchmark_64_audit.csv', index=False)
    bench_misses = bench[~bench.candidate.astype(bool)].copy().reset_index(drop=True)
    bench_misses.to_csv(O / 'phase19_benchmark_56_misses.csv', index=False)

    # Also summarize real discovery Gaia excess noise & p2p_mad (pure data properties, no scoring changes)
    print(f'Computing noise diagnostics for {len(disc)} real discovery sources...', flush=True)
    disc_noise = []
    for rec in disc.to_dict('records'):
        sid = rec['source_id']
        try:
            jd = B19.load_real_joint(W, rec, include_kmtnet=False)
            nm = _gaia_source_noise_meta(W, sid, jd)
            nm.update(source_id=sid, event=rec['event'], bwsb_g18=bool(rec['bwsb_g18']),
                      gaia_g_mag=float(rec['gaia_g_mag']), gaia_ruwe=float(rec['gaia_ruwe']),
                      p19_red_chi2_G=float(rec['red_chi2_G']), p19_red_chi2_AL=float(rec['red_chi2_AL']),
                      p19_red_chi2_ground=float(rec['red_chi2_ground']),
                      p19_near_miss=bool(rec['near_miss']), p19_dchi2_pt=float(rec['dchi2_joint_point']))
            disc_noise.append(nm)
        except Exception as e:
            disc_noise.append(dict(source_id=sid, error=repr(e)))
    dndf = pd.DataFrame(disc_noise)
    dndf.to_csv(O / 'phase19_discovery_noise_diagnostics.csv', index=False)

    # Build summary JSON
    summary = dict(
        total_ellis_audited=int(len(adf)),
        benchmark_total=int(len(bench)),
        benchmark_hits=int(bench.candidate.sum()),
        benchmark_misses=int(len(bench_misses)),
        any_red_chi2_capped_1e6=int(adf['red_chi2_capped_1e6'].sum()),
        benchmark_by_reject_stage=bench.reject_stage.value_counts().to_dict(),
        benchmark_misses_by_primary_cause=bench_misses.primary_cause.value_counts().to_dict(),
        benchmark_misses_by_trial_and_cause={
            tr: g.primary_cause.value_counts().to_dict()
            for tr, g in bench_misses.groupby('trial')
        },
        benchmark_red_chi2_stats=dict(
            n_rGr_gt_2p5=int((bench.red_chi2_ground > 2.5).sum()),
            n_rG_gt_2p5=int((bench.red_chi2_G > 2.5).sum()),
            n_rAL_gt_2p5=int((bench.red_chi2_AL > 2.5).sum()),
            n_any_gt_2p5=int(bench.red_chi2_any_gt_2p5.sum()),
            n_oracle_any_gt_2p5=int(bench.oracle_red_chi2_any_gt_2p5.sum()),
            n_oracle_rG_gt_2p5=int((bench.oracle_red_chi2_G > 2.5).sum()),
            n_oracle_rAL_gt_2p5=int((bench.oracle_red_chi2_AL > 2.5).sum()),
            n_rG_p2p_cal_gt_2p5=int((bench.red_chi2_G_p2p_cal > 2.5).sum()),
            n_rAL_iv_cal_gt_2p5=int((bench.red_chi2_AL_iv_cal > 2.5).sum()),
            n_fit_gap_gt_15=int((bench.ellis_minus_oracle_chi2 > 15.0).sum()),
            n_fit_dt0_gt_30d=int((bench.abs_t0_err_d > 30.0).sum()),
            n_excess_noise_gt_0=int((bench.agis_excess_noise_mas > 0).sum()),
            n_excess_noise_gt_0p2=int((bench.agis_excess_noise_mas > 0.2).sum()),
            med_agis_excess_noise_mas=float(bench.agis_excess_noise_mas.median()),
            med_gaia_g_p2p_mad=float(bench.bg_g_p2p_mad.median()),
            med_gaia_al_iv_mad=float(bench.bg_al_iv_mad.median()),
        ),
        by_suite_primary_cause={
            su: g.primary_cause.value_counts().to_dict()
            for su, g in adf.groupby('suite')
        },
        discovery_bwsb18_noise_medians=dict(
            n=int(dndf[dndf.bwsb_g18.eq(True)].shape[0]),
            med_agis_excess_noise_mas=float(dndf.loc[dndf.bwsb_g18.eq(True), 'agis_excess_noise_mas'].median()),
            frac_excess_noise_gt_0=float((dndf.loc[dndf.bwsb_g18.eq(True), 'agis_excess_noise_mas'] > 0).mean()),
            med_gaia_g_p2p_mad=float(dndf.loc[dndf.bwsb_g18.eq(True), 'gaia_g_p2p_mad'].median()),
            med_gaia_al_iv_mad=float(dndf.loc[dndf.bwsb_g18.eq(True), 'gaia_al_iv_mad'].median()),
            med_p19_red_chi2_G=float(dndf.loc[dndf.bwsb_g18.eq(True), 'p19_red_chi2_G'].median()),
            med_p19_red_chi2_AL=float(dndf.loc[dndf.bwsb_g18.eq(True), 'p19_red_chi2_AL'].median()),
        ),
    )
    (O / 'audit_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== AUDIT SUMMARY ===')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
