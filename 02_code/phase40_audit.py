"""Phase 40 Stage C / Audit (Objective 4): Empirical Data Quality, Overlap, Blending,
Cadence, Crossmatch Reliability, and Unbiased Usable-Star Funnel.

Reads ONLY local Stage A/B outputs (`cohort_100_catalog.csv`, `kmtnet_acquisition_summary.json`,
and .gitignored `raw_private/` Gaia DR4 + KMTNet CSVs) and outputs derived non-raw summary
tables and calibrated per-star quality stats to `03_validation/phase40/results/`.

Verified KMTNet /search/ DIAPL conventions (calibrated on OGLE-2016-BLG-0133 & -0442):
  - `HJD = date + 2400000.0` (verified from diurnal longitudes across Chile/SSO/SAO & pySIS)
  - Positive brightening: `F(t) = F_ref + flux` (r = +0.99321 on unsaturated OGLE-2016-BLG-0442)
  - Nominal zero-point: `I_ZP = 27.90` (measured `27.892` on OGLE-2016-BLG-0442)
"""

from __future__ import annotations

import collections
import json
import math
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import phase19_ephem as E19
import phase19_models as M19
import phase30_detector as D30

I_ZP_DIAPL = 27.90
SITE_MAP = {'BLG': 'KMTC', 'CTIO': 'KMTC', 'SSO': 'KMTA', 'SAO': 'KMTS', 'SAAO': 'KMTS'}
GAIA_DR4_END_TCB = 3440.0  # approx Jan 2020 end of DR4 5.5 yr nominal span


def estimate_i_mag_from_gaia(g_mag: float, rp_mag: float, bp_rp: float) -> float:
    """Estimate Cousins I magnitude from Gaia DR4 photometry (fallbacks if color missing)."""
    if math.isfinite(g_mag) and math.isfinite(bp_rp) and -0.5 < bp_rp < 6.0:
        return float(g_mag - (0.005 + 0.58 * bp_rp))
    if math.isfinite(rp_mag):
        return float(rp_mag - 0.05)
    return float(g_mag - 0.90)


def load_kmtnet_diapl_csv(
    csv_path: pathlib.Path,
    ra_deg: float,
    dec_deg: float,
    i_est: float,
    lcid: str,
    bin_d: float = 0.5,
    chi2_max: float = 50.0,
    see_factor: float = 2.5,
    sky_factor: float = 4.0,
    secz_max: float = 2.8,
    min_clean: int = 30,
) -> tuple[dict[str, pd.DataFrame], dict]:
    """Read one KMTNet /search/ DIAPL CSV, calibrate into per-site 0.5-day binned streams."""
    df = pd.read_csv(csv_path)
    n_raw = int(len(df))
    if n_raw == 0:
        return {}, {'status': 'empty', 'n_raw': 0}

    for col in ('date', 'flux', 'err', 'chi2', 'see', 'sky', 'secz', 'year'):
        df[col] = pd.to_numeric(df[col], errors='coerce')
    m_fin = df[['date', 'flux', 'err', 'see', 'sky', 'secz']].notna().all(axis=1)
    m_bas = m_fin & (df['err'] > 0.0) & (df['see'] > 0.0) & (df['sky'] >= 0.0) & (df['secz'] > 0.0) & (df['secz'] <= secz_max)
    if int(m_bas.sum()) < min_clean:
        return {}, {'status': 'too_few_basic', 'n_raw': n_raw, 'n_basic': int(m_bas.sum())}

    df = df.loc[m_bas].copy()
    med_see = float(df['see'].median())
    med_sky = float(df['sky'].median())
    med_chi2 = float(df['chi2'].median()) if df['chi2'].notna().any() else math.nan
    # Adaptive chi2 cut so high-S/N bright stars (whose baseline chi2 can be 5-15) are not wiped out!
    eff_chi2_max = max(chi2_max, 5.0 * med_chi2) if math.isfinite(med_chi2) and med_chi2 > 0 else chi2_max
    m_qual = (
        (df['see'] <= see_factor * max(med_see, 1.5))
        & (df['sky'] <= sky_factor * max(med_sky, 500.0))
        & ((df['chi2'] <= eff_chi2_max) | df['chi2'].isna())
    )
    df = df.loc[m_qual].copy()
    if len(df) < min_clean:
        return {}, {'status': 'too_few_quality', 'n_raw': n_raw, 'n_clean': int(len(df))}

    df['hjd'] = df['date'].to_numpy(dtype=float) + 2400000.0
    df['t'] = E19.hjd_utc_to_gaia_tcb(df['hjd'].to_numpy(dtype=float))
    df['site_code'] = df['site'].astype(str).str.strip().map(lambda s: SITE_MAP.get(s, s))

    f_ref = 10.0 ** (-0.4 * (i_est - I_ZP_DIAPL))
    streams: dict[str, pd.DataFrame] = {}
    site_counts = {}
    all_raw_years = sorted({int(y) for y in df['year'].dropna().unique()})
    # Trim extreme >5-MAD differential flux spikes before baseline estimation? Keep real variability in p2p!
    p2p_vals = []
    err_scales = []
    raw_rel_errs = []
    binned_rel_errs = []

    field_pref = lcid[:5]
    # Also retain raw-vs-baseline per-site alignment (subtract site median differential flux)
    for sc, sdf in df.groupby('site_code', sort=True):
        sdf = sdf.sort_values(['t', 'err']).drop_duplicates(subset=['t'], keep='first').reset_index(drop=True)
        if len(sdf) < 15:
            continue
        f_base = float(sdf['flux'].median())
        flux_rel = 1.0 + (sdf['flux'].to_numpy(dtype=float) - f_base) / f_ref
        # Clip absurd negative/unphysical DIAPL glitches (<-0.5 relative flux) after recording count
        n_bad_neg = int(np.sum(flux_rel < 0.2))
        keep_pos = (flux_rel >= 0.2) & (flux_rel <= 20.0)
        if int(keep_pos.sum()) < 15:
            continue
        sdf = sdf.iloc[np.flatnonzero(keep_pos)].copy()
        flux_rel = flux_rel[keep_pos]
        s_raw = np.hypot(sdf['err'].to_numpy(dtype=float) / f_ref, E19.FLOOR_F_KMT * flux_rel)
        raw_rel_errs.append(float(np.median(s_raw)))

        k_p2p, n_pairs = E19.p2p_norm_mad(sdf['t'].to_numpy(dtype=float), flux_rel, s_raw, max_dt_d=2.0, min_pairs=15)
        err_scale = float(np.clip(max(1.0, k_p2p), 1.0, 10.0)) if math.isfinite(k_p2p) else 1.0
        if math.isfinite(k_p2p):
            p2p_vals.append(float(k_p2p))
        err_scales.append(err_scale)

        pe, pn = E19.earth_parallax_en(sdf['t'].to_numpy(dtype=float), ra_deg, dec_deg, observer_au_scale=1.0)
        work = pd.DataFrame({
            'hjd': sdf['hjd'].to_numpy(dtype=float),
            't': sdf['t'].to_numpy(dtype=float),
            'mag': i_est - 2.5 * np.log10(np.maximum(flux_rel, 1e-4)),
            'err_raw': (1.0857 * sdf['err'].to_numpy(dtype=float) / f_ref),
            'flux': flux_rel,
            'flux_err': s_raw * err_scale,
            'p_e': pe,
            'p_n': pn,
            'is_baseline': np.abs(flux_rel - 1.0) <= 3.0 * s_raw * err_scale,
        })
        binned = E19._bin_lightcurve(work, bin_d=bin_d)
        if len(binned) >= 15:
            sname = f'{sc}_{field_pref}_I'
            streams[sname] = binned
            site_counts[sc] = {'n_raw': int(len(sdf)), 'n_binned': int(len(binned)), 'n_bad_neg': n_bad_neg, 'err_scale': round(err_scale, 3)}
            binned_rel_errs.append(float(np.median(binned['flux_err'].to_numpy() / np.maximum(binned['flux'].to_numpy(), 1e-6))))

    if not streams:
        return {}, {'status': 'too_few_binned_sites', 'n_raw': n_raw, 'n_clean': int(len(df))}

    t_all = np.concatenate([s['t'].to_numpy(dtype=float) for s in streams.values()])
    f_all = np.concatenate([s['flux'].to_numpy(dtype=float) for s in streams.values()])
    n_binned_tot = int(sum(len(s) for s in streams.values()))
    # Compute distinct seasonal gaps (> 60 days)
    ts = np.sort(np.unique(np.round(t_all, 1)))
    gaps = np.diff(ts)
    n_seasons = int(np.sum(gaps > 60.0) + 1)
    max_gap_d = float(np.max(gaps)) if len(gaps) else 0.0
    # Active observing fraction across 2016-2019 (distinct 1-day bins / 4 yrs)
    t_dr4_window = ts[(ts >= 1800.0) & (ts <= GAIA_DR4_END_TCB)]
    uniq_days_full = int(len(np.unique(np.floor(t_all))))
    uniq_days_dr4 = int(len(np.unique(np.floor(t_dr4_window))))
    # Empirical variability indicator (robust MAD of binned relative flux)
    flux_mad = float(1.4826 * np.median(np.abs(f_all - np.median(f_all))))

    meta = {
        'status': 'ok',
        'lcid': lcid,
        'field_prefix': field_pref,
        'n_raw': n_raw,
        'n_clean': int(len(df)),
        'n_binned_total': n_binned_tot,
        'n_sites': len(streams),
        'sites': site_counts,
        'years_present': all_raw_years,
        'n_years_full': len(all_raw_years),
        'n_years_2015_2019': sum(2015 <= y <= 2019 for y in all_raw_years),
        'has_2015': 2015 in all_raw_years,
        'has_2020': 2020 in all_raw_years,
        't_min_tcb': round(float(t_all.min()), 2),
        't_max_tcb': round(float(t_all.max()), 2),
        'span_full_yr': round(float((t_all.max() - t_all.min()) / 365.25), 3),
        'n_seasons_full': n_seasons,
        'max_gap_d': round(max_gap_d, 1),
        'uniq_days_full': uniq_days_full,
        'uniq_days_dr4': uniq_days_dr4,
        'med_chi2_raw': round(med_chi2, 2) if math.isfinite(med_chi2) else None,
        'med_see_px': round(med_see, 2),
        'med_p2p_raw': round(float(np.median(p2p_vals)), 3) if p2p_vals else None,
        'med_err_scale': round(float(np.median(err_scales)), 3) if err_scales else 1.0,
        'med_raw_rel_err': round(float(np.median(raw_rel_errs)), 5) if raw_rel_errs else None,
        'med_binned_rel_err': round(float(np.median(binned_rel_errs)), 5) if binned_rel_errs else None,
        'binned_flux_mad': round(flux_mad, 5),
    }
    return streams, meta


def run_audit() -> dict:
    out_dir = ROOT / '03_validation/phase40/results'
    priv_dir = ROOT / '03_validation/phase40/raw_private'
    coh = pd.read_csv(out_dir / 'cohort_100_catalog.csv', dtype={'gaia_source_id': str})
    kmt_acq = json.loads((out_dir / 'kmtnet_acquisition_summary.json').read_text())
    kmt_map = {str(x['source_id']): x for x in kmt_acq['targets']}
    gaia_dir = priv_dir / 'gaia_epochs/per_star'
    kmt_csv_dir = priv_dir / 'kmtnet/csv'

    rows = []
    for rec in coh.to_dict('records'):
        sid = str(rec['gaia_source_id'])
        ra = float(rec['gaia_ra'])
        dec = float(rec['gaia_dec'])
        g_mag = float(rec['phot_g_mean_mag'])
        rp_mag = float(rec['phot_rp_mean_mag']) if pd.notna(rec['phot_rp_mean_mag']) else math.nan
        bp_rp = float(rec['bp_rp']) if pd.notna(rec['bp_rp']) else math.nan
        i_est = estimate_i_mag_from_gaia(g_mag, rp_mag, bp_rp)

        out = {
            'gaia_source_id': sid,
            'field': str(rec['field']),
            'cadence_tier': str(rec['cadence_tier']),
            'phot_g_mean_mag': round(g_mag, 4),
            'i_est_mag': round(i_est, 4),
            'bp_rp': round(bp_rp, 4) if math.isfinite(bp_rp) else '',
            'd_edsd_L250_kpc': rec['d_edsd_L250_kpc'],
            'd_edsd_L250_q16_kpc': rec['d_edsd_L250_q16_kpc'],
            'd_edsd_L250_q84_kpc': rec['d_edsd_L250_q84_kpc'],
            'giant_class': str(rec['giant_class']),
            'strict_distant_giant': bool(rec['strict_distant_giant']),
            'ruwe': rec['ruwe'],
            'astrometric_excess_noise': rec['astrometric_excess_noise'],
            'ipd_frac_multi_peak': rec['ipd_frac_multi_peak'],
            'nss_multiplicity_flag': bool(rec['nss_multiplicity_flag']),
            'phot_variable_flag': str(rec['phot_variable_flag']),
            'n_nbr_2as': int(rec['n_nbr_2as']),
            'f_frac_4as': round(float(rec['f_frac_4as']), 4),
            'f_frac_16as': round(float(rec['f_frac_16as']), 4),
        }

        # 1. Gaia DR4 Detector v5 audit
        al_p = gaia_dir / f'{sid}_gaia_al.csv'
        g_p = gaia_dir / f'{sid}_gaia_g.csv'
        gaia_ok = False
        g_t_min = g_t_max = math.nan
        if al_p.exists() and g_p.exists():
            try:
                aa = pd.read_csv(al_p, dtype={'source_id': str, 'transit_id': str})
                pp = pd.read_csv(g_p, dtype={'source_id': str, 'transit_id': str})
                ga, gp, ccd, e_agis, n_agis, gstats = D30.load_gaia_real_v5(aa, pp, ra, dec)
                rank_ok = int(np.linalg.matrix_rank(M19.matrix(ga))) >= 5 if len(ga) >= 5 else False
                g_t_min = float(ga['t'].min()) if len(ga) else math.nan
                g_t_max = float(ga['t'].max()) if len(ga) else math.nan
                gaia_ok = (len(ga) >= 25) and rank_ok
                out.update({
                    'gaia_status': 'ok' if gaia_ok else 'failed_v5_cut',
                    'gaia_n_al_v5': int(len(ga)),
                    'gaia_n_agis_ccds': int(n_agis),
                    'gaia_e_agis_mas': round(float(e_agis), 4),
                    'gaia_med_al_err_mas': round(float(np.median(np.hypot(ga['sigma'].to_numpy(dtype=float), E19.FLOOR_A_GAIA))), 4),
                    'gaia_tr_dropped_v5': int(gstats.get('n_tr_dropped_v5_flags_or_single', 0)),
                    'gaia_rank_ok': rank_ok,
                    'gaia_t_min_tcb': round(g_t_min, 2),
                    'gaia_t_max_tcb': round(g_t_max, 2),
                    'gaia_span_yr': round((g_t_max - g_t_min) / 365.25, 3),
                })
            except Exception as exc:
                out.update({'gaia_status': f'error:{type(exc).__name__}', 'gaia_n_al_v5': 0, 'gaia_rank_ok': False})
        else:
            out.update({'gaia_status': 'missing_csv', 'gaia_n_al_v5': 0, 'gaia_rank_ok': False})

        # 2. KMTNet crossmatch & primary stream audit
        km = kmt_map.get(sid, {})
        out.update({
            'kmt_status_acq': km.get('status', 'MISSING'),
            'kmt_n_markers_5as': int(km.get('n_markers_5as', 0)),
            'kmt_n_distinct_1as': int(km.get('n_distinct_within_1p0', 0)),
            'kmt_n_distinct_2as': int(km.get('n_distinct_within_2p0', 0)),
            'kmt_nearest_dist_as': km.get('nearest_dist_as'),
            'kmt_nearest_lcid': km.get('nearest_lcid', ''),
            'kmt_second_distinct_as': km.get('second_distinct_dist_as'),
            'kmt_n_downloaded_streams': len(km.get('downloaded', [])),
        })
        kmt_ok = False
        ov_yr = 0.0
        ov_lo = ov_hi = math.nan
        if km.get('status') == 'OK' and km.get('downloaded'):
            # Load primary downloaded stream (nearest match)
            d0 = km['downloaded'][0]
            cp = kmt_csv_dir / f"{sid}__{d0['lcid']}.csv"
            if cp.exists():
                streams, kmeta = load_kmtnet_diapl_csv(cp, ra, dec, i_est, d0['lcid'])
                if kmeta.get('status') == 'ok':
                    kmt_ok = True
                    kt_min = float(kmeta['t_min_tcb'])
                    kt_max = float(kmeta['t_max_tcb'])
                    if math.isfinite(g_t_min) and math.isfinite(g_t_max):
                        ov_lo = max(g_t_min, kt_min)
                        ov_hi = min(g_t_max, kt_max)
                        ov_yr = max(0.0, (ov_hi - ov_lo) / 365.25)
                    out.update({
                        'kmt_parse_status': 'ok',
                        'kmt_n_raw': kmeta['n_raw'],
                        'kmt_n_clean': kmeta['n_clean'],
                        'kmt_n_binned_total': kmeta['n_binned_total'],
                        'kmt_n_sites': kmeta['n_sites'],
                        'kmt_has_2015': kmeta['has_2015'],
                        'kmt_n_years_full': kmeta['n_years_full'],
                        'kmt_n_years_2015_2019': kmeta['n_years_2015_2019'],
                        'kmt_span_full_yr': kmeta['span_full_yr'],
                        'kmt_max_gap_d': kmeta['max_gap_d'],
                        'kmt_uniq_days_full': kmeta['uniq_days_full'],
                        'kmt_uniq_days_dr4': kmeta['uniq_days_dr4'],
                        'kmt_med_chi2_raw': kmeta['med_chi2_raw'],
                        'kmt_med_see_px': kmeta['med_see_px'],
                        'kmt_med_p2p_raw': kmeta['med_p2p_raw'],
                        'kmt_med_err_scale': kmeta['med_err_scale'],
                        'kmt_med_raw_rel_err': kmeta['med_raw_rel_err'],
                        'kmt_med_binned_rel_err': kmeta['med_binned_rel_err'],
                        'kmt_binned_flux_mad': kmeta['binned_flux_mad'],
                    })
                else:
                    out['kmt_parse_status'] = kmeta.get('status', 'failed')
            else:
                out['kmt_parse_status'] = 'missing_csv'
        else:
            out['kmt_parse_status'] = km.get('status', 'NO_MATCH')

        out['joint_overlap_yr'] = round(ov_yr, 3)
        out['joint_ov_lo_tcb'] = round(ov_lo, 2) if math.isfinite(ov_lo) else ''
        out['joint_ov_hi_tcb'] = round(ov_hi, 2) if math.isfinite(ov_hi) else ''

        # Unbiased usability flags (evaluate strict & relaxed variants explicitly!)
        is_giant = (out['giant_class'] == 'confirmed_distant_giant')
        match_1as = (out['kmt_status_acq'] == 'OK' and out['kmt_nearest_dist_as'] is not None and out['kmt_nearest_dist_as'] <= 1.0)
        unambig_1as = match_1as and (out['kmt_n_distinct_1as'] == 1)
        match_2as = (out['kmt_status_acq'] == 'OK' and out['kmt_nearest_dist_as'] is not None and out['kmt_nearest_dist_as'] <= 2.0)
        kmt_rich = kmt_ok and (out.get('kmt_n_binned_total', 0) >= 100)
        ruwe_ok = (pd.notna(rec['ruwe']) and float(rec['ruwe']) <= 1.4)
        ruwe_finite_or_ok = (pd.isna(rec['ruwe']) or float(rec['ruwe']) <= 1.4)

        out['usable_all_no_ruwe'] = bool(gaia_ok and kmt_rich and match_1as and ov_yr >= 1.5)
        out['usable_giant_no_ruwe'] = bool(is_giant and gaia_ok and kmt_rich and match_1as and ov_yr >= 1.5)
        out['usable_giant_primary'] = bool(is_giant and gaia_ok and kmt_rich and unambig_1as and ov_yr >= 1.5 and ruwe_ok)
        out['usable_giant_ov3yr'] = bool(out['usable_giant_primary'] and ov_yr >= 3.0)
        out['usable_giant_match2as_noruwe'] = bool(is_giant and gaia_ok and kmt_rich and match_2as and ov_yr >= 1.5)
        out['usable_giant_strict_primary'] = bool(bool(rec['strict_distant_giant']) and out['usable_giant_primary'])
        rows.append(out)

    aud = pd.DataFrame(rows)
    aud_path = out_dir / 'objective4_audit_100stars.csv'
    aud.to_csv(aud_path, index=False, lineterminator='\n')

    # Funnel & per-field summary
    n = len(aud)
    def _cnt(col): return int(aud[col].sum())
    def _med(col, mask=None):
        s = pd.to_numeric(aud.loc[mask, col] if mask is not None else aud[col], errors='coerce').dropna()
        return round(float(s.median()), 4) if len(s) else None

    m_ok = aud['kmt_parse_status'].eq('ok')
    m_g = aud['giant_class'].eq('confirmed_distant_giant')
    m_use = aud['usable_giant_primary']
    by_field = {}
    for f, sub in aud.groupby('field', sort=False):
        ms = sub['kmt_parse_status'].eq('ok')
        by_field[f] = {
            'n': len(sub),
            'n_giant': int((sub['giant_class'] == 'confirmed_distant_giant').sum()),
            'n_gaia_v5_ok': int((sub['gaia_status'] == 'ok').sum()),
            'n_kmt_match_5as': int((sub['kmt_status_acq'] == 'OK').sum()),
            'n_kmt_match_1as': int(((sub['kmt_status_acq'] == 'OK') & (sub['kmt_nearest_dist_as'] <= 1.0)).sum()),
            'n_kmt_unambig_1as': int(((sub['kmt_status_acq'] == 'OK') & (sub['kmt_nearest_dist_as'] <= 1.0) & (sub['kmt_n_distinct_1as'] == 1)).sum()),
            'n_kmt_parsed_ok': int(ms.sum()),
            'n_usable_giant_no_ruwe': int(sub['usable_giant_no_ruwe'].sum()),
            'n_usable_giant_primary': int(sub['usable_giant_primary'].sum()),
            'n_usable_giant_ov3yr': int(sub['usable_giant_ov3yr'].sum()),
            'med_overlap_yr': round(float(sub.loc[ms, 'joint_overlap_yr'].median()), 3) if ms.any() else None,
            'med_gaia_n_al_v5': round(float(sub['gaia_n_al_v5'].median()), 1),
            'med_al_err_mas': round(float(pd.to_numeric(sub['gaia_med_al_err_mas'], errors='coerce').median()), 4),
            'med_kmt_binned_rel_err': round(float(pd.to_numeric(sub.loc[ms, 'kmt_med_binned_rel_err'], errors='coerce').median()), 5) if ms.any() else None,
            'med_kmt_err_scale': round(float(pd.to_numeric(sub.loc[ms, 'kmt_med_err_scale'], errors='coerce').median()), 3) if ms.any() else None,
            'med_f4': round(float(sub['f_frac_4as'].median()), 3),
        }

    summary = {
        'n_enrolled': n,
        'i_zp_diapl_used': I_ZP_DIAPL,
        'funnel': {
            'enrolled_bright_g12_165': n,
            'gaia_v5_ok': int((aud['gaia_status'] == 'ok').sum()),
            'kmt_match_5as': int((aud['kmt_status_acq'] == 'OK').sum()),
            'kmt_match_0p5as': int(((aud['kmt_status_acq'] == 'OK') & (aud['kmt_nearest_dist_as'] <= 0.5)).sum()),
            'kmt_match_1p0as': int(((aud['kmt_status_acq'] == 'OK') & (aud['kmt_nearest_dist_as'] <= 1.0)).sum()),
            'kmt_unambig_1p0as': int(((aud['kmt_status_acq'] == 'OK') & (aud['kmt_nearest_dist_as'] <= 1.0) & (aud['kmt_n_distinct_1as'] == 1)).sum()),
            'kmt_parsed_ok': int(m_ok.sum()),
            'kmt_rich_ge100_binned': int((m_ok & (aud['kmt_n_binned_total'] >= 100)).sum()),
            'distant_giant': int(m_g.sum()),
            'usable_all_no_ruwe': _cnt('usable_all_no_ruwe'),
            'usable_giant_no_ruwe': _cnt('usable_giant_no_ruwe'),
            'usable_giant_match2as_noruwe': _cnt('usable_giant_match2as_noruwe'),
            'usable_giant_primary': _cnt('usable_giant_primary'),
            'usable_giant_ov3yr': _cnt('usable_giant_ov3yr'),
            'usable_giant_strict_primary': _cnt('usable_giant_strict_primary'),
        },
        'rates_of_100': {
            'usable_all_no_ruwe': round(_cnt('usable_all_no_ruwe') / n, 4),
            'usable_giant_no_ruwe': round(_cnt('usable_giant_no_ruwe') / n, 4),
            'usable_giant_primary': round(_cnt('usable_giant_primary') / n, 4),
            'usable_giant_ov3yr': round(_cnt('usable_giant_ov3yr') / n, 4),
            'usable_giant_strict_primary': round(_cnt('usable_giant_strict_primary') / n, 4),
        },
        'astra_breakeven_check': {
            'threshold_2p11yr': 0.612,
            'threshold_5p0yr': 0.247,
        },
        'distributions': {
            'kmt_has_2015_count': int(aud.loc[m_ok, 'kmt_has_2015'].sum()),
            'joint_overlap_yr_p16_p50_p84': [round(float(x), 3) for x in np.percentile(aud.loc[m_ok, 'joint_overlap_yr'], [16, 50, 84])] if m_ok.any() else [],
            'kmt_span_full_yr_p50': _med('kmt_span_full_yr', m_ok),
            'kmt_uniq_days_dr4_p50': _med('kmt_uniq_days_dr4', m_ok),
            'kmt_med_err_scale_p50': _med('kmt_med_err_scale', m_ok),
            'kmt_med_binned_rel_err_p50': _med('kmt_med_binned_rel_err', m_ok),
            'gaia_n_al_v5_p50': _med('gaia_n_al_v5'),
            'gaia_med_al_err_mas_p50': _med('gaia_med_al_err_mas'),
            'gaia_tr_dropped_v5_p50': _med('gaia_tr_dropped_v5'),
            'kmt_nearest_dist_as_p50_p84': [round(float(x), 4) for x in np.percentile(aud.loc[aud['kmt_status_acq'] == 'OK', 'kmt_nearest_dist_as'], [50, 84])] if (aud['kmt_status_acq'] == 'OK').any() else [],
            'usable_giant_d_L250_kpc_p50': _med('d_edsd_L250_kpc', m_use),
            'usable_giant_f4_p50': _med('f_frac_4as', m_use),
        },
        'by_field': by_field,
    }
    (out_dir / 'objective4_audit_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: v for k, v in summary.items() if k != 'by_field'}, indent=2))
    print('\nBY FIELD:')
    for f, v in by_field.items():
        print(f"  {f}: {v}")
    return summary


if __name__ == '__main__':
    run_audit()
