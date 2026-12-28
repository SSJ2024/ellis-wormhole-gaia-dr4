"""Phase 19 multi-survey time alignment, error calibration, and light-curve loaders.

Preserves all Phase 18 frozen modules unchanged. Fixes Phase 18 bugs:
  1. `OGLE_GD_B2` / uncatalogued baseline MAD inflation: when `t0_hjd`/`tau` are
     absent (or <20 out-of-event epochs exist), estimates white-noise rescaling
     via robust consecutive-pair MAD (`dt < max_pair_dt_d`) instead of computing
     MAD over the entire lensing peak (which inflated `6059816980526317568` errors
     by 2.07x and crushed `red_chi2_I` to 0.23, and inflated `OCVS_LPV` by 75.6x).
  2. KMTNet 2016-2019 `pySIS` (and `diapl` fallback) I-band ingestion:
     - Converts `HJD' + 2450000.0` (UTC) -> Gaia TCB via exact IERS leap seconds.
     - Verified sign convention: `F = 10^(-0.4*(mag - 28.0)) = F_ref - Delta_flux`.
     - Explicit frame quality cuts (`mag`, `mag_err`, `fwhm`, `sky`).
     - Empirical `p2p_norm_MAD` error-bar rescaling (`max(1.0, k_p2p)`, Yee+ 2012)
       plus `FLOOR_F_KMT = 0.003` — correcting the 1.3x-1.9x underestimated
       pySIS errors measured on real KMTNet curves.
     - Deterministic inverse-variance half-day binning (`bin_d = 0.5`) per
       `(site, field)` stream so high-cadence prime fields (15 min) do not
       overwhelm Gaia epochs or inject correlated intra-night noise, while
       recording raw cadence and raw-vs-binned provenance counts.
  3. Gaia DR4 ingest wrapper returning explicit status labels
     (`insufficient_agis_ccds`, `insufficient_clean_ccds`, `too_few_transits`)
     instead of bare `AssertionError()`.
"""
import math
from pathlib import Path
import numpy as np
import pandas as pd

import phase18_ephem as E18
from prepare import arr, fit_agis, matrix, DAY_NS

JD_GAIA_EPOCH = E18.JD_GAIA_EPOCH
LN10_OVER_2P5 = E18.LN10_OVER_2P5
FLOOR_F_OGLE = E18.FLOOR_F_OGLE
FLOOR_F_KMT = 0.003
FLOOR_F_GAIA = 0.005
FLOOR_A_GAIA = 0.15

hjd_utc_to_gaia_tcb = E18.hjd_utc_to_gaia_tcb
earth_parallax_en = E18.earth_parallax_en
sexa_to_deg_ra = E18.sexa_to_deg_ra
sexa_to_deg_dec = E18.sexa_to_deg_dec
ang_sep_arcsec = E18.ang_sep_arcsec
propagate_gaia_to_epoch = E18.propagate_gaia_to_epoch
load_errcorr_table = E18.load_errcorr_table
apply_skowron_errcorr = E18.apply_skowron_errcorr
parse_ews_lenses = E18.parse_ews_lenses
parse_gd_table_b1 = E18.parse_gd_table_b1
parse_gd_table_b2 = E18.parse_gd_table_b2


def p2p_norm_mad(t, flux, flux_err, max_dt_d=2.0, min_pairs=15):
    """Robust consecutive-pair white-noise scale factor `k` (1.0 if well-calibrated).

    For `f_{i+1} - f_i` with `t_{i+1} - t_i < max_dt_d`, the expected variance is
    `s_i^2 + s_{i+1}^2`, so `1.4826 * median(|df| / hypot(s_i, s_{i+1}))` estimates
    the true error-bar rescaling factor immune to slow lensing peaks and LPV drifts.
    """
    t = np.asarray(t, dtype=float)
    f = np.asarray(flux, dtype=float)
    s = np.asarray(flux_err, dtype=float)
    if len(t) < min_pairs + 1:
        return float('nan'), 0
    order = np.argsort(t)
    t, f, s = t[order], f[order], s[order]
    dt = np.diff(t)
    m = (dt > 0.0) & (dt <= float(max_dt_d))
    if int(m.sum()) < min_pairs:
        m = (dt > 0.0) & (dt <= float(max(max_dt_d * 5.0, 15.0)))
    n_pairs = int(m.sum())
    if n_pairs < min_pairs:
        return float('nan'), n_pairs
    se = np.hypot(s[:-1][m], s[1:][m])
    z = np.abs(np.diff(f)[m]) / np.maximum(se, 1e-30)
    k = float(1.4826 * np.median(z))
    if not np.isfinite(k) or k <= 0.0:
        return float('nan'), n_pairs
    return k, n_pairs


def read_ogle_phot_p19(path, ra_deg, dec_deg, errcorr_coeff=None, hjd_offset=0.0,
                       t0_hjd=None, tau=None, floor_f=FLOOR_F_OGLE,
                       mag_min=10.0, mag_max=23.5, max_err_mag=0.5):
    """Read OGLE-IV I-band curve with fixed baseline/p2p noise calibration."""
    rows = []
    for ln in Path(path).read_text(errors='ignore').splitlines():
        s = ln.strip()
        if not s or s.startswith('#'):
            continue
        p = s.split()
        if len(p) < 3:
            continue
        try:
            hjd = float(p[0]) + float(hjd_offset)
            mag = float(p[1])
            err = float(p[2])
            seeing = float(p[3]) if len(p) >= 4 else np.nan
            sky = float(p[4]) if len(p) >= 5 else np.nan
        except ValueError:
            continue
        if not (np.isfinite(hjd) and np.isfinite(mag) and np.isfinite(err)):
            continue
        if not (mag_min <= mag <= mag_max and 0.0 < err <= max_err_mag):
            continue
        rows.append((hjd, mag, err, seeing, sky))
    cols = ['hjd', 't', 'mag', 'err_raw', 'err_corr', 'flux', 'flux_err', 'seeing', 'sky', 'p_e', 'p_n', 'is_baseline']
    if not rows:
        return pd.DataFrame(columns=cols), dict(
            n_raw=0, n_clean=0, n_baseline=0, i_ref=np.nan,
            mad_norm_raw=np.nan, p2p_norm_raw=np.nan, mad_scale=1.0, scale_method='empty',
        )
    df = pd.DataFrame(rows, columns=['hjd', 'mag', 'err_raw', 'seeing', 'sky'])
    df = df.sort_values(['hjd', 'err_raw']).drop_duplicates(subset=['hjd'], keep='first').sort_values('hjd').reset_index(drop=True)
    err_corr = apply_skowron_errcorr(df.mag.to_numpy(), df.err_raw.to_numpy(), errcorr_coeff)
    df['err_corr'] = err_corr
    t_arr = hjd_utc_to_gaia_tcb(df.hjd.to_numpy())
    df['t'] = t_arr

    has_cat = (t0_hjd is not None and np.isfinite(t0_hjd) and tau is not None and np.isfinite(tau) and float(tau) > 0.0)
    if has_cat:
        t0_gaia = float(hjd_utc_to_gaia_tcb(np.array([t0_hjd]))[0])
        base_mask = np.abs(t_arr - t0_gaia) > max(2.5 * float(tau), 60.0)
        if base_mask.sum() < 20:
            base_mask = np.abs(t_arr - t0_gaia) > max(1.5 * float(tau), 30.0)
    else:
        base_mask = np.zeros(len(df), dtype=bool)

    if base_mask.sum() >= 20:
        i_ref = float(np.median(df.mag.to_numpy()[base_mask]))
    else:
        # Robust faint-half median avoids bright lensing peak biasing reference mag
        q50 = float(np.median(df.mag.to_numpy()))
        faint_half = df.mag.to_numpy() >= q50
        i_ref = float(np.median(df.mag.to_numpy()[faint_half])) if faint_half.any() else q50

    flux = np.power(10.0, -0.4 * (df.mag.to_numpy() - i_ref))
    flux_err = np.hypot(flux * LN10_OVER_2P5 * err_corr, floor_f * flux)

    # Diagnostic full-series and baseline MADs
    if base_mask.sum() >= 20:
        b_res = (flux[base_mask] - 1.0) / flux_err[base_mask]
        mad_norm = float(1.4826 * np.median(np.abs(b_res - np.median(b_res))))
        k_p2p, n_pairs = p2p_norm_mad(t_arr[base_mask], flux[base_mask], flux_err[base_mask], max_dt_d=5.0)
        scale_val = mad_norm if np.isfinite(mad_norm) else (k_p2p if np.isfinite(k_p2p) else 1.0)
        scale_method = 'catalog_baseline_mad'
    else:
        # Uncatalogued (OGLE_GD_B2 / OCVS): use consecutive-pair MAD so neither
        # a slow microlensing peak nor an LPV oscillation inflates white-noise errors!
        b_res = (flux - np.median(flux)) / flux_err
        mad_norm = float(1.4826 * np.median(np.abs(b_res - np.median(b_res))))
        k_p2p, n_pairs = p2p_norm_mad(t_arr, flux, flux_err, max_dt_d=5.0, min_pairs=12)
        if np.isfinite(k_p2p):
            scale_val = k_p2p
            scale_method = 'p2p_mad'
        else:
            # Fallback if too sparse for consecutive pairs: lower-half MAD
            m_low = np.abs(flux - np.median(flux)) <= np.median(np.abs(flux - np.median(flux)))
            scale_val = float(1.4826 * np.median(np.abs(b_res))) if not m_low.any() else 1.0
            scale_method = 'fallback_unit'
        # Mark epochs within 3 * scaled_sigma of faint baseline as baseline for coverage stats
        eff_err = flux_err * max(1.0, scale_val)
        base_mask = np.abs(flux - 1.0) <= 3.0 * eff_err

    mad_scale = float(np.clip(max(1.0, scale_val), 1.0, 20.0)) if np.isfinite(scale_val) else 1.0
    df['flux'] = flux
    df['flux_err'] = flux_err * mad_scale
    pe, pn = earth_parallax_en(t_arr, ra_deg, dec_deg, observer_au_scale=1.0)
    df['p_e'] = pe
    df['p_n'] = pn
    df['is_baseline'] = base_mask
    meta = dict(
        n_raw=len(rows),
        n_clean=len(df),
        n_baseline=int(base_mask.sum()),
        span_d=float(t_arr.max() - t_arr.min()),
        i_ref=i_ref,
        med_rel_err=float(np.median(df['flux_err'].to_numpy() / np.maximum(flux, 1e-12))),
        mad_norm_raw=float(mad_norm) if np.isfinite(mad_norm) else np.nan,
        p2p_norm_raw=float(k_p2p) if np.isfinite(k_p2p) else np.nan,
        p2p_pairs=int(n_pairs),
        mad_scale=mad_scale,
        scale_method=scale_method,
        errcorr_applied=bool(errcorr_coeff is not None),
        t_min=float(t_arr.min()),
        t_max=float(t_arr.max()),
        var_over_p2p=float(mad_norm / max(k_p2p, 1e-6)) if (np.isfinite(mad_norm) and np.isfinite(k_p2p) and k_p2p > 0) else np.nan,
    )
    return df, meta


def _bin_lightcurve(df, bin_d=0.5):
    """Inverse-variance bin a calibrated photometry dataframe into `bin_d` windows."""
    if bin_d <= 0.0 or len(df) == 0:
        return df.copy()
    # Align bins strictly on fixed JD-epoch intervals
    bkey = np.floor(df['t'].to_numpy(dtype=float) / float(bin_d)).astype(int)
    rows = []
    for bk, g in df.groupby(bkey, sort=True):
        f = g['flux'].to_numpy(dtype=float)
        s = g['flux_err'].to_numpy(dtype=float)
        t = g['t'].to_numpy(dtype=float)
        hjd = g['hjd'].to_numpy(dtype=float)
        if len(g) > 1:
            # Drop >4-sigma intra-bin outliers only when >= 3 epochs share a bin
            if len(g) >= 3:
                med = float(np.median(f))
                mad = float(1.4826 * np.median(np.abs(f - med)))
                if mad > 0:
                    keep = np.abs(f - med) <= 4.0 * max(mad, float(np.median(s)))
                    if keep.sum() >= 1:
                        f, s, t, hjd = f[keep], s[keep], t[keep], hjd[keep]
                        g = g.iloc[np.flatnonzero(keep)]
            w = 1.0 / np.maximum(s, 1e-30) ** 2
            ws = float(w.sum())
            fb = float(np.dot(w, f) / ws)
            sb = float(1.0 / math.sqrt(ws))
            # Inflate bin error if intra-bin scatter exceeds formal combined error (correlated systematics)
            if len(f) >= 2:
                chi_in = float(np.sum(w * (f - fb) ** 2) / (len(f) - 1))
                if chi_in > 1.0:
                    sb = float(sb * min(math.sqrt(chi_in), 5.0))
            tb = float(np.dot(w, t) / ws)
            hjdb = float(np.dot(w, hjd) / ws)
            pe = float(np.dot(w, g['p_e'].to_numpy(dtype=float)) / ws)
            pn = float(np.dot(w, g['p_n'].to_numpy(dtype=float)) / ws)
            mag = float(np.dot(w, g['mag'].to_numpy(dtype=float)) / ws)
            err_raw = float(1.0 / math.sqrt(np.sum(1.0 / np.maximum(g['err_raw'].to_numpy(dtype=float), 1e-6) ** 2)))
            is_base = bool(g['is_baseline'].any())
            n_bin = int(len(f))
        else:
            tb = float(t[0]); hjdb = float(hjd[0]); fb = float(f[0]); sb = float(s[0])
            pe = float(g['p_e'].iloc[0]); pn = float(g['p_n'].iloc[0])
            mag = float(g['mag'].iloc[0]); err_raw = float(g['err_raw'].iloc[0])
            is_base = bool(g['is_baseline'].iloc[0]); n_bin = 1
        rows.append((hjdb, tb, mag, err_raw, fb, sb, pe, pn, is_base, n_bin))
    return pd.DataFrame(rows, columns=['hjd', 't', 'mag', 'err_raw', 'flux', 'flux_err', 'p_e', 'p_n', 'is_baseline', 'n_in_bin'])


def read_kmtnet_pysis(path, ra_deg, dec_deg, t0_hjd=None, tau=None,
                      floor_f=FLOOR_F_KMT, mag_min=10.0, mag_max=23.0,
                      max_err_mag=0.30, fwhm_factor=3.0, sky_factor=5.0,
                      bin_d=0.5, min_clean=30):
    """Parse KMTNet public pySIS I-band file into calibrated Gaia-TCB relative flux.

    Format verified on real KMTNet 2016-2019 files:
      `HJD'  Delta_flux  flux_err  mag  mag_err  fwhm  sky  secz`
    where `HJD = HJD' + 2450000.0` and `F = 10^(-0.4*(mag - 28.0)) = F_ref - Delta_flux`
    (verified to r = 1.000000, slope = 0.999994 on KB161575 KMTC35_I.pysis).
    """
    rows = []
    for ln in Path(path).read_text(errors='ignore').splitlines():
        s = ln.strip()
        if not s or s.startswith('#'):
            continue
        p = s.split()
        if len(p) < 8:
            continue
        try:
            vals = [float(p[i]) for i in range(8)]
        except ValueError:
            continue
        if not all(np.isfinite(v) for v in vals):
            continue
        rows.append(vals)
    cols = ['hjd', 't', 'mag', 'err_raw', 'flux', 'flux_err', 'p_e', 'p_n', 'is_baseline', 'n_in_bin']
    if not rows:
        return pd.DataFrame(columns=cols), dict(status='empty', n_raw=0, n_clean=0, n_binned=0)
    arr_ = np.asarray(rows, dtype=float)
    hjdp, dflux, ferr, mag, merr, fwhm, sky, secz = arr_.T
    # Basic physical cuts
    m_basic = (mag >= mag_min) & (mag <= mag_max) & (merr > 0.0) & (merr <= max_err_mag) & (fwhm > 0.0) & (sky >= 0.0) & (secz > 0.0) & (secz <= 3.5)
    n_drop_basic = int((~m_basic).sum())
    if int(m_basic.sum()) < min_clean:
        return pd.DataFrame(columns=cols), dict(status='too_few_clean', n_raw=len(arr_), n_clean=int(m_basic.sum()), n_binned=0, n_drop_basic=n_drop_basic)
    med_fwhm = float(np.median(fwhm[m_basic]))
    med_sky = float(np.median(sky[m_basic]))
    m_qual = m_basic & (fwhm <= fwhm_factor * max(med_fwhm, 1.0)) & (sky <= sky_factor * max(med_sky, 100.0))
    n_drop_qual = int(m_basic.sum() - m_qual.sum())
    if int(m_qual.sum()) < min_clean:
        return pd.DataFrame(columns=cols), dict(status='too_few_quality', n_raw=len(arr_), n_clean=int(m_qual.sum()), n_binned=0, n_drop_basic=n_drop_basic, n_drop_qual=n_drop_qual)

    hjd = hjdp[m_qual] + 2450000.0
    mag_q = mag[m_qual]
    merr_q = merr[m_qual]
    # Deduplicate exact timestamp repeats keeping smallest mag_err
    df = pd.DataFrame(dict(hjd=hjd, mag=mag_q, err_raw=merr_q, fwhm=fwhm[m_qual], sky=sky[m_qual], secz=secz[m_qual]))
    df = df.sort_values(['hjd', 'err_raw']).drop_duplicates(subset=['hjd'], keep='first').sort_values('hjd').reset_index(drop=True)
    t_arr = hjd_utc_to_gaia_tcb(df.hjd.to_numpy(dtype=float))
    df['t'] = t_arr

    has_cat = (t0_hjd is not None and np.isfinite(t0_hjd) and tau is not None and np.isfinite(tau) and float(tau) > 0.0)
    if has_cat:
        t0_g = float(hjd_utc_to_gaia_tcb(np.array([t0_hjd]))[0])
        base_mask = np.abs(t_arr - t0_g) > max(2.5 * float(tau), 60.0)
        if base_mask.sum() < 20:
            base_mask = np.abs(t_arr - t0_g) > max(1.5 * float(tau), 30.0)
    else:
        base_mask = np.zeros(len(df), dtype=bool)

    if base_mask.sum() >= 20:
        i_ref = float(np.median(df.mag.to_numpy()[base_mask]))
    else:
        q50 = float(np.median(df.mag.to_numpy()))
        faint = df.mag.to_numpy() >= q50
        i_ref = float(np.median(df.mag.to_numpy()[faint])) if faint.any() else q50

    flux = np.power(10.0, -0.4 * (df.mag.to_numpy(dtype=float) - i_ref))
    flux_err = np.hypot(flux * LN10_OVER_2P5 * df.err_raw.to_numpy(dtype=float), floor_f * flux)

    # Yee+ (2012) error-bar rescaling using p2p MAD on baseline (or full series if 1-season event)
    if base_mask.sum() >= 25:
        k_p2p, n_pairs = p2p_norm_mad(t_arr[base_mask], flux[base_mask], flux_err[base_mask], max_dt_d=2.0, min_pairs=15)
        b_res = (flux[base_mask] - 1.0) / flux_err[base_mask]
        mad_b = float(1.4826 * np.median(np.abs(b_res - np.median(b_res))))
        scale_val = max(k_p2p if np.isfinite(k_p2p) else 1.0, mad_b if np.isfinite(mad_b) else 1.0)
        scale_method = 'max_base_mad_p2p'
    else:
        k_p2p, n_pairs = p2p_norm_mad(t_arr, flux, flux_err, max_dt_d=2.0, min_pairs=15)
        scale_val = k_p2p if np.isfinite(k_p2p) else 1.0
        scale_method = 'p2p_mad'
        eff = flux_err * max(1.0, scale_val)
        base_mask = np.abs(flux - 1.0) <= 3.0 * eff

    err_scale = float(np.clip(max(1.0, scale_val), 1.0, 10.0))
    df['flux'] = flux
    df['flux_err'] = flux_err * err_scale
    pe, pn = earth_parallax_en(t_arr, ra_deg, dec_deg, observer_au_scale=1.0)
    df['p_e'] = pe
    df['p_n'] = pn
    df['is_baseline'] = base_mask

    binned = _bin_lightcurve(df, bin_d=bin_d)
    meta = dict(
        status='ok' if len(binned) >= 15 else 'too_few_binned',
        n_raw=int(len(arr_)),
        n_drop_basic=n_drop_basic,
        n_drop_qual=n_drop_qual,
        n_clean=int(len(df)),
        n_binned=int(len(binned)),
        n_baseline_raw=int(base_mask.sum()),
        n_baseline_binned=int(binned['is_baseline'].sum()),
        span_d=float(t_arr.max() - t_arr.min()),
        dt_raw_med_d=float(np.median(np.diff(t_arr))) if len(t_arr) > 1 else np.nan,
        i_ref=i_ref,
        med_merr_raw=float(np.median(df['err_raw'].to_numpy())),
        med_rel_err_binned=float(np.median(binned['flux_err'].to_numpy() / np.maximum(binned['flux'].to_numpy(), 1e-12))) if len(binned) else np.nan,
        p2p_norm_raw=float(k_p2p) if np.isfinite(k_p2p) else np.nan,
        p2p_pairs=int(n_pairs),
        err_scale=err_scale,
        scale_method=scale_method,
        med_fwhm=med_fwhm,
        med_sky=med_sky,
        t_min=float(t_arr.min()),
        t_max=float(t_arr.max()),
    )
    return binned, meta


def process_gaia_p19(sid, raw_dir, out_dir, min_transits=25):
    """Ingest Gaia DR4 epoch CSVs with explicit status codes (no bare AssertionError)."""
    path = Path(raw_dir) / sid
    out = Path(out_dir) / sid
    out.mkdir(parents=True, exist_ok=True)
    aa_p = path / 'epoch_astrometry.csv'
    pp_p = path / 'epoch_photometry.csv'
    if not (aa_p.exists() and pp_p.exists()):
        return dict(source_id=sid, status='missing_gaia_csv')
    aa = pd.read_csv(aa_p, dtype={'source_id': str, 'transit_id': str, 'solution_id': str})
    pp = pd.read_csv(pp_p, dtype={'source_id': str, 'transit_id': str, 'solution_id': str})
    for tab in (aa, pp):
        if set(tab.source_id) != {sid} or tab.transit_id.duplicated().any():
            return dict(source_id=sid, status='invalid_gaia_ids')
    rows = []
    for r in aa.itertuples(index=False):
        t = arr(r.obs_time_tcb) / DAY_NS
        tb = t + r.obs_time_bary_corr / DAY_NS
        phi = np.deg2rad(arr(r.scan_pos_angle))
        w = arr(r.centroid_pos_al)
        sig = arr(r.centroid_pos_error_al)
        flag = arr(r.ccd_proc_flags)
        agis = arr(r.used_by_agis_al, bool)
        tf = int(r.transit_proc_flags) & 65535
        clean_transit = not (bool(tf & 32768) or (tf >> 4 & 7) == 0 or not np.isfinite(r.obs_time_bary_corr) or r.multipeak or r.blended)
        for i in range(10):
            cf = int(flag[i]) & 65535 if np.isfinite(flag[i]) else 65535
            clean = clean_transit and i > 0 and (cf & 15) in (0, 4, 9) and not (cf & (32 | 1024)) and np.isfinite([tb[i], phi[i], w[i], sig[i], r.parallax_factor_al, r.parallax_factor_ac]).all() and sig[i] > 0 and abs(w[i]) < 1e5
            rows.append(dict(
                transit_id=r.transit_id, ccd=i, t_native=t[i], t=tb[i], w=w[i], sigma=sig[i],
                sin=np.sin(phi[i]), cos=np.cos(phi[i]), scan_deg=np.rad2deg(phi[i]),
                parallax_factor_al=r.parallax_factor_al, parallax_factor_ac=r.parallax_factor_ac,
                excess_noise=r.agis_source_excess_noise, agis=agis[i], transit_flag=tf, ccd_flag=cf, clean=clean,
            ))
    a = pd.DataFrame(rows)
    if a.empty:
        return dict(source_id=sid, status='empty_astrometry', agis_ccds=0, clean_ccds=0)
    n_agis = int((a.agis & (a.ccd > 0) & np.isfinite(a.w) & np.isfinite(a.sigma) & (a.sigma > 0) & np.isfinite(a.t_native) & np.isfinite(a.sin) & np.isfinite(a.cos) & np.isfinite(a.parallax_factor_al)).sum())
    if n_agis <= 5:
        return dict(source_id=sid, status='insufficient_agis_ccds', agis_ccds=n_agis, clean_ccds=int(a.clean.sum()))
    clean = a[a.clean].copy()
    if len(clean) <= 5:
        return dict(source_id=sid, status='insufficient_clean_ccds', agis_ccds=n_agis, clean_ccds=len(clean))
    coef, n = fit_agis(a)
    residual = clean.w.to_numpy() - matrix(clean) @ coef
    scatter = np.std(residual, ddof=1)
    if not np.isfinite(scatter) or scatter <= 0:
        return dict(source_id=sid, status='zero_or_nan_scatter', agis_ccds=n, clean_ccds=len(clean))
    clean = clean.loc[np.abs(residual - np.median(residual)) <= 5.0 * scatter].copy()
    a['selected'] = a.index.isin(clean.index)
    a.to_csv(out / 'astrometry_ccd.csv', index=False)

    transit = []
    for tr, g in clean.groupby('transit_id'):
        wt = 1.0 / g.sigma.to_numpy() ** 2
        wt /= wt.sum()
        row = {k: np.dot(wt, g[k]) for k in ['t', 't_native', 'w', 'sin', 'cos', 'parallax_factor_al', 'parallax_factor_ac']}
        row['sigma'] = 1.0 / np.sqrt(np.sum(1.0 / g.sigma ** 2))
        row['n_ccd'] = len(g)
        row['n_agis_ccd'] = int(g.agis.sum())
        row['transit_id'] = tr
        row['scan_deg'] = np.rad2deg(np.arctan2(row['sin'], row['cos']))
        row['p_e'] = row['parallax_factor_al'] * row['sin'] - row['parallax_factor_ac'] * row['cos']
        row['p_n'] = row['parallax_factor_al'] * row['cos'] + row['parallax_factor_ac'] * row['sin']
        transit.append(row)
    if not transit:
        return dict(source_id=sid, status='no_selected_transits', agis_ccds=n, clean_ccds=0)
    atrans = pd.DataFrame(transit).sort_values('t')
    p = pp.merge(atrans[['transit_id', 't', 'p_e', 'p_n']], on='transit_id', validate='one_to_one')
    p['time_diff_s'] = (p.g_obs_time - p.t) * 86400.0
    p = p[np.isfinite(p.g_obs_time) & np.isfinite(p.g_flux) & np.isfinite(p.g_flux_error) & (p.g_flux > 0) & (p.g_flux_error > 0) & (p.g_n_obs > 0) & (p.time_diff_s.abs() < 90)].sort_values('g_obs_time').copy()
    atrans = atrans[atrans.transit_id.isin(p.transit_id)].copy()
    atrans.to_csv(out / 'astrometry_transit.csv', index=False)
    p.to_csv(out / 'photometry_transit.csv', index=False)
    return dict(
        source_id=sid,
        status='ok' if len(p) >= min_transits else 'too_few_transits',
        raw_photometry=len(pp), raw_astrometry=len(aa),
        matched_transits=len(p),
        selected_ccds=int(atrans.n_ccd.sum()) if len(atrans) else 0,
        transits_without_agis=int((atrans.n_agis_ccd == 0).sum()) if len(atrans) else 0,
        agis_ccds=n,
    )
