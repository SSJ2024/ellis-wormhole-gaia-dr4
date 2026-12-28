"""Phase 18 astronomical time, Earth ephemeris, and OGLE-IV photometry helpers.

Pure physical/format utilities (no detector thresholds, no outcome tuning):
  - Exact IERS UTC -> TCB offset relative to Gaia epoch J2010.0 (JD 2455197.5).
  - Analytic Meeus solar ephemeris giving (p_e, p_n) in the exact Gaia DR4
    parallax sign convention (verified against real Gaia DR4 transits in unit tests:
    +r_sun projected onto (East, North), L2 factor 1.010 for Gaia vs 1.000 for Earth).
  - Official Skowron et al. (2016) OGLE-IV BLG I-band error-bar rescaling.
  - Parsers for OGLE-IV EWS `lenses.par` / `phot.dat`, Mróz et al. (2020) GD
    `table_B1.txt` / `table_B2.txt` / `data/*.dat`, and OCVS `ident.dat` / `phot`.
  - Proper-motion propagation and angular separation utilities for crossmatching.
"""
import math
from pathlib import Path
import numpy as np
import pandas as pd

JD_GAIA_EPOCH = 2455197.5  # TCB J2010.0 = JD 2455197.5
LN10_OVER_2P5 = math.log(10.0) / 2.5
FLOOR_F_OGLE = 0.003  # Matches typical Skowron et al. (2016) epsilon floor (~3 mmag)


def hjd_utc_to_gaia_tcb(hjd_utc):
    """Convert HJD (UTC) to Gaia-frame barycentric TCB days since JD 2455197.5.

    Includes exact IERS leap seconds (2010-2026) and TT -> TCB linear drift.
    Residual HJD->BJD geometric difference is < 4 s (~4.6e-5 d), negligible for
    tE >= 5 d microlensing curves.
    """
    jd = np.asarray(hjd_utc, dtype=float)
    # TAI - UTC (seconds): 34 (2009-01-01), 35 (2012-07-01), 36 (2015-07-01), 37 (2017-01-01)
    dat = np.where(
        jd < 2456109.5, 34.0,
        np.where(jd < 2457204.5, 35.0,
                 np.where(jd < 2457754.5, 36.0, 37.0)),
    )
    tt_minus_utc = dat + 32.184
    tcb_minus_tt = 1.550505e-8 * (jd - 2443144.5) * 86400.0
    return (jd - JD_GAIA_EPOCH) + (tt_minus_utc + tcb_minus_tt) / 86400.0


def earth_parallax_en(gaia_t, ra_deg, dec_deg, observer_au_scale=1.0):
    """Compute projected (p_e, p_n) parallax factors matching Gaia DR4 sign convention.

    Verified empirically against real Gaia DR4 `astrometry_transit.csv` (unit test):
    apparent star displacement = +r_sun projected onto (East, North).
    Use `observer_au_scale=1.0` for Earth-bound OGLE (~0.004 AU accuracy) and
    `1.010` when validating against Gaia at L2.
    """
    jd = np.asarray(gaia_t, dtype=float) + JD_GAIA_EPOCH
    T = (jd - 2451545.0) / 36525.0
    L0 = np.deg2rad((280.46646 + 36000.76983 * T + 0.0003032 * T * T) % 360.0)
    M = np.deg2rad((357.52911 + 35999.05029 * T - 0.0001537 * T * T) % 360.0)
    e = 0.016708634 - 0.000042037 * T
    C = np.deg2rad(
        (1.914602 - 0.004817 * T) * np.sin(M)
        + 0.019993 * np.sin(2.0 * M)
        + 0.000289 * np.sin(3.0 * M)
    )
    lam_sun = L0 + C
    R = observer_au_scale * 1.000001018 * (1.0 - e * e) / (1.0 + e * np.cos(M + C))
    eps = np.deg2rad(23.439291 - 0.0130042 * T)
    xs = R * np.cos(lam_sun)
    ys = R * np.cos(eps) * np.sin(lam_sun)
    zs = R * np.sin(eps) * np.sin(lam_sun)
    ra = np.deg2rad(float(ra_deg))
    dec = np.deg2rad(float(dec_deg))
    e_hat = np.array([-np.sin(ra), np.cos(ra), 0.0])
    n_hat = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
    p_e = xs * e_hat[0] + ys * e_hat[1] + zs * e_hat[2]
    p_n = xs * n_hat[0] + ys * n_hat[1] + zs * n_hat[2]
    return p_e, p_n


def sexa_to_deg_ra(s):
    h, m, sec = map(float, str(s).strip().split(':'))
    return 15.0 * (h + m / 60.0 + sec / 3600.0)


def sexa_to_deg_dec(s):
    t = str(s).strip()
    sgn = -1.0 if t.startswith('-') else 1.0
    d, m, sec = map(float, t.lstrip('+-').split(':'))
    return sgn * (d + m / 60.0 + sec / 3600.0)


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    """Exact haversine angular separation in arcseconds (vectorized)."""
    r1, d1 = np.deg2rad(ra1), np.deg2rad(dec1)
    r2, d2 = np.deg2rad(ra2), np.deg2rad(dec2)
    sd = np.sin(0.5 * (d2 - d1))
    sr = np.sin(0.5 * (r2 - r1))
    a = np.clip(sd * sd + np.cos(d1) * np.cos(d2) * sr * sr, 0.0, 1.0)
    return np.rad2deg(2.0 * np.arcsin(np.sqrt(a))) * 3600.0


def propagate_gaia_to_epoch(ra_deg, dec_deg, pmra_masyr, pmdec_masyr, target_yr=2000.0, ref_yr=2017.5):
    """Linear proper-motion propagation from Gaia DR4 ref_epoch (J2017.5) to target_yr."""
    dt = float(target_yr - ref_yr)
    ra = np.asarray(ra_deg, dtype=float)
    dec = np.asarray(dec_deg, dtype=float)
    pmra = np.where(np.isfinite(pmra_masyr), np.asarray(pmra_masyr, dtype=float), 0.0)
    pmdec = np.where(np.isfinite(pmdec_masyr), np.asarray(pmdec_masyr, dtype=float), 0.0)
    cosd = np.maximum(np.cos(np.deg2rad(dec)), 1e-6)
    ra_out = (ra + (pmra * dt / 3.6e6) / cosd) % 360.0
    dec_out = np.clip(dec + (pmdec * dt / 3.6e6), -90.0, 90.0)
    return ra_out, dec_out


def load_errcorr_table(path):
    """Load Skowron et al. (2016) `errcorr-OIV-BLG-I.dat` coefficients keyed by subfield."""
    out = {}
    for ln in Path(path).read_text().splitlines():
        if not ln.strip() or ln.startswith('#'):
            continue
        p = ln.split()
        if len(p) >= 10:
            out[p[0]] = dict(
                gamma=float(p[1]),
                epsilon=float(p[2]),
                unit=float(p[3]),
                backg=float(p[4]),
                mag_01=float(p[8]),
            )
    return out


def apply_skowron_errcorr(mag, err, coeff=None):
    """Apply Skowron et al. (2016) OGLE-IV BLG I-band error-bar rescaling.

    If `coeff` is None (e.g. already-calibrated GD light curves), returns `err` copy.
    """
    m = np.asarray(mag, dtype=float)
    e = np.asarray(err, dtype=float)
    if coeff is None:
        return e.copy()
    g = float(coeff['gamma'])
    eps = float(coeff['epsilon'])
    unit = float(coeff['unit'])
    backg = float(coeff['backg'])
    mag01 = float(coeff['mag_01'])
    simple = np.hypot(g * e, eps)
    flux = np.power(10.0, 0.4 * (unit - m))
    bg = np.power(10.0, 0.4 * (unit - backg))
    flux_noise = np.sqrt(np.maximum(flux + bg, 0.0))
    mag_noise = (2.5 / math.log(10.0)) * flux_noise / np.maximum(flux, 1e-30)
    bright = np.maximum.reduce([
        e,
        np.hypot(g * mag_noise, eps),
        0.01 * np.power(10.0, 0.6 * (mag01 - m)),
    ])
    return np.where(e > 0.003, simple, bright)


def parse_ews_lenses(path, year):
    rows = []
    for ln in Path(path).read_text().splitlines():
        p = ln.split()
        if len(p) < 14 or not p[0].startswith(f'{year}-'):
            continue
        try:
            event_short = p[0]
            slug = event_short.split('-', 1)[1].lower()  # e.g. blg-0001
            rows.append(dict(
                catalogue='OGLE_EWS',
                event=f'OGLE-{event_short}',
                slug=slug,
                year=int(year),
                subfield=p[1],
                field=p[1].split('.')[0],
                star_no=p[2],
                ra=sexa_to_deg_ra(p[3]),
                dec=sexa_to_deg_dec(p[4]),
                t0_hjd=float(p[5]),
                t0_ut=p[6],
                tau=float(p[7]),
                umin=float(p[8]),
                amax=float(p[9]),
                dmag=float(p[10]),
                fbl=float(p[11]),
                i_bl=float(p[12]),
                i0=float(p[13]),
                phot_url=f'https://www.astrouw.edu.pl/ogle/ogle4/ews/{year}/{slug}/phot.dat',
            ))
        except Exception:
            continue
    return pd.DataFrame(rows)


def parse_gd_table_b1(path):
    rows = []
    for ln in Path(path).read_text().splitlines():
        if ln.startswith('#') or not ln.strip():
            continue
        name = ln[0:16].strip()
        field_full = ln[17:26].strip()
        rows.append(dict(
            catalogue='OGLE_GD_B1',
            event=name,
            slug=name,
            year=int(round(2010.0 + (float(ln[102:113]) - JD_GAIA_EPOCH) / 365.25)),
            subfield=field_full,
            field=field_full.split('.')[0],
            star_no=ln[27:33].strip(),
            ra=float(ln[58:68]),
            dec=float(ln[69:79]),
            glon=float(ln[80:90]),
            glat=float(ln[91:101]),
            t0_hjd=float(ln[102:113]),
            tau=float(ln[114:121]),
            umin=abs(float(ln[122:127])),
            i_bl=float(ln[128:134]),
            fbl=float(ln[135:140]),
            phot_url=f'https://ftp.astrouw.edu.pl/ogle/ogle4/galactic_disk_microlensing/data/{name}.dat',
        ))
    return pd.DataFrame(rows)


def parse_gd_table_b2(path):
    rows = []
    for ln in Path(path).read_text().splitlines():
        if ln.startswith('#') or not ln.strip():
            continue
        p = ln.split()
        name = p[0]
        rows.append(dict(
            catalogue='OGLE_GD_B2',
            event=name,
            slug=name,
            year=0,
            subfield='.'.join(name.split('.')[:2]),
            field=name.split('.')[0],
            star_no=name.split('.')[2] if len(name.split('.')) >= 3 else '',
            ra=float(p[3]),
            dec=float(p[4]),
            glon=float(p[5]),
            glat=float(p[6]),
            t0_hjd=np.nan,
            tau=np.nan,
            umin=np.nan,
            i_bl=np.nan,
            fbl=np.nan,
            note=' '.join(p[7:]),
            phot_url=f'https://ftp.astrouw.edu.pl/ogle/ogle4/galactic_disk_microlensing/data_c/{name}.dat',
        ))
    return pd.DataFrame(rows)


def read_ogle_phot(path, ra_deg, dec_deg, errcorr_coeff=None, hjd_offset=0.0,
                   t0_hjd=None, tau=None, floor_f=FLOOR_F_OGLE,
                   mag_min=10.0, mag_max=23.5, max_err_mag=0.5):
    """Parse an OGLE-IV I-band light curve into Gaia-time-aligned linear relative flux.

    Applies official Skowron errcorr (when `errcorr_coeff` supplied) and an
    empirical baseline-residual noise inflation factor `max(1.0, MAD_norm)` so
    under-estimated errors never inflate likelihood ratios.
    """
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
    if not rows:
        return pd.DataFrame(columns=['hjd', 't', 'mag', 'err_raw', 'err_corr', 'flux', 'flux_err', 'seeing', 'sky', 'p_e', 'p_n']), dict(n_raw=0, n_clean=0, i_ref=np.nan, mad_scale=1.0, n_baseline=0)
    df = pd.DataFrame(rows, columns=['hjd', 'mag', 'err_raw', 'seeing', 'sky']).sort_values('hjd')
    # Deduplicate exact timestamp repeats by keeping smallest error bar
    df = df.sort_values(['hjd', 'err_raw']).drop_duplicates(subset=['hjd'], keep='first').sort_values('hjd').reset_index(drop=True)
    # Remove single-epoch non-physical extreme seeing/sky? Keep basic finite/positive filter;
    # record seeing/sky for candidate diagnostics (never drop genuine peak points silently).
    err_corr = apply_skowron_errcorr(df.mag.to_numpy(), df.err_raw.to_numpy(), errcorr_coeff)
    df['err_corr'] = err_corr
    df['t'] = hjd_utc_to_gaia_tcb(df.hjd.to_numpy())
    # Baseline reference magnitude from median of baseline epochs when known, else 70th-pct (fainter) robust median
    t_arr = df.t.to_numpy()
    if t0_hjd is not None and np.isfinite(t0_hjd) and tau is not None and np.isfinite(tau) and tau > 0:
        t0_gaia = float(hjd_utc_to_gaia_tcb(np.array([t0_hjd]))[0])
        base_mask = np.abs(t_arr - t0_gaia) > max(2.5 * float(tau), 60.0)
        if base_mask.sum() < 20:
            base_mask = np.abs(t_arr - t0_gaia) > max(1.5 * float(tau), 30.0)
    else:
        base_mask = np.ones(len(df), dtype=bool)
    if base_mask.sum() >= 20:
        i_ref = float(np.median(df.mag.to_numpy()[base_mask]))
    else:
        i_ref = float(np.median(df.mag.to_numpy()))
    flux = np.power(10.0, -0.4 * (df.mag.to_numpy() - i_ref))
    flux_err = np.hypot(flux * LN10_OVER_2P5 * err_corr, floor_f * flux)
    # Empirical baseline MAD inflation (robust against unflagged event wings & outliers)
    if base_mask.sum() >= 20:
        b_res = (flux[base_mask] - 1.0) / flux_err[base_mask]
        mad_norm = float(1.4826 * np.median(np.abs(b_res - np.median(b_res))))
    else:
        b_res = (flux - np.median(flux)) / flux_err
        mad_norm = float(1.4826 * np.median(np.abs(b_res - np.median(b_res))))
    mad_scale = max(1.0, mad_norm) if np.isfinite(mad_norm) else 1.0
    df['flux'] = flux
    df['flux_err'] = flux_err * mad_scale
    pe, pn = earth_parallax_en(t_arr, ra_deg, dec_deg, observer_au_scale=1.0)
    df['p_e'] = pe
    df['p_n'] = pn
    df['is_baseline'] = base_mask
    meta = dict(
        n_raw=len(rows),
        n_clean=len(df),
        i_ref=i_ref,
        mad_norm_raw=float(mad_norm) if np.isfinite(mad_norm) else np.nan,
        mad_scale=float(mad_scale),
        n_baseline=int(base_mask.sum()),
        t_min=float(t_arr.min()),
        t_max=float(t_arr.max()),
    )
    return df, meta
