"""Phase 19 multi-survey joint physical and competitor models.

Supports arbitrary photometric streams (`OGLE_I`, `KMTC*_I`, `KMTS*_I`, `KMTA*_I`,
`Gaia_G`) jointly coupled with Gaia DR4 `AL` astrometry under a single physical
lensing trajectory `(t0, tE, u0, phi, piE)` and angular Einstein radius `thetaE`.

Fixes every Phase 18 model/optimizer bug:
  1. `_ccd_projection_joint` per-transit fallback: uses `ccd.selected & ccd.agis`
     weights for transits that have AGIS CCDs, and falls back per-transit to
     `ccd.selected` weights (matching `dev_prepare.py` transit aggregation!) for
     the 74-80% of sources containing >=1 selected transit with 0 AGIS CCDs.
     Falls back to transit-level `(sin, cos)` only when `ccd_df` is absent.
  2. Exact analytic bounded linear `(f_s, f_b)` flux profiling per photometric
     stream (`F_c(t) = f_s,c * A_c(t) + f_b,c`, enforcing `f_s,c >= 0, f_b,c >= 0`,
     `FRAC_MIN <= f_s/(f_s+f_b) <= 1.0`). Shrinks the nonlinear search from 7D
     to 5D `(t0, ln tE, ln u0, phi, piE)`, eliminates blending local minima, and
     generalizes cleanly to N surveys/sites.
  3. Finer multi-peak grid (`n_t` up to 160 + top 3 distinct photometric peak
     epochs across ground/Gaia separated by >= 20 d) and strictly symmetric
     multi-start + cross-seeding between `ellis` <-> `point` and
     `ellis_trend` <-> `point_trend`.
  4. Symmetric `ellis_trend` model sharing the exact same quadratic baseline
     freedom as `point_trend` (applied ONLY to long-baseline streams with
     `span >= 400 d`, preventing 1-season KMTNet overfitting).
  5. Exact zero-leakage API for conditional Gaia AL cross-validation.
"""
from dataclasses import dataclass, field
import math
import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from scipy.optimize import least_squares, minimize_scalar, nnls

import dev_fit as F
import lens
import phase8_detector as P8
import phase16_identifiability as P16
from prepare import matrix

TE_MIN = 5.0
TE_MAX = 3000.0
U0_MIN = 0.02
U0_MAX = 3.0
PIE_MAX = 3.0
THMAX = 100.0
FRAC_MIN = 0.05
FRAC_MAX = 1.0
MAX_AL = 100.0
TREND_MIN_SPAN_D = 400.0
TREND_DEG = 2
GRID_DURS = (7.0, 14.0, 28.0, 56.0, 110.0, 210.0, 400.0, 750.0, 1500.0)
GRID_IMPS = (0.08, 0.25, 0.6, 1.05, 1.65)
ORBIT_PERIODS = (40.0, 60.0, 90.0, 130.0, 190.0, 270.0, 380.0, 540.0, 760.0, 1080.0, 1520.0, 2150.0, 3000.0)
# Max ratio f_b / f_s corresponding to frac_s >= FRAC_MIN (0.05 -> 19.0)
FB_OVER_FS_MAX = (1.0 - FRAC_MIN) / FRAC_MIN


@dataclass
class PhotStream:
    name: str          # e.g. 'OGLE_I', 'KMTC35_I', 'Gaia_G'
    survey: str        # 'OGLE', 'KMTNet', 'Gaia'
    band: str          # 'I', 'G'
    t: np.ndarray
    f: np.ndarray
    sf: np.ndarray
    p_e: np.ndarray
    p_n: np.ndarray
    nights: np.ndarray
    xf: np.ndarray
    grid_idx: np.ndarray
    trend_basis: np.ndarray = None
    allow_trend: bool = False
    is_ground: bool = True


@dataclass
class JointData:
    source_id: str
    event: str
    streams: list
    gaia_g_idx: int
    # Gaia AL (AGIS/clean matched transits)
    ta: np.ndarray
    wa: np.ndarray
    swa: np.ndarray
    ae: np.ndarray
    an: np.ndarray
    sin_a: np.ndarray
    cos_a: np.ndarray
    psi: np.ndarray
    X: np.ndarray
    Xw: np.ndarray
    U: np.ndarray
    visit: np.ndarray
    transit_id: np.ndarray
    tmin: float
    tmax: float
    ground_tmin: float
    ground_tmax: float
    gaia_tmin: float
    gaia_tmax: float
    cat_t0: float = np.nan
    cat_tau: float = np.nan
    cat_u0: float = np.nan
    ccd_df: object = None
    meta: dict = field(default_factory=dict)

    @property
    def n_obs(self):
        return int(sum(len(s.t) for s in self.streams) + len(self.ta))

    @property
    def n_streams(self):
        return len(self.streams)

    @property
    def n_trend_streams(self):
        return sum(1 for s in self.streams if s.allow_trend)

    @property
    def ground_streams(self):
        return [s for s in self.streams if s.is_ground]

    @property
    def gaia_stream(self):
        return self.streams[self.gaia_g_idx]

    def pro(self, y):
        return y - self.U @ (self.U.T @ y)


def _trend_basis(t, deg=TREND_DEG):
    t_mid = float(np.mean(t))
    half = max(0.5 * float(np.max(t) - np.min(t)), 1.0)
    tn = (np.asarray(t, dtype=float) - t_mid) / half
    return np.vander(tn, deg + 1, increasing=True)[:, 1:]


def _select_grid_indices(t, f, sf, max_n=200):
    n = len(t)
    if n <= max_n:
        return np.arange(n, dtype=int)
    uni = np.linspace(0, n - 1, int(max_n * 0.65), dtype=int)
    z = (f - np.median(f)) / np.maximum(sf, 1e-12)
    top_pos = np.argsort(z)[-int(max_n * 0.25):]
    top_neg = np.argsort(z)[:int(max_n * 0.10)]
    return np.unique(np.concatenate([uni, top_pos, top_neg]))


def make_phot_stream(name, survey, band, t, f, sf, p_e, p_n, nights=None,
                     is_ground=True, allow_trend=None, max_grid_n=200):
    t = np.asarray(t, dtype=float)
    f = np.asarray(f, dtype=float)
    sf = np.asarray(sf, dtype=float)
    pe = np.asarray(p_e, dtype=float)
    pn = np.asarray(p_n, dtype=float)
    order = np.argsort(t)
    t, f, sf, pe, pn = t[order], f[order], sf[order], pe[order], pn[order]
    if nights is None:
        nights = np.floor(t - 0.5).astype(int)
    else:
        nights = np.asarray(nights, dtype=int)[order]
    for arr in (t, f, sf, pe, pn):
        if not np.isfinite(arr).all():
            raise ValueError(f'nonfinite array in stream {name}')
    if np.any(sf <= 0):
        raise ValueError(f'nonpositive error in stream {name}')
    span = float(t.max() - t.min()) if len(t) else 0.0
    if allow_trend is None:
        allow_trend = bool(span >= TREND_MIN_SPAN_D)
    tb = _trend_basis(t, TREND_DEG) if (len(t) >= 6 and allow_trend) else None
    return PhotStream(
        name=str(name), survey=str(survey), band=str(band),
        t=t, f=f, sf=sf, p_e=pe, p_n=pn, nights=nights,
        xf=f / sf, grid_idx=_select_grid_indices(t, f, sf, max_n=max_grid_n),
        trend_basis=tb, allow_trend=bool(allow_trend and tb is not None),
        is_ground=bool(is_ground),
    )


def build_joint_data(source_id, event, ogle_df, gaia_p, gaia_a, kmt_streams=None,
                     ccd_df=None, floor_f_gaia=F.FLOOR_F, floor_a_gaia=F.FLOOR_A,
                     cat_t0=np.nan, cat_tau=np.nan, cat_u0=np.nan,
                     visit_weighted_al=False, meta=None):
    """Build multi-survey JointData bundle (OGLE_I + optional KMTNet streams + Gaia_G + Gaia_AL)."""
    od = ogle_df.sort_values('t').reset_index(drop=True)
    gp = gaia_p.sort_values('g_obs_time').reset_index(drop=True)
    ga = gaia_a.sort_values('t').reset_index(drop=True)
    if len(gp) != len(ga) or not np.array_equal(gp.transit_id.astype(str).to_numpy(), ga.transit_id.astype(str).to_numpy()):
        gp = gp.set_index(gp.transit_id.astype(str)).loc[ga.transit_id.astype(str)].reset_index(drop=True)
    if len(od) < 20 or len(ga) < 12:
        raise ValueError('insufficient epochs in JointData')
    X = matrix(ga)
    if np.linalg.matrix_rank(X) < 5:
        raise ValueError('rank-deficient Gaia astrometric design matrix')

    streams = [
        make_phot_stream(
            'OGLE_I', 'OGLE', 'I',
            od.t.to_numpy(float), od.flux.to_numpy(float), od.flux_err.to_numpy(float),
            od.p_e.to_numpy(float), od.p_n.to_numpy(float),
            nights=np.floor(od.hjd.to_numpy(float) - 0.5).astype(int),
            is_ground=True,
        )
    ]
    if kmt_streams:
        for sname, kdf in kmt_streams:
            if kdf is None or len(kdf) < 15:
                continue
            streams.append(make_phot_stream(
                sname, 'KMTNet', 'I',
                kdf.t.to_numpy(float), kdf.flux.to_numpy(float), kdf.flux_err.to_numpy(float),
                kdf.p_e.to_numpy(float), kdf.p_n.to_numpy(float),
                nights=np.floor(kdf.hjd.to_numpy(float) - 0.5).astype(int),
                is_ground=True, max_grid_n=120,
            ))

    tg = gp.g_obs_time.to_numpy(float)
    fg = gp.g_flux.to_numpy(float)
    sfg = np.hypot(gp.g_flux_error.to_numpy(float), floor_f_gaia * fg)
    gaia_g_idx = len(streams)
    streams.append(make_phot_stream(
        'Gaia_G', 'Gaia', 'G',
        tg, fg, sfg, gp.p_e.to_numpy(float), gp.p_n.to_numpy(float),
        nights=np.floor(tg + 2455197.5 - 0.5).astype(int),
        is_ground=False, max_grid_n=200,
    ))

    ta = ga.t.to_numpy(float)
    wa = ga.w.to_numpy(float)
    swa = np.hypot(ga.sigma.to_numpy(float), floor_a_gaia)
    visit = P8.visits(ga)
    if visit_weighted_al:
        swa = swa * P16.visit_weights(visit)
    ae = ga.p_e.to_numpy(float)
    an = ga.p_n.to_numpy(float)
    sin_a = ga.sin.to_numpy(float)
    cos_a = ga.cos.to_numpy(float)
    psi = np.arctan2(sin_a, cos_a)
    Xw = X / swa[:, None]
    U = np.linalg.svd(Xw, full_matrices=False)[0]

    for arr in (ta, wa, swa, ae, an, sin_a, cos_a):
        if not np.isfinite(arr).all():
            raise ValueError('nonfinite Gaia AL array in JointData')
    if np.any(swa <= 0):
        raise ValueError('nonpositive Gaia AL uncertainty in JointData')

    g_tmin = float(min(s.t.min() for s in streams if s.is_ground))
    g_tmax = float(max(s.t.max() for s in streams if s.is_ground))
    ga_tmin = float(tg.min())
    ga_tmax = float(tg.max())
    return JointData(
        source_id=str(source_id), event=str(event),
        streams=streams, gaia_g_idx=gaia_g_idx,
        ta=ta, wa=wa, swa=swa, ae=ae, an=an, sin_a=sin_a, cos_a=cos_a, psi=psi,
        X=X, Xw=Xw, U=U, visit=visit, transit_id=ga.transit_id.astype(str).to_numpy(),
        tmin=float(min(g_tmin, ga_tmin)), tmax=float(max(g_tmax, ga_tmax)),
        ground_tmin=g_tmin, ground_tmax=g_tmax, gaia_tmin=ga_tmin, gaia_tmax=ga_tmax,
        cat_t0=float(cat_t0) if np.isfinite(cat_t0) else np.nan,
        cat_tau=float(cat_tau) if np.isfinite(cat_tau) else np.nan,
        cat_u0=float(abs(cat_u0)) if np.isfinite(cat_u0) else np.nan,
        ccd_df=ccd_df, meta=dict(meta or {}),
    )


def subset_al_geometry(jd, mask):
    m = np.asarray(mask, dtype=bool)
    X = jd.X[m]
    if len(X) < 12 or np.linalg.matrix_rank(X) < 5:
        return None
    swa = jd.swa[m]
    Xw = X / swa[:, None]
    U = np.linalg.svd(Xw, full_matrices=False)[0]
    return dict(
        mask=m, ta=jd.ta[m], swa=swa, ae=jd.ae[m], an=jd.an[m],
        sin_a=jd.sin_a[m], cos_a=jd.cos_a[m], psi=jd.psi[m],
        X=X, Xw=Xw, U=U,
        pro=lambda y, U=U: y - U @ (U.T @ y),
    )


def solve_fs_fb_bounded(mag, xf, sf, fb_over_fs_max=FB_OVER_FS_MAX):
    """Exact global least-squares solution for F = f_s * A + f_b with f_s >= 0, 0 <= f_b <= R * f_s.

    Equivalent to Phase 18's `F_base * [1 + frac * (A - 1)]` with `frac in [FRAC_MIN, 1.0]`,
    solved analytically in closed form (zero iterative overhead, globally optimal).
    """
    a = mag / sf
    b = 1.0 / sf
    aa = float(a @ a)
    bb = float(b @ b)
    ab = float(a @ b)
    ay = float(a @ xf)
    by = float(b @ xf)
    det = aa * bb - ab * ab
    if det > 1e-24 * max(aa * bb, 1e-30):
        fs = (bb * ay - ab * by) / det
        fb = (aa * by - ab * ay) / det
        if fs >= 0.0 and fb >= 0.0 and fb <= fb_over_fs_max * fs:
            r = xf - (fs * a + fb * b)
            return r, fs, fb
    # Check active boundary rays:
    # 1) f_b = 0 (unblended, frac=1.0)
    fs1 = max(0.0, ay / max(aa, 1e-30))
    r1 = xf - fs1 * a
    c1 = float(r1 @ r1)
    # 2) f_b = R * f_s (maximally blended, frac=FRAC_MIN)
    v = a + fb_over_fs_max * b
    fs2 = max(0.0, float(v @ xf) / max(float(v @ v), 1e-30))
    fb2 = fb_over_fs_max * fs2
    r2 = xf - fs2 * v
    c2 = float(r2 @ r2)
    if c1 <= c2:
        return r1, fs1, 0.0
    return r2, fs2, fb2


def solve_fs_fb_trend(mag, xf, sf, trend_basis, fb_over_fs_max=FB_OVER_FS_MAX):
    """Profile F = f_s * A + f_b + c1*tn + c2*tn^2 with f_s >= 0, f_b >= 0, frac >= FRAC_MIN."""
    M = np.column_stack([mag, np.ones(len(mag)), trend_basis]) / sf[:, None]
    co = np.linalg.lstsq(M, xf, rcond=None)[0]
    fs, fb = float(co[0]), float(co[1])
    if fs >= 0.0 and fb >= 0.0 and fb <= fb_over_fs_max * max(fs, 1e-30):
        return xf - M @ co, co
    # Boundary 1: f_b = 0
    M1 = np.column_stack([mag, trend_basis]) / sf[:, None]
    c1_ = np.linalg.lstsq(M1, xf, rcond=None)[0]
    if c1_[0] < 0.0:
        c1_ = np.r_[0.0, np.linalg.lstsq(M1[:, 1:], xf, rcond=None)[0]]
    r1 = xf - M1 @ c1_
    chi1 = float(r1 @ r1)
    # Boundary 2: f_b = R * f_s
    M2 = np.column_stack([mag + fb_over_fs_max, trend_basis]) / sf[:, None]
    c2_ = np.linalg.lstsq(M2, xf, rcond=None)[0]
    if c2_[0] < 0.0:
        c2_ = np.r_[0.0, np.linalg.lstsq(M2[:, 1:], xf, rcond=None)[0]]
    r2 = xf - M2 @ c2_
    chi2 = float(r2 @ r2)
    if chi1 <= chi2:
        return r1, np.r_[c1_[0], 0.0, c1_[1:]]
    return r2, np.r_[c2_[0], fb_over_fs_max * c2_[0], c2_[1:]]


def _stream_frac(fs, fb):
    tot = fs + fb
    if tot <= 0.0:
        return 1.0
    return float(np.clip(fs / tot, FRAC_MIN, FRAC_MAX))


def _eval_al_linear(k_vec, ya, swa, pro, psi, scan_k=None, thmax=THMAX):
    if scan_k is None:
        kk = max(float(k_vec @ k_vec), 1e-20)
        th = float(np.clip((k_vec @ ya) / kk, 0.0, thmax))
        return ya - th * k_vec, th, (0.0, 0.0)
    hs = pro(np.sin(scan_k * psi) / swa)
    hc = pro(np.cos(scan_k * psi) / swa)
    A = np.column_stack([k_vec, hs, hc])
    co = np.linalg.lstsq(A, ya, rcond=None)[0]
    th = float(co[0])
    if th < 0.0 or th > thmax:
        th = float(np.clip(th, 0.0, thmax))
        hco = np.linalg.lstsq(A[:, 1:], ya - th * k_vec, rcond=None)[0]
        co = np.array([th, float(hco[0]), float(hco[1])], dtype=float)
    return ya - A @ co, float(co[0]), (float(co[1]), float(co[2]))


def null_fit(jd):
    chi_s = {}
    base_s = {}
    tot = 0.0
    for s in jd.streams:
        g = 1.0 / s.sf
        f0 = max(0.0, float((g @ s.xf) / (g @ g)))
        r = s.xf - f0 * g
        c = float(r @ r)
        chi_s[s.name] = c
        base_s[s.name] = f0
        tot += c
    ra = jd.pro(jd.wa / jd.swa)
    ca = float(ra @ ra)
    chi_ground = float(sum(chi_s[s.name] for s in jd.streams if s.is_ground))
    chi_g = float(chi_s[jd.gaia_stream.name])
    k = len(jd.streams) + 5
    return dict(
        chi2_streams=chi_s, base_streams=base_s,
        chi2_ground=chi_ground, chi2_G=chi_g, chi2_AL=ca,
        chi2_I=float(chi_s.get('OGLE_I', chi_ground)),
        chi2=float(tot + ca), k=k, bic=float(tot + ca + k * math.log(max(jd.n_obs, 1))),
    )


def classify_bound(info, tmin, tmax, tol=1e-5):
    t0 = float(info['t0'])
    tE = float(info['tE'])
    u0 = abs(float(info['u0']))
    piE = float(info['piE'])
    th = float(info['thetaE'])
    t0_edge = bool(np.isclose(t0, tmin, atol=1e-4) or np.isclose(t0, tmax, atol=1e-4))
    te_cap = bool(
        np.isclose(np.log(max(tE, 1e-12)), np.log(TE_MIN), atol=tol)
        or np.isclose(np.log(max(tE, 1e-12)), np.log(TE_MAX), atol=tol)
    )
    u0_cap = bool(
        np.isclose(np.log(max(u0, 1e-12)), np.log(U0_MIN), atol=tol)
        or np.isclose(np.log(max(u0, 1e-12)), np.log(U0_MAX), atol=tol)
    )
    pie_zero = bool(np.isclose(piE, 0.0, atol=tol))
    pie_hi = bool(np.isclose(piE, PIE_MAX, atol=tol))
    th_hi = bool(th > THMAX - tol)
    return dict(
        t0_edge=t0_edge, te_cap=te_cap, u0_cap=u0_cap,
        pie_zero_limit=pie_zero, pie_hi_cap=pie_hi, theta_hi_cap=th_hi,
        artificial_cap=bool(te_cap or u0_cap or pie_hi or th_hi),
    )


def predict_model_arrays(jd, info, model_name):
    """Return dict of per-stream predicted fluxes, ratios, u arrays, and AL shift."""
    fn = F.MODELS[model_name]
    sgn = float(np.sign(info['u0']) or 1.0)
    par5 = np.array([info['t0'], math.log(info['tE']), math.log(abs(info['u0'])), info['phi'], info['piE']], dtype=float)
    pred_flux = {}
    ratios = {}
    u_streams = {}
    for s in jd.streams:
        _, _, u = F.track(s.t, s.p_e, s.p_n, par5, sgn)
        m, _ = fn(u)
        co = info['stream_coeffs'][s.name]
        fs, fb = float(co[0]), float(co[1])
        pred = fs * m + fb
        if len(co) > 2 and s.trend_basis is not None:
            pred = pred + s.trend_basis @ np.asarray(co[2:], dtype=float)
        base = max(fs + fb, 1e-30)
        frac = _stream_frac(fs, fb)
        pred_flux[s.name] = pred
        ratios[s.name] = 1.0 + frac * (m - 1.0)
        u_streams[s.name] = u
    ue, un, ua = F.track(jd.ta, jd.ae, jd.an, par5, sgn)
    ma, sc = fn(ua)
    fa = float(info.get('frac_AL', info['frac_G']))
    wt = fa * ma / (1.0 - fa + fa * ma)
    shift_al = float(info['thetaE']) * sc * (ue * jd.sin_a + un * jd.cos_a) * wt
    return dict(pred_flux=pred_flux, ratios=ratios, u_streams=u_streams, shift_al=shift_al, u_al=ua)


def _distinct_peak_times(jd, max_peaks=3, min_sep_d=20.0):
    """Model-agnostic top distinct photometric peak epochs across ground & Gaia streams."""
    cands = []
    for s in jd.streams:
        z = (s.f - np.median(s.f)) / np.maximum(s.sf, 1e-12)
        if len(z):
            idx = np.argsort(z)[::-1]
            for ix in idx[:30]:
                cands.append((float(z[ix]), float(s.t[ix])))
    cands.sort(reverse=True)
    picked = []
    for _, tt in cands:
        if all(abs(tt - p) >= min_sep_d for p in picked):
            picked.append(tt)
            if len(picked) >= max_peaks:
                break
    return picked


def fit_physical(jd, model_name, train_al_mask=None, train_al_override=None,
                 trend_deg=0, free_al_frac=False, scan_k=None,
                 warm_starts=None, max_nfev=150, n_grid_seeds=5, al_only_seeds=False,
                 include_data_peaks=True, return_residuals=False):
    """Fit multi-survey physical lensing model with exact linear `(f_s, f_b)` profiling.

    Strictly respects `train_al_mask` + `train_al_override`: held-out AL never
    enters the objective, grid, starts, projection, or fitted parameters.
    """
    fn = F.MODELS[model_name]
    if train_al_mask is None:
        ag = dict(
            mask=np.ones(len(jd.ta), dtype=bool),
            ta=jd.ta, swa=jd.swa, ae=jd.ae, an=jd.an,
            sin_a=jd.sin_a, cos_a=jd.cos_a, psi=jd.psi,
            X=jd.X, Xw=jd.Xw, U=jd.U, pro=jd.pro,
        )
        tw = jd.wa
    else:
        ag = subset_al_geometry(jd, train_al_mask)
        if ag is None:
            raise ValueError('rank-deficient training AL fold')
        tw = np.asarray(train_al_override, dtype=float)
        if tw.shape != (len(ag['ta']),) or not np.isfinite(tw).all():
            raise ValueError('invalid train_al_override')

    ya = ag['pro'](tw / ag['swa'])
    ya2 = float(ya @ ya)
    use_trend = bool(trend_deg == 2)

    lo = np.array([jd.tmin, math.log(TE_MIN), math.log(U0_MIN), -8.0 * math.pi, 0.0], dtype=float)
    hi = np.array([jd.tmax, math.log(TE_MAX), math.log(U0_MAX), 8.0 * math.pi, PIE_MAX], dtype=float)
    xscale = [80.0, 1.0, 1.0, 1.0, 0.3]
    if free_al_frac:
        lo = np.r_[lo, FRAC_MIN]
        hi = np.r_[hi, FRAC_MAX]
        xscale.append(0.3)

    def calc(par, sgn, detail=False):
        par5 = par[:5]
        res_parts = []
        r_streams = {}
        co_streams = {}
        frac_g = 1.0
        for i_s, s in enumerate(jd.streams):
            _, _, u = F.track(s.t, s.p_e, s.p_n, par5, sgn)
            m, _ = fn(u)
            if use_trend and s.allow_trend:
                rs, co = solve_fs_fb_trend(m, s.xf, s.sf, s.trend_basis)
            else:
                rs, fs, fb = solve_fs_fb_bounded(m, s.xf, s.sf)
                co = np.array([fs, fb], dtype=float)
            res_parts.append(rs)
            if detail:
                r_streams[s.name] = rs
                co_streams[s.name] = co
            if i_s == jd.gaia_g_idx:
                frac_g = _stream_frac(float(co[0]), float(co[1]))
        fa_s = float(par[5]) if free_al_frac else frac_g
        ue, un, ua = F.track(ag['ta'], ag['ae'], ag['an'], par5, sgn)
        ma, sc = fn(ua)
        wt = fa_s * ma / (1.0 - fa_s + fa_s * ma)
        k_vec = ag['pro'](sc * (ue * ag['sin_a'] + un * ag['cos_a']) * wt / ag['swa'])
        ra, th, hco = _eval_al_linear(k_vec, ya, ag['swa'], ag['pro'], ag['psi'], scan_k=scan_k, thmax=THMAX)
        res_parts.append(ra)
        all_r = np.concatenate(res_parts)
        if detail:
            shift_tr = th * sc * (ue * ag['sin_a'] + un * ag['cos_a']) * wt
            if scan_k is not None:
                shift_tr = shift_tr + hco[0] * np.sin(scan_k * ag['psi']) + hco[1] * np.cos(scan_k * ag['psi'])
            pos = np.linalg.lstsq(ag['Xw'], (tw - shift_tr) / ag['swa'], rcond=None)[0]
            return all_r, r_streams, ra, co_streams, frac_g, fa_s, th, hco, pos
        return all_r

    # Deterministic rectilinear grid with dense centers + top 3 distinct peaks
    peaks = _distinct_peak_times(jd, max_peaks=3, min_sep_d=20.0) if include_data_peaks else []
    grid_rows = []
    for te in GRID_DURS:
        n_t = max(10, int(np.ceil((jd.tmax - jd.tmin) / max(10.0, te / 2.5))) + 1)
        centers = np.linspace(jd.tmin, jd.tmax, min(n_t, 160))
        if peaks:
            centers = np.unique(np.r_[centers, peaks])
        for t in centers:
            for b in GRID_IMPS:
                grid_rows.append((t, math.log(te), math.log(b)))
    grid = np.asarray(grid_rows, dtype=float)
    t0g, ltg, lug = grid.T
    teg = np.exp(ltg)
    bg = np.exp(lug)

    # Precompute photometric grid scores on subsampled indices (fast vectorized projection)
    phot_scores = np.zeros(len(grid), dtype=float)
    if not al_only_seeds:
        for s in jd.streams:
            gi = s.grid_idx
            tg_, xfg_, sfg_ = s.t[gi], s.xf[gi], s.sf[gi]
            q_ = (tg_[None, :] - t0g[:, None]) / teg[:, None]
            m_, _ = fn(np.hypot(q_, bg[:, None]))
            # Quick unblended + 0.5 blended best proxy
            g_best = np.full(len(grid), np.inf, dtype=float)
            xf2 = float(xfg_ @ xfg_)
            for fr in (1.0, 0.5):
                A = (1.0 + fr * (m_ - 1.0)) / sfg_
                A /= np.maximum(np.linalg.norm(A, axis=1)[:, None], 1e-20)
                sc_s = xf2 - (A @ xfg_) ** 2
                g_best = np.minimum(g_best, sc_s)
            phot_scores += g_best

    qag = (ag['ta'][None, :] - t0g[:, None]) / teg[:, None]
    ma_g, sc_g = fn(np.hypot(qag, bg[:, None]))
    ent = []
    fr_list = (0.7,) if al_only_seeds else (0.75,)
    for fr_g in fr_list:
        wt = fr_g * ma_g / (1.0 - fr_g + fr_g * ma_g)
        for sgn in (-1.0, 1.0):
            V1 = sc_g * (qag * ag['sin_a'] + sgn * bg[:, None] * ag['cos_a']) * wt / ag['swa']
            V2 = sc_g * (qag * ag['cos_a'] - sgn * bg[:, None] * ag['sin_a']) * wt / ag['swa']
            V1 -= V1 @ ag['U'] @ ag['U'].T
            V2 -= V2 @ ag['U'] @ ag['U'].T
            m11 = np.sum(V1 * V1, axis=1)
            m22 = np.sum(V2 * V2, axis=1)
            m12 = np.sum(V1 * V2, axis=1)
            det = np.maximum(m11 * m22 - m12 * m12, 1e-20)
            v1 = V1 @ ya
            v2 = V2 @ ya
            b1 = (m22 * v1 - m12 * v2) / det
            b2 = (m11 * v2 - m12 * v1) / det
            th = np.hypot(b1, b2)
            rate = np.minimum(1.0, THMAX / np.maximum(th, 1e-20))
            b1 *= rate
            b2 *= rate
            al_sc = ya2 - 2.0 * (b1 * v1 + b2 * v2) + b1 * b1 * m11 + 2.0 * b1 * b2 * m12 + b2 * b2 * m22
            tot = phot_scores + al_sc
            ang = np.arctan2(b2, b1)
            for ix in np.argsort(tot)[:30]:
                ent.append((float(tot[ix]), int(ix), sgn, float(ang[ix])))
    ent.sort()

    starts = []
    if warm_starts:
        for ws in warm_starts:
            if ws is None or not np.isfinite(ws.get('t0', np.nan)):
                continue
            sg = float(np.sign(ws['u0']) or 1.0)
            pies = (float(ws['piE']), 0.05, 0.7) if use_trend else (float(ws['piE']), 0.05)
            for pie in pies:
                vec = [
                    float(ws['t0']), math.log(max(float(ws['tE']), TE_MIN)),
                    math.log(max(abs(float(ws['u0'])), U0_MIN)),
                    float(ws['phi']), float(np.clip(pie, 0.0, PIE_MAX)),
                ]
                if free_al_frac:
                    vec.append(float(np.clip(ws.get('frac_AL', ws.get('frac_G', 0.8)), FRAC_MIN, FRAC_MAX)))
                starts.append((sg, np.asarray(vec, dtype=float)))

    if include_data_peaks and np.isfinite(jd.cat_t0) and np.isfinite(jd.cat_tau) and np.isfinite(jd.cat_u0):
        t0c = float(np.clip(jd.cat_t0, jd.tmin, jd.tmax))
        tec = float(np.clip(jd.cat_tau, TE_MIN, TE_MAX))
        u0c = float(np.clip(abs(jd.cat_u0), U0_MIN, U0_MAX))
        for sg in (-1.0, 1.0):
            vec = [t0c, math.log(tec), math.log(u0c), 0.0, 0.05]
            if free_al_frac:
                vec.append(0.8)
            starts.append((sg, np.asarray(vec, dtype=float)))

    chosen = []
    if n_grid_seeds > 0:
        for _, ix, sgn, ang in ent:
            tt, ltt, luu = grid[ix]
            if any(abs(tt - z[0]) < max(10.0, 0.2 * math.exp(ltt)) and abs(ltt - z[1]) < 0.4 and sgn == sy for sy, z in chosen):
                continue
            chosen.append((sgn, (tt, ltt, luu)))
            vec = [tt, ltt, luu, ang, 0.05 if not al_only_seeds else 0.5]
            if free_al_frac:
                vec.append(0.75)
            starts.append((sgn, np.asarray(vec, dtype=float)))
            if len(chosen) >= n_grid_seeds:
                break
    if chosen:
        sg0, (tt0, ltt0, luu0) = chosen[0]
        ang0 = starts[-len(chosen)][1][3]
        for pie0, s_use in ((0.05, -sg0), (0.5, sg0)):
            vec = [tt0, ltt0, luu0, ang0, pie0]
            if free_al_frac:
                vec.append(0.75)
            starts.append((s_use, np.asarray(vec, dtype=float)))

    best = None
    n_conv = 0
    for sgn, x0 in starts:
        init = np.clip(x0, lo + 1e-7, hi - 1e-7)
        r0 = calc(init, sgn)
        v0 = float(r0 @ r0)
        if best is None or v0 < best[0]:
            best = (v0, sgn, init.copy(), True)
        res = least_squares(
            lambda z: calc(z, sgn),
            init, bounds=(lo, hi), x_scale=xscale,
            max_nfev=max_nfev, ftol=1e-6, xtol=1e-6, gtol=1e-6,
        )
        n_conv += int(res.success)
        v = float(res.fun @ res.fun)
        if v < best[0]:
            best = (v, sgn, res.x.copy(), bool(res.success))

    chi, sgn, x, ok = best
    _, r_streams, ra, co_streams, frac_g, fa_s, th, hco, pos = calc(x, sgn, detail=True)
    if not (np.isfinite(chi) and np.isfinite(th) and np.isfinite(pos).all()):
        raise ValueError(f'nonfinite {model_name} fit')

    chi_s = {k: float(v @ v) for k, v in r_streams.items()}
    ca = float(ra @ ra)
    ci_tot = float(sum(chi_s[s.name] for s in jd.streams if s.is_ground))
    cg = float(chi_s[jd.gaia_stream.name])
    chi_kmt = float(sum(chi_s[s.name] for s in jd.streams if s.survey == 'KMTNet'))
    n_kmt = sum(len(s.t) for s in jd.streams if s.survey == 'KMTNet')
    n_ground = sum(len(s.t) for s in jd.streams if s.is_ground)
    n_eff = n_ground + len(jd.gaia_stream.t) + len(ag['ta'])

    k_trend = (2 * jd.n_trend_streams) if use_trend else 0
    k = 11 + 2 * jd.n_streams + k_trend + int(free_al_frac) + (2 if scan_k is not None else 0)
    ogle_co = co_streams['OGLE_I']
    frac_i = _stream_frac(float(ogle_co[0]), float(ogle_co[1]))
    info = dict(
        model=model_name + ('_trend' if use_trend else ''),
        chi2=float(ci_tot + cg + ca),
        chi2_streams=chi_s,
        stream_coeffs={k: v.tolist() for k, v in co_streams.items()},
        chi2_ground=ci_tot, chi2_I=float(chi_s['OGLE_I']), chi2_KMT=chi_kmt,
        n_ground=int(n_ground), n_KMT=int(n_kmt),
        chi2_G=cg, chi2_AL=ca,
        k=int(k),
        bic=float(ci_tot + cg + ca + k * math.log(max(n_eff, 1))),
        t0=float(x[0]), tE=float(math.exp(x[1])), u0=float(sgn * math.exp(x[2])),
        phi=float(x[3]), piE=float(x[4]),
        frac_I=frac_i, frac_G=float(frac_g), frac_AL=float(fa_s),
        thetaE=float(th),
        scan_sin=float(hco[0]), scan_cos=float(hco[1]),
        n_starts=int(len(starts)), n_converged=int(n_conv), success=bool(ok),
        **{f'pos{i}': float(v) for i, v in enumerate(pos)},
    )
    info.update(classify_bound(info, jd.tmin, jd.tmax))
    if return_residuals:
        return info, pos, (r_streams, ra)
    return info, pos


def predict_al_heldout(jd, info, pos, model_name, test_mask, scan_k=None):
    m = np.asarray(test_mask, dtype=bool)
    fn = F.MODELS[model_name]
    sgn = float(np.sign(info['u0']) or 1.0)
    par5 = np.array([info['t0'], math.log(info['tE']), math.log(abs(info['u0'])), info['phi'], info['piE']], dtype=float)
    ue, un, ua = F.track(jd.ta[m], jd.ae[m], jd.an[m], par5, sgn)
    ma, sc = fn(ua)
    fa = float(info.get('frac_AL', info['frac_G']))
    wt = fa * ma / (1.0 - fa + fa * ma)
    shift = float(info['thetaE']) * sc * (ue * jd.sin_a[m] + un * jd.cos_a[m]) * wt
    if scan_k is not None:
        shift = shift + info['scan_sin'] * np.sin(scan_k * jd.psi[m]) + info['scan_cos'] * np.cos(scan_k * jd.psi[m])
    return jd.X[m] @ pos + shift


def _ccd_projection_joint(jd):
    """Per-transit exact CCD projection (AGIS where available, else selected CCDs, else transit-level)."""
    if jd.ccd_df is None or len(jd.ccd_df) == 0:
        t = jd.ta
        s = jd.sin_a
        c = jd.cos_a
        def proj(t0, w):
            z = np.exp(-0.5 * ((t - t0) / w) ** 2)
            return np.column_stack([s * z, c * z])
        return proj

    c_all = jd.ccd_df[jd.ccd_df.transit_id.astype(str).isin(jd.transit_id)].copy()
    if 'selected' in c_all.columns:
        c_all = c_all[c_all.selected.astype(bool)].copy()
    tids = pd.Series(jd.transit_id.astype(str))
    # Use AGIS CCDs for transits that have >=1 AGIS CCD; fall back to selected CCDs ONLY for transits lacking AGIS CCDs.
    agis_tids = set(c_all.loc[c_all.agis.astype(bool), 'transit_id'].astype(str)) if 'agis' in c_all.columns else set()
    keep_mask = c_all.agis.astype(bool) | (~c_all.transit_id.astype(str).isin(agis_tids))
    cd = c_all[keep_mask].copy()
    tmap = {v: i for i, v in enumerate(jd.transit_id.astype(str))}
    idx = cd.transit_id.astype(str).map(tmap).to_numpy(int)
    wt = 1.0 / np.maximum(cd.sigma.to_numpy(float), 1e-12) ** 2
    den = np.bincount(idx, weights=wt, minlength=len(jd.ta))
    if np.any(den <= 0):
        # Safety check: if a transit somehow has no CCD rows in ccd_df, fall back per-transit to transit-level
        miss = np.flatnonzero(den <= 0)
        t_c = np.r_[cd.t.to_numpy(float), jd.ta[miss]]
        ws = np.r_[wt * cd.sin.to_numpy(float), jd.sin_a[miss]]
        wc = np.r_[wt * cd.cos.to_numpy(float), jd.cos_a[miss]]
        idx = np.r_[idx, miss]
        den = den.copy()
        den[miss] = 1.0
    else:
        t_c = cd.t.to_numpy(float)
        ws = wt * cd.sin.to_numpy(float)
        wc = wt * cd.cos.to_numpy(float)

    def proj(t0, w):
        z = np.exp(-0.5 * ((t_c - t0) / w) ** 2)
        return np.column_stack([
            np.bincount(idx, weights=ws * z, minlength=len(den)) / den,
            np.bincount(idx, weights=wc * z, minlength=len(den)) / den,
        ])
    return proj


def fit_smooth_bump_dip_tied(jd, train_al_mask=None, train_al_override=None, projection=None):
    """Empirical symmetric Gaussian bump + flanking dips shared across ALL phot streams + 2D smooth AL."""
    if train_al_mask is None:
        ag = dict(mask=np.ones(len(jd.ta), dtype=bool), swa=jd.swa, Xw=jd.Xw, U=jd.U, pro=jd.pro)
        tw = jd.wa
    else:
        ag = subset_al_geometry(jd, train_al_mask)
        if ag is None:
            raise ValueError('rank-deficient training AL fold')
        tw = np.asarray(train_al_override, dtype=float)
    proj = _ccd_projection_joint(jd) if projection is None else projection
    m = ag['mask']
    ya = ag['pro'](tw / ag['swa'])
    scales = [max(float(np.linalg.norm(s.xf)), 1.0) for s in jd.streams]

    def band_res(s, scale, t0, w):
        k0 = np.exp(-0.5 * ((s.t - t0) / w) ** 2)
        km = np.exp(-0.5 * ((s.t - (t0 - 2.0 * w)) / w) ** 2)
        kp = np.exp(-0.5 * ((s.t - (t0 + 2.0 * w)) / w) ** 2)
        M = np.column_stack([np.ones(len(s.t)), k0, 1.0 - 0.5 * (km + kp)]) / s.sf[:, None]
        co = nnls(M, s.xf / scale, maxiter=100)[0] * scale
        return s.xf - M @ co, co

    def calc(p, detail=False):
        t0, lw, lag = p
        w = math.exp(lw)
        r_parts = []
        c_dict = {}
        for s, sc in zip(jd.streams, scales):
            rs, cs = band_res(s, sc, t0, w)
            r_parts.append(rs)
            if detail:
                c_dict[s.name] = cs
        H = proj(t0 + lag * w, w)
        Hw = H[m] / ag['swa'][:, None]
        A = Hw - ag['U'] @ (ag['U'].T @ Hw)
        co = P16.bounded_vector(A, ya)
        ra = ya - A @ co
        r_parts.append(ra)
        all_r = np.concatenate(r_parts)
        if detail:
            pos = np.linalg.lstsq(ag['Xw'], (tw - H[m] @ co) / ag['swa'], rcond=None)[0]
            pred_all = jd.X @ pos + H @ co
            chi_s = {s.name: float(rs @ rs) for s, rs in zip(jd.streams, r_parts[:-1])}
            return all_r, chi_s, float(ra @ ra), c_dict, co, pos, pred_all
        return all_r

    lo = np.array([jd.tmin, math.log(10.0), -1.0], dtype=float)
    hi = np.array([jd.tmax, math.log(600.0), 1.0], dtype=float)
    peaks = _distinct_peak_times(jd, max_peaks=3, min_sep_d=20.0)
    grid = []
    for width in (15.0, 30.0, 60.0, 120.0, 240.0, 480.0):
        centers = np.unique(np.r_[np.linspace(jd.tmin, jd.tmax, max(9, min(35, int((jd.tmax - jd.tmin) / max(30.0, width)) + 1))), peaks])
        for t0 in centers:
            for lag in (-1.0, 0.0, 1.0):
                p = np.array([t0, math.log(width), lag], dtype=float)
                rr = calc(p)
                grid.append((float(rr @ rr), p))
    grid.sort(key=lambda z: z[0])
    seeds = []
    best = grid[0]
    for _, p in grid:
        if any(abs(p[0] - z[0]) < max(12.0, math.exp(p[1]) * 0.4) and abs(p[1] - z[1]) < 0.5 and abs(p[2] - z[2]) < 0.9 for z in seeds):
            continue
        seeds.append(p)
        res = least_squares(calc, np.clip(p, lo + 1e-7, hi - 1e-7), bounds=(lo, hi), x_scale=[60.0, 1.0, 1.0], max_nfev=160, ftol=1e-6, xtol=1e-6, gtol=1e-6)
        v = float(res.fun @ res.fun)
        if v < best[0]:
            best = (v, res.x.copy())
        if len(seeds) >= 4:
            break
    _, chi_s, chi_a, c_dict, co, pos, pred_all = calc(best[1], detail=True)
    k = 10 + 3 * jd.n_streams
    chi_tot = float(sum(chi_s.values()) + chi_a)
    n_eff = sum(len(s.t) for s in jd.streams) + len(ag['swa'])
    return dict(
        model='smooth_bump_dip_tied',
        chi2=chi_tot, chi2_streams=chi_s,
        chi2_ground=float(sum(chi_s[s.name] for s in jd.streams if s.is_ground)),
        chi2_G=float(chi_s[jd.gaia_stream.name]), chi2_AL=chi_a,
        k=k, bic=chi_tot + k * math.log(max(n_eff, 1)),
        t0=float(best[1][0]), width=float(math.exp(best[1][1])), lag=float(best[1][2]),
        east=float(co[0]), north=float(co[1]),
        **{f'pos{i}': float(v) for i, v in enumerate(pos)},
    ), pred_all


def fit_spline_null(jd):
    """Best-BIC cubic B-spline baseline independently per photometric stream + 5-param astrometry."""
    N = jd.n_obs
    lnN = math.log(max(N, 1))
    chi_s = {}
    k_tot = 5
    for s in jd.streams:
        t = s.t - s.t.min()
        tmax = float(t.max())
        r0 = s.xf - (1.0 / s.sf) * max(0.0, float(((1.0 / s.sf) @ s.xf) / np.sum(1.0 / s.sf ** 2)))
        best = (float(r0 @ r0) + lnN, 1, float(r0 @ r0))
        if tmax >= 200.0:
            for sp in (100.0, 200.0, 400.0):
                if tmax <= sp:
                    continue
                knots = np.r_[[0.0] * 4, np.arange(sp, tmax, sp), [tmax] * 4]
                M = BSpline.design_matrix(t, knots, 3).toarray() / s.sf[:, None]
                co, _, rank, _ = np.linalg.lstsq(M, s.xf, rcond=None)
                rr = s.xf - M @ co
                c = float(rr @ rr)
                bic = c + rank * lnN
                if bic < best[0]:
                    best = (bic, int(rank), c)
        k_tot += best[1]
        chi_s[s.name] = best[2]
    ra = jd.pro(jd.wa / jd.swa)
    ca = float(ra @ ra)
    chi_tot = float(sum(chi_s.values()) + ca)
    return dict(
        model='spline_null',
        chi2=chi_tot, chi2_streams=chi_s,
        chi2_ground=float(sum(chi_s[s.name] for s in jd.streams if s.is_ground)),
        chi2_G=float(chi_s[jd.gaia_stream.name]), chi2_AL=ca,
        k=int(k_tot), bic=float(chi_tot + k_tot * lnN),
    )


def fit_double_point_proxy(jd, point_info, point_res):
    """Superposition of two rectilinear Paczynski point lenses across ALL streams + 2-component AL."""
    r_streams, _ = point_res
    # Seed second component at largest remaining positive residual across ground streams
    best_z, t2_0 = -np.inf, float(jd.tmin + 0.5 * (jd.tmax - jd.tmin))
    for s in jd.streams:
        if not s.is_ground:
            continue
        rs = r_streams[s.name]
        ix = int(np.argmax(rs))
        if float(rs[ix]) > best_z:
            best_z = float(rs[ix])
            t2_0 = float(s.t[ix])
    ya = jd.pro(jd.wa / jd.swa)
    lo = np.array([jd.tmin, math.log(TE_MIN), math.log(U0_MIN), jd.tmin, math.log(TE_MIN), math.log(U0_MIN)], dtype=float)
    hi = np.array([jd.tmax, math.log(TE_MAX), math.log(U0_MAX), jd.tmax, math.log(TE_MAX), math.log(U0_MAX)], dtype=float)

    def calc(par, detail=False):
        t1, lt1, lu1, t2, lt2, lu2 = par
        te1, b1 = math.exp(lt1), math.exp(lu1)
        te2, b2 = math.exp(lt2), math.exp(lu2)
        r_parts = []
        chi_s = {}
        for s in jd.streams:
            m1, _ = lens.point(np.hypot((s.t - t1) / te1, b1))
            m2, _ = lens.point(np.hypot((s.t - t2) / te2, b2))
            M = np.column_stack([np.ones(len(s.t)), m1 - 1.0, m2 - 1.0]) / s.sf[:, None]
            scale = max(float(np.linalg.norm(s.xf)), 1.0)
            co = nnls(M, s.xf / scale, maxiter=80)[0] * scale
            rs = s.xf - M @ co
            r_parts.append(rs)
            if detail:
                chi_s[s.name] = float(rs @ rs)
        qa1 = (jd.ta - t1) / te1
        qa2 = (jd.ta - t2) / te2
        _, sc1 = lens.point(np.hypot(qa1, b1))
        _, sc2 = lens.point(np.hypot(qa2, b2))
        A = np.column_stack([
            jd.pro(sc1 * (qa1 * jd.sin_a + b1 * jd.cos_a) / jd.swa),
            jd.pro(sc1 * (qa1 * jd.cos_a - b1 * jd.sin_a) / jd.swa),
            jd.pro(sc2 * (qa2 * jd.sin_a + b2 * jd.cos_a) / jd.swa),
            jd.pro(sc2 * (qa2 * jd.cos_a - b2 * jd.sin_a) / jd.swa),
        ])
        co = np.linalg.lstsq(A, ya, rcond=1e-10)[0]
        for j in (0, 2):
            nm = math.hypot(co[j], co[j + 1])
            if nm > MAX_AL:
                co[j] *= MAX_AL / nm
                co[j + 1] *= MAX_AL / nm
        ra = ya - A @ co
        r_parts.append(ra)
        all_r = np.concatenate(r_parts)
        if detail:
            return all_r, chi_s, float(ra @ ra)
        return all_r

    init = np.array([
        point_info['t0'], math.log(max(point_info['tE'], TE_MIN)), math.log(max(abs(point_info['u0']), U0_MIN)),
        t2_0, math.log(30.0), math.log(0.5),
    ], dtype=float)
    init = np.clip(init, lo + 1e-7, hi - 1e-7)
    res = least_squares(calc, init, bounds=(lo, hi), x_scale=[100.0, 1.0, 1.0, 100.0, 1.0, 1.0], max_nfev=120, ftol=1e-5, xtol=1e-5, gtol=1e-5)
    _, chi_s, chi_a = calc(res.x, detail=True)
    k = 15 + 3 * jd.n_streams
    chi_tot = float(sum(chi_s.values()) + chi_a)
    return dict(
        model='double_point_proxy',
        chi2=chi_tot, chi2_streams=chi_s,
        chi2_ground=float(sum(chi_s[s.name] for s in jd.streams if s.is_ground)),
        chi2_G=float(chi_s[jd.gaia_stream.name]), chi2_AL=chi_a,
        k=k, bic=chi_tot + k * math.log(max(jd.n_obs, 1)),
        success=bool(res.success),
    )


def fit_point_plus_orbit(jd, point_info):
    """Point lens + elliptical astrometric orbital wobble in Gaia AL."""
    sgn = float(np.sign(point_info['u0']) or 1.0)
    ya = jd.pro(jd.wa / jd.swa)
    par5 = np.array([
        point_info['t0'], math.log(max(point_info['tE'], TE_MIN)),
        math.log(max(abs(point_info['u0']), U0_MIN)),
        point_info['phi'], point_info['piE'],
    ], dtype=float)
    chi_s = {}
    for s in jd.streams:
        _, _, u = F.track(s.t, s.p_e, s.p_n, par5, sgn)
        m, _ = lens.point(u)
        rs, _, _ = solve_fs_fb_bounded(m, s.xf, s.sf)
        chi_s[s.name] = float(rs @ rs)
    fg_s = float(point_info['frac_G'])
    ue, un, ua = F.track(jd.ta, jd.ae, jd.an, par5, sgn)
    ma, sc = lens.point(ua)
    wt = fg_s * ma / (1.0 - fg_s + fg_s * ma)
    k_vec = jd.pro(sc * (ue * jd.sin_a + un * jd.cos_a) * wt / jd.swa)

    def eval_period(P):
        om = 2.0 * math.pi * jd.ta / P
        sw_, cw_ = np.sin(om), np.cos(om)
        A = np.column_stack([
            k_vec,
            jd.pro(sw_ * jd.sin_a / jd.swa),
            jd.pro(cw_ * jd.sin_a / jd.swa),
            jd.pro(sw_ * jd.cos_a / jd.swa),
            jd.pro(cw_ * jd.cos_a / jd.swa),
        ])
        co = np.linalg.lstsq(A, ya, rcond=1e-10)[0]
        if co[0] < 0.0 or co[0] > THMAX:
            th = float(np.clip(co[0], 0.0, THMAX))
            oc = np.linalg.lstsq(A[:, 1:], ya - th * k_vec, rcond=1e-10)[0]
            co = np.r_[th, oc]
        ra = ya - A @ co
        return float(ra @ ra), float(co[0]), co[1:]

    best_P = ORBIT_PERIODS[0]
    best_ca, best_th, best_oc = eval_period(best_P)
    for P in ORBIT_PERIODS[1:]:
        ca, th, oc = eval_period(P)
        if ca < best_ca:
            best_ca, best_th, best_oc, best_P = ca, th, oc, P
    opt = minimize_scalar(
        lambda lp: eval_period(math.exp(lp))[0],
        bounds=(math.log(max(30.0, best_P * 0.65)), math.log(min(4000.0, best_P * 1.5))),
        method='bounded',
    )
    if opt.fun < best_ca:
        best_P = math.exp(float(opt.x))
        best_ca, best_th, best_oc = eval_period(best_P)

    k = 16 + 2 * jd.n_streams
    chi_tot = float(sum(chi_s.values()) + best_ca)
    return dict(
        model='point_plus_orbit',
        chi2=chi_tot, chi2_streams=chi_s,
        chi2_ground=float(sum(chi_s[s.name] for s in jd.streams if s.is_ground)),
        chi2_G=float(chi_s[jd.gaia_stream.name]), chi2_AL=best_ca,
        k=k, bic=chi_tot + k * math.log(max(jd.n_obs, 1)),
        period_d=float(best_P), thetaE=float(best_th),
    )
