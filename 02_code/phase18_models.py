"""Phase 18 joint OGLE-IV I + Gaia DR4 G + Gaia DR4 AL physical and competitor models.

Key design invariants:
  - Single shared physical trajectory (t0, tE, u0, phi, piE) and Einstein radius
    thetaE across OGLE I, Gaia G, and Gaia AL, with independent chromatic source
    fractions f_s,I and f_s,G (Gaia AL uses f_s,G for blended centroid weight).
  - Equal parameter bounds for Ellis and point-lens models:
    tE in [5, 3000] d, |u0| in [0.02, 3.0], piE in [0, 3.0], thetaE in [0, 100] mas,
    f_s,I, f_s,G in [0.05, 1.0].
  - Strict zero-leakage API for conditional Gaia AL cross-validation: whenever
    `train_al_mask` is passed, `train_al_override` (length mask.sum()) is the ONLY
    AL array accessed during grid search, initialization, optimization, linear
    astrometric projection, and thetaE estimation.
  - Exact BIC parameter counts `N_obs = N_I + N_G + N_AL` documented per model.
"""
from dataclasses import dataclass
import math
import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from scipy.optimize import least_squares, nnls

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
GRID_DURS = (7.0, 15.0, 30.0, 60.0, 110.0, 200.0, 350.0, 700.0, 1500.0)
GRID_IMPS = (0.08, 0.25, 0.6, 1.1, 1.8)
ORBIT_PERIODS = (40.0, 60.0, 90.0, 130.0, 190.0, 270.0, 380.0, 540.0, 760.0, 1080.0, 1520.0, 2150.0, 3000.0)
TREND_DEG = 2
EPS = 1e-9


@dataclass
class JointData:
    source_id: str
    event: str
    # OGLE I-band
    ti: np.ndarray
    fi: np.ndarray
    sfi: np.ndarray
    ie: np.ndarray
    in_: np.ndarray
    ogle_nights: np.ndarray
    # Gaia G-band (AGIS clean matched transits)
    tg: np.ndarray
    fg: np.ndarray
    sfg: np.ndarray
    ge: np.ndarray
    gn: np.ndarray
    # Gaia AL (AGIS clean matched transits)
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
    # Precomputed normalized vectors & bounds
    xfi: np.ndarray
    xfg: np.ndarray
    tmin: float
    tmax: float
    # Subsampled OGLE indices solely for fast grid ranking (never for optimization!)
    grid_idx_i: np.ndarray
    # Optional catalog hint unused in unbiased grid; kept None by default
    cat_t0: float = np.nan
    cat_tau: float = np.nan
    cat_u0: float = np.nan
    # Optional CCD table for smooth tied competitor projection
    ccd_df: object = None
    # Precomputed trend basis
    trend_i: np.ndarray = None
    trend_g: np.ndarray = None

    @property
    def n_obs(self):
        return int(len(self.ti) + len(self.tg) + len(self.ta))

    def pro(self, y):
        return y - self.U @ (self.U.T @ y)


def _trend_basis(t, deg=TREND_DEG):
    t_mid = float(np.mean(t))
    half = max(0.5 * float(np.max(t) - np.min(t)), 1.0)
    tn = (np.asarray(t, dtype=float) - t_mid) / half
    return np.vander(tn, deg + 1, increasing=True)[:, 1:]


def _select_grid_indices(ti, fi, sfi, max_n=240):
    n = len(ti)
    if n <= max_n:
        return np.arange(n, dtype=int)
    uni = np.linspace(0, n - 1, int(max_n * 0.7), dtype=int)
    z = (fi - np.median(fi)) / np.maximum(sfi, 1e-12)
    top_pos = np.argsort(z)[-int(max_n * 0.2):]
    top_neg = np.argsort(z)[:int(max_n * 0.1)]
    return np.unique(np.concatenate([uni, top_pos, top_neg]))


def build_joint_data(source_id, event, ogle_df, gaia_p, gaia_a, ccd_df=None,
                     floor_f_gaia=F.FLOOR_F, floor_a_gaia=F.FLOOR_A,
                     cat_t0=np.nan, cat_tau=np.nan, cat_u0=np.nan,
                     visit_weighted_al=False):
    """Build a JointData bundle from cleaned OGLE-IV + AGIS Gaia DR4 tables."""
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

    ti = od.t.to_numpy(dtype=float)
    fi = od.flux.to_numpy(dtype=float)
    sfi = od.flux_err.to_numpy(dtype=float)
    ie = od.p_e.to_numpy(dtype=float)
    in_ = od.p_n.to_numpy(dtype=float)
    nights = np.floor(od.hjd.to_numpy(dtype=float) - 0.5).astype(int)

    tg = gp.g_obs_time.to_numpy(dtype=float)
    fg = gp.g_flux.to_numpy(dtype=float)
    sfg = np.hypot(gp.g_flux_error.to_numpy(dtype=float), floor_f_gaia * fg)
    ge = gp.p_e.to_numpy(dtype=float)
    gn = gp.p_n.to_numpy(dtype=float)

    ta = ga.t.to_numpy(dtype=float)
    wa = ga.w.to_numpy(dtype=float)
    swa = np.hypot(ga.sigma.to_numpy(dtype=float), floor_a_gaia)
    visit = P8.visits(ga)
    if visit_weighted_al:
        swa = swa * P16.visit_weights(visit)
    ae = ga.p_e.to_numpy(dtype=float)
    an = ga.p_n.to_numpy(dtype=float)
    sin_a = ga.sin.to_numpy(dtype=float)
    cos_a = ga.cos.to_numpy(dtype=float)
    psi = np.arctan2(sin_a, cos_a)
    Xw = X / swa[:, None]
    U = np.linalg.svd(Xw, full_matrices=False)[0]

    for arr in (ti, fi, sfi, ie, in_, tg, fg, sfg, ge, gn, ta, wa, swa, ae, an, sin_a, cos_a):
        if not np.isfinite(arr).all():
            raise ValueError('nonfinite input array in JointData')
    if np.any(sfi <= 0) or np.any(sfg <= 0) or np.any(swa <= 0):
        raise ValueError('nonpositive uncertainty in JointData')

    tmin = float(min(ti.min(), tg.min()))
    tmax = float(max(ti.max(), tg.max()))
    return JointData(
        source_id=str(source_id), event=str(event),
        ti=ti, fi=fi, sfi=sfi, ie=ie, in_=in_, ogle_nights=nights,
        tg=tg, fg=fg, sfg=sfg, ge=ge, gn=gn,
        ta=ta, wa=wa, swa=swa, ae=ae, an=an, sin_a=sin_a, cos_a=cos_a, psi=psi,
        X=X, Xw=Xw, U=U, visit=visit, transit_id=ga.transit_id.astype(str).to_numpy(),
        xfi=fi / sfi, xfg=fg / sfg, tmin=tmin, tmax=tmax,
        grid_idx_i=_select_grid_indices(ti, fi, sfi),
        cat_t0=float(cat_t0) if np.isfinite(cat_t0) else np.nan,
        cat_tau=float(cat_tau) if np.isfinite(cat_tau) else np.nan,
        cat_u0=float(abs(cat_u0)) if np.isfinite(cat_u0) else np.nan,
        ccd_df=ccd_df,
        trend_i=_trend_basis(ti, TREND_DEG),
        trend_g=_trend_basis(tg, TREND_DEG),
    )


def subset_al_geometry(jd, mask):
    """Return AL geometry restricted strictly to training mask (never touches held-out wa)."""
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


def _eval_phot_baseline(bm, xf, sf, trend_basis=None):
    """Profile baseline flux (+ optional polynomial trend) in linear flux space."""
    if trend_basis is None:
        m = bm / sf
        denom = max(float(m @ m), 1e-20)
        f0 = max(0.0, float((m @ xf) / denom))
        r = xf - f0 * m
        return r, np.array([f0], dtype=float)
    M = np.column_stack([bm, trend_basis]) / sf[:, None]
    co = np.linalg.lstsq(M, xf, rcond=None)[0]
    if co[0] < 0.0:
        co = np.r_[0.0, np.linalg.lstsq(M[:, 1:], xf, rcond=None)[0]]
    return xf - M @ co, co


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
    gi = 1.0 / jd.sfi
    f0i = max(0.0, float((gi @ jd.xfi) / (gi @ gi)))
    ri = jd.xfi - f0i * gi
    gg = 1.0 / jd.sfg
    f0g = max(0.0, float((gg @ jd.xfg) / (gg @ gg)))
    rg = jd.xfg - f0g * gg
    ra = jd.pro(jd.wa / jd.swa)
    ci, cg, ca = float(ri @ ri), float(rg @ rg), float(ra @ ra)
    k = 7
    return dict(
        chi2_I=ci, chi2_G=cg, chi2_AL=ca, chi2=ci + cg + ca,
        k=k, bic=ci + cg + ca + k * math.log(jd.n_obs),
        base_I=f0i, base_G=f0g,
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
    """Return predicted (mag_I, mag_G, shift_AL, u_I, u_G, u_AL) for a fitted physical model."""
    fn = F.MODELS[model_name]
    sgn = float(np.sign(info['u0']) or 1.0)
    par5 = np.array([info['t0'], math.log(info['tE']), math.log(abs(info['u0'])), info['phi'], info['piE']], dtype=float)
    _, _, ui = F.track(jd.ti, jd.ie, jd.in_, par5, sgn)
    mi, _ = fn(ui)
    fi_s = float(info['frac_I'])
    bm_i = 1.0 + fi_s * (mi - 1.0)
    _, _, ug = F.track(jd.tg, jd.ge, jd.gn, par5, sgn)
    mg, _ = fn(ug)
    fg_s = float(info['frac_G'])
    bm_g = 1.0 + fg_s * (mg - 1.0)
    ue, un, ua = F.track(jd.ta, jd.ae, jd.an, par5, sgn)
    ma, sc = fn(ua)
    fa_s = float(info.get('frac_AL', fg_s))
    wt = fa_s * ma / (1.0 - fa_s + fa_s * ma)
    shift_al = float(info['thetaE']) * sc * (ue * jd.sin_a + un * jd.cos_a) * wt
    return bm_i, bm_g, shift_al, ui, ug, ua


def fit_physical(jd, model_name, train_al_mask=None, train_al_override=None,
                 trend_deg=0, free_al_frac=False, scan_k=None,
                 warm_starts=None, max_nfev=150, n_grid_seeds=3, al_only_seeds=False,
                 include_data_peaks=True, return_residuals=False):
    """Fit joint OGLE I + Gaia G + Gaia AL physical lensing model.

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
    tb_i = jd.trend_i if trend_deg == 2 else None
    tb_g = jd.trend_g if trend_deg == 2 else None

    lo = np.array([jd.tmin, math.log(TE_MIN), math.log(U0_MIN), -8.0 * math.pi, 0.0, FRAC_MIN, FRAC_MIN], dtype=float)
    hi = np.array([jd.tmax, math.log(TE_MAX), math.log(U0_MAX), 8.0 * math.pi, PIE_MAX, FRAC_MAX, FRAC_MAX], dtype=float)
    xscale = [100.0, 1.0, 1.0, 1.0, 0.3, 0.3, 0.3]
    if free_al_frac:
        lo = np.r_[lo, FRAC_MIN]
        hi = np.r_[hi, FRAC_MAX]
        xscale.append(0.3)

    def calc(par, sgn, detail=False):
        par5 = par[:5]
        fi_s, fg_s = float(par[5]), float(par[6])
        fa_s = float(par[7]) if free_al_frac else fg_s
        _, _, ui = F.track(jd.ti, jd.ie, jd.in_, par5, sgn)
        mi, _ = fn(ui)
        bm_i = 1.0 + fi_s * (mi - 1.0)
        ri, co_i = _eval_phot_baseline(bm_i, jd.xfi, jd.sfi, tb_i)
        _, _, ug = F.track(jd.tg, jd.ge, jd.gn, par5, sgn)
        mg, _ = fn(ug)
        bm_g = 1.0 + fg_s * (mg - 1.0)
        rg, co_g = _eval_phot_baseline(bm_g, jd.xfg, jd.sfg, tb_g)
        ue, un, ua = F.track(ag['ta'], ag['ae'], ag['an'], par5, sgn)
        ma, sc = fn(ua)
        wt = fa_s * ma / (1.0 - fa_s + fa_s * ma)
        k_vec = ag['pro'](sc * (ue * ag['sin_a'] + un * ag['cos_a']) * wt / ag['swa'])
        ra, th, hco = _eval_al_linear(k_vec, ya, ag['swa'], ag['pro'], ag['psi'], scan_k=scan_k, thmax=THMAX)
        if detail:
            shift_tr = th * sc * (ue * ag['sin_a'] + un * ag['cos_a']) * wt
            if scan_k is not None:
                shift_tr = shift_tr + hco[0] * np.sin(scan_k * ag['psi']) + hco[1] * np.cos(scan_k * ag['psi'])
            pos = np.linalg.lstsq(ag['Xw'], (tw - shift_tr) / ag['swa'], rcond=None)[0]
            return np.r_[ri, rg, ra], ri, rg, ra, co_i, co_g, th, hco, pos
        return np.r_[ri, rg, ra]

    # Build deterministic rectilinear grid seeds (subsampled OGLE I + full Gaia G + train AL)
    gi = jd.grid_idx_i
    ti_g, xfi_g, sfi_g = jd.ti[gi], jd.xfi[gi], jd.sfi[gi]
    grid_rows = []
    for te in GRID_DURS:
        n_t = max(8, int(np.ceil((jd.tmax - jd.tmin) / max(14.0, te / 2.2))) + 1)
        centers = np.linspace(jd.tmin, jd.tmax, min(n_t, 80))
        if include_data_peaks:
            # Data-driven peak center (model-agnostic!) captures sharp short-tE peaks
            z_i = (jd.fi - np.median(jd.fi)) / np.maximum(jd.sfi, 1e-12)
            pk_t = float(jd.ti[int(np.argmax(z_i))])
            centers = np.unique(np.r_[centers, pk_t])
        for t in centers:
            for b in GRID_IMPS:
                grid_rows.append((t, math.log(te), math.log(b)))
    grid = np.asarray(grid_rows, dtype=float)
    t0g, ltg, lug = grid.T
    teg = np.exp(ltg)
    bg = np.exp(lug)

    qig = (ti_g[None, :] - t0g[:, None]) / teg[:, None]
    qgg = (jd.tg[None, :] - t0g[:, None]) / teg[:, None]
    qag = (ag['ta'][None, :] - t0g[:, None]) / teg[:, None]
    mi_g, _ = fn(np.hypot(qig, bg[:, None]))
    mg_g, _ = fn(np.hypot(qgg, bg[:, None]))
    ma_g, sc_g = fn(np.hypot(qag, bg[:, None]))

    ent = []
    frac_pairs = ((1.0, 1.0), (0.5, 0.5)) if not al_only_seeds else ((0.7, 0.7),)
    for fr_i, fr_g in frac_pairs:
        if al_only_seeds:
            gi_sc = np.zeros(len(grid))
            gg_sc = np.zeros(len(grid))
        else:
            Ai = (1.0 + fr_i * (mi_g - 1.0)) / sfi_g
            Ai /= np.maximum(np.linalg.norm(Ai, axis=1)[:, None], 1e-20)
            gi_sc = float(xfi_g @ xfi_g) - (Ai @ xfi_g) ** 2
            Ag = (1.0 + fr_g * (mg_g - 1.0)) / jd.sfg
            Ag /= np.maximum(np.linalg.norm(Ag, axis=1)[:, None], 1e-20)
            gg_sc = float(jd.xfg @ jd.xfg) - (Ag @ jd.xfg) ** 2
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
            tot = gi_sc + gg_sc + al_sc
            ang = np.arctan2(b2, b1)
            for ix in np.argsort(tot)[:25]:
                ent.append((float(tot[ix]), int(ix), sgn, float(ang[ix]), fr_i, fr_g))
    ent.sort()

    starts = []
    if warm_starts:
        for ws in warm_starts:
            if ws is None or not np.isfinite(ws.get('t0', np.nan)):
                continue
            sg = float(np.sign(ws['u0']) or 1.0)
            pies = (float(ws['piE']), 0.05, 0.8) if trend_deg > 0 else (float(ws['piE']),)
            for pie in pies:
                vec = [
                    float(ws['t0']), math.log(max(float(ws['tE']), TE_MIN)),
                    math.log(max(abs(float(ws['u0'])), U0_MIN)),
                    float(ws['phi']), float(np.clip(pie, 0.0, PIE_MAX)),
                    float(np.clip(ws.get('frac_I', 0.8), FRAC_MIN, FRAC_MAX)),
                    float(np.clip(ws.get('frac_G', 0.8), FRAC_MIN, FRAC_MAX)),
                ]
                if free_al_frac:
                    vec.append(float(np.clip(ws.get('frac_AL', ws.get('frac_G', 0.8)), FRAC_MIN, FRAC_MAX)))
                starts.append((sg, np.asarray(vec, dtype=float)))

    # Optional identical catalog peak seed for BOTH point and ellis
    if include_data_peaks and np.isfinite(jd.cat_t0) and np.isfinite(jd.cat_tau) and np.isfinite(jd.cat_u0):
        t0c = float(np.clip(jd.cat_t0, jd.tmin, jd.tmax))
        tec = float(np.clip(jd.cat_tau, TE_MIN, TE_MAX))
        u0c = float(np.clip(abs(jd.cat_u0), U0_MIN, U0_MAX))
        for sg in (-1.0, 1.0):
            vec = [t0c, math.log(tec), math.log(u0c), 0.0, 0.05, 0.8, 0.8]
            if free_al_frac:
                vec.append(0.8)
            starts.append((sg, np.asarray(vec, dtype=float)))

    chosen = []
    for _, ix, sgn, ang, fr_i, fr_g in ent:
        tt, ltt, luu = grid[ix]
        if any(
            abs(tt - z[0]) < max(10.0, 0.2 * math.exp(ltt))
            and abs(ltt - z[1]) < 0.4
            and sgn == sy
            for sy, z in chosen
        ):
            continue
        chosen.append((sgn, (tt, ltt, luu)))
        vec = [tt, ltt, luu, ang, 0.05 if not al_only_seeds else 0.5, fr_i, fr_g]
        if free_al_frac:
            vec.append(fr_g)
        starts.append((sgn, np.asarray(vec, dtype=float)))
        if len(chosen) >= n_grid_seeds:
            break
    if chosen:
        sg0, (tt0, ltt0, luu0) = chosen[0]
        ang0 = starts[-len(chosen)][1][3]
        vec = [tt0, ltt0, luu0, ang0, 0.05, 0.8, 0.8]
        if free_al_frac:
            vec.append(0.8)
        starts.append((-sg0, np.asarray(vec, dtype=float)))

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
    _, ri, rg, ra, co_i, co_g, th, hco, pos = calc(x, sgn, detail=True)
    if not (np.isfinite(chi) and np.isfinite(th) and np.isfinite(pos).all()):
        raise ValueError(f'nonfinite {model_name} fit')
    k_extra = (2 * trend_deg) + int(free_al_frac) + (2 if scan_k is not None else 0)
    k = 15 + k_extra
    n_eff = len(jd.ti) + len(jd.tg) + len(ag['ta'])
    ci, cg, ca = float(ri @ ri), float(rg @ rg), float(ra @ ra)
    info = dict(
        model=model_name,
        chi2=float(ci + cg + ca),
        chi2_I=ci, chi2_G=cg, chi2_AL=ca,
        k=int(k),
        bic=float(ci + cg + ca + k * math.log(max(n_eff, 1))),
        t0=float(x[0]), tE=float(math.exp(x[1])), u0=float(sgn * math.exp(x[2])),
        phi=float(x[3]), piE=float(x[4]),
        frac_I=float(x[5]), frac_G=float(x[6]),
        frac_AL=float(x[7]) if free_al_frac else float(x[6]),
        thetaE=float(th),
        base_I=float(co_i[0]), base_G=float(co_g[0]),
        scan_sin=float(hco[0]), scan_cos=float(hco[1]),
        n_starts=int(len(starts)), n_converged=int(n_conv), success=bool(ok),
        **{f'pos{i}': float(v) for i, v in enumerate(pos)},
    )
    if trend_deg > 0:
        for d_i in range(trend_deg):
            info[f'trend_I_{d_i + 1}'] = float(co_i[d_i + 1])
            info[f'trend_G_{d_i + 1}'] = float(co_g[d_i + 1])
    info.update(classify_bound(info, jd.tmin, jd.tmax))
    if return_residuals:
        return info, pos, (ri, rg, ra)
    return info, pos


def predict_al_heldout(jd, info, pos, model_name, test_mask, scan_k=None):
    """Evaluate fitted physical model shift + 5-param astrometry on held-out AL."""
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
    """Exact AGIS CCD projection operator when ccd_df is attached, else transit-level."""
    if jd.ccd_df is None or len(jd.ccd_df) == 0:
        t = jd.ta
        s = jd.sin_a
        c = jd.cos_a
        def proj(t0, w):
            z = np.exp(-0.5 * ((t - t0) / w) ** 2)
            return np.column_stack([s * z, c * z])
        return proj
    cd = jd.ccd_df[jd.ccd_df.agis & jd.ccd_df.transit_id.astype(str).isin(jd.transit_id)].copy()
    tmap = {v: i for i, v in enumerate(jd.transit_id)}
    idx = cd.transit_id.astype(str).map(tmap).to_numpy(int)
    wt = 1.0 / cd.sigma.to_numpy(float) ** 2
    den = np.bincount(idx, weights=wt, minlength=len(jd.ta))
    if np.any(den <= 0):
        raise ValueError('missing AGIS CCDs for transit projection')
    t = cd.t.to_numpy(float)
    ws = wt * cd.sin.to_numpy(float)
    wc = wt * cd.cos.to_numpy(float)
    def proj(t0, w):
        z = np.exp(-0.5 * ((t - t0) / w) ** 2)
        return np.column_stack([
            np.bincount(idx, weights=ws * z, minlength=len(den)) / den,
            np.bincount(idx, weights=wc * z, minlength=len(den)) / den,
        ])
    return proj


def fit_smooth_bump_dip_tied(jd, train_al_mask=None, train_al_override=None, projection=None):
    """Empirical non-lensing symmetric Gaussian bump + flanking dips in I & G + 2D smooth AL shift.

    `k = 16`: t0, width, lag, (base, bump, dip)_I, (base, bump, dip)_G, east, north, pos(5).
    Zero held-out AL leakage when `train_al_mask` is passed.
    """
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
    scale_i = max(float(np.linalg.norm(jd.xfi)), 1.0)
    scale_g = max(float(np.linalg.norm(jd.xfg)), 1.0)

    def band_res(t, sf, xf, scale, t0, w):
        k0 = np.exp(-0.5 * ((t - t0) / w) ** 2)
        km = np.exp(-0.5 * ((t - (t0 - 2.0 * w)) / w) ** 2)
        kp = np.exp(-0.5 * ((t - (t0 + 2.0 * w)) / w) ** 2)
        M = np.column_stack([np.ones(len(t)), k0, 1.0 - 0.5 * (km + kp)]) / sf[:, None]
        co = nnls(M, xf / scale, maxiter=100)[0] * scale
        return xf - M @ co, co

    def calc(p, detail=False):
        t0, lw, lag = p
        w = math.exp(lw)
        ri, ci = band_res(jd.ti, jd.sfi, jd.xfi, scale_i, t0, w)
        rg, cg = band_res(jd.tg, jd.sfg, jd.xfg, scale_g, t0, w)
        H = proj(t0 + lag * w, w)
        Hw = H[m] / ag['swa'][:, None]
        A = Hw - ag['U'] @ (ag['U'].T @ Hw)
        co = P16.bounded_vector(A, ya)
        ra = ya - A @ co
        if detail:
            pos = np.linalg.lstsq(ag['Xw'], (tw - H[m] @ co) / ag['swa'], rcond=None)[0]
            pred_all = jd.X @ pos + H @ co
            return np.r_[ri, rg, ra], ri, rg, ra, ci, cg, co, pos, pred_all
        return np.r_[ri, rg, ra]

    lo = np.array([jd.tmin, math.log(10.0), -1.0], dtype=float)
    hi = np.array([jd.tmax, math.log(600.0), 1.0], dtype=float)
    # Use grid + OGLE peak center
    z_i = (jd.fi - np.median(jd.fi)) / np.maximum(jd.sfi, 1e-12)
    pk_t = float(jd.ti[int(np.argmax(z_i))])
    grid = []
    for width in (15.0, 30.0, 60.0, 120.0, 240.0, 480.0):
        centers = np.unique(np.r_[np.linspace(jd.tmin, jd.tmax, max(9, min(35, int((jd.tmax - jd.tmin) / max(30.0, width)) + 1))), pk_t])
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
    _, ri, rg, ra, ci, cg, co, pos, pred_all = calc(best[1], detail=True)
    k = 16
    chi_i, chi_g, chi_a = float(ri @ ri), float(rg @ rg), float(ra @ ra)
    n_eff = len(jd.ti) + len(jd.tg) + len(ag['swa'])
    return dict(
        model='smooth_bump_dip_tied',
        chi2=chi_i + chi_g + chi_a, chi2_I=chi_i, chi2_G=chi_g, chi2_AL=chi_a,
        k=k, bic=chi_i + chi_g + chi_a + k * math.log(max(n_eff, 1)),
        t0=float(best[1][0]), width=float(math.exp(best[1][1])), lag=float(best[1][2]),
        bump_I=float(ci[1]), dip_I=float(0.5 * ci[2]), bump_G=float(cg[1]), dip_G=float(0.5 * cg[2]),
        east=float(co[0]), north=float(co[1]),
        **{f'pos{i}': float(v) for i, v in enumerate(pos)},
    ), pred_all


def fit_spline_ig_null(jd):
    """Best-BIC cubic B-spline baseline separately in OGLE I & Gaia G + 5-param astrometry."""
    N = jd.n_obs
    lnN = math.log(N)
    def best_band(t_in, sf, xf):
        t = t_in - t_in.min()
        tmax = float(t.max())
        r0 = xf - (1.0 / sf) * max(0.0, float(((1.0 / sf) @ xf) / np.sum(1.0 / sf ** 2)))
        best = (float(r0 @ r0) + lnN, 'const', 1, float(r0 @ r0))
        for sp in (100.0, 200.0, 400.0):
            if tmax <= sp:
                continue
            knots = np.r_[[0.0] * 4, np.arange(sp, tmax, sp), [tmax] * 4]
            M = BSpline.design_matrix(t, knots, 3).toarray() / sf[:, None]
            co, _, rank, _ = np.linalg.lstsq(M, xf, rcond=None)
            rr = xf - M @ co
            c = float(rr @ rr)
            bic = c + rank * lnN
            if bic < best[0]:
                best = (bic, f'spline_{int(sp)}d', int(rank), c)
        return best

    bi, ni, ki, ci = best_band(jd.ti, jd.sfi, jd.xfi)
    bg, ng, kg, cg = best_band(jd.tg, jd.sfg, jd.xfg)
    ra = jd.pro(jd.wa / jd.swa)
    ca = float(ra @ ra)
    k = ki + kg + 5
    return dict(
        model='spline_IG_null',
        chi2=ci + cg + ca, chi2_I=ci, chi2_G=cg, chi2_AL=ca,
        k=int(k), bic=float(ci + cg + ca + k * lnN),
        best_I=ni, best_G=ng,
    )


def fit_double_point_proxy(jd, point_info, point_res):
    """Superposition of two rectilinear Paczynski point lenses in I, G, and AL.

    Catches binary-lens double peaks / caustics and repeating flares.
    k = 10 nonlinear (2*(t0,tE,u0,fI,fG)) + 2 baselines + 4 AL amps + 5 pos = 21.
    """
    ri0, rg0, _ = point_res
    # Second component seeded at largest remaining positive flux residual in OGLE I
    # (ri0 = (fi - model) / sfi).
    z_pos = ri0
    idx2 = int(np.argmax(z_pos))
    t2_0 = float(jd.ti[idx2])
    ya = jd.pro(jd.wa / jd.swa)
    lo = np.array([jd.tmin, math.log(TE_MIN), math.log(U0_MIN), FRAC_MIN, FRAC_MIN,
                   jd.tmin, math.log(TE_MIN), math.log(U0_MIN), FRAC_MIN, FRAC_MIN], dtype=float)
    hi = np.array([jd.tmax, math.log(TE_MAX), math.log(U0_MAX), FRAC_MAX, FRAC_MAX,
                   jd.tmax, math.log(TE_MAX), math.log(U0_MAX), FRAC_MAX, FRAC_MAX], dtype=float)

    def calc(par, detail=False):
        t1, lt1, lu1, fi1, fg1, t2, lt2, lu2, fi2, fg2 = par
        te1, b1 = math.exp(lt1), math.exp(lu1)
        te2, b2 = math.exp(lt2), math.exp(lu2)
        m1i, _ = lens.point(np.hypot((jd.ti - t1) / te1, b1))
        m2i, _ = lens.point(np.hypot((jd.ti - t2) / te2, b2))
        bmi = 1.0 + fi1 * (m1i - 1.0) + fi2 * (m2i - 1.0)
        ri, _ = _eval_phot_baseline(bmi, jd.xfi, jd.sfi)
        m1g, _ = lens.point(np.hypot((jd.tg - t1) / te1, b1))
        m2g, _ = lens.point(np.hypot((jd.tg - t2) / te2, b2))
        bmg = 1.0 + fg1 * (m1g - 1.0) + fg2 * (m2g - 1.0)
        rg, _ = _eval_phot_baseline(bmg, jd.xfg, jd.sfg)
        qa1 = (jd.ta - t1) / te1
        qa2 = (jd.ta - t2) / te2
        _, sc1 = lens.point(np.hypot(qa1, b1))
        _, sc2 = lens.point(np.hypot(qa2, b2))
        cols = [
            jd.pro(sc1 * (qa1 * jd.sin_a + b1 * jd.cos_a) / jd.swa),
            jd.pro(sc1 * (qa1 * jd.cos_a - b1 * jd.sin_a) / jd.swa),
            jd.pro(sc2 * (qa2 * jd.sin_a + b2 * jd.cos_a) / jd.swa),
            jd.pro(sc2 * (qa2 * jd.cos_a - b2 * jd.sin_a) / jd.swa),
        ]
        A = np.column_stack(cols)
        co = np.linalg.lstsq(A, ya, rcond=1e-10)[0]
        # Bound each component amplitude softly to MAX_AL
        for j in (0, 2):
            nm = math.hypot(co[j], co[j + 1])
            if nm > MAX_AL:
                co[j] *= MAX_AL / nm
                co[j + 1] *= MAX_AL / nm
        ra = ya - A @ co
        if detail:
            return np.r_[ri, rg, ra], ri, rg, ra, co
        return np.r_[ri, rg, ra]

    init = np.array([
        point_info['t0'], math.log(max(point_info['tE'], TE_MIN)), math.log(max(abs(point_info['u0']), U0_MIN)),
        point_info['frac_I'], point_info['frac_G'],
        t2_0, math.log(30.0), math.log(0.5), 0.5, 0.5,
    ], dtype=float)
    init = np.clip(init, lo + 1e-7, hi - 1e-7)
    res = least_squares(
        calc, init, bounds=(lo, hi),
        x_scale=[100.0, 1.0, 1.0, 0.3, 0.3, 100.0, 1.0, 1.0, 0.3, 0.3],
        max_nfev=120, ftol=1e-5, xtol=1e-5, gtol=1e-5,
    )
    _, ri, rg, ra, co = calc(res.x, detail=True)
    ci, cg, ca = float(ri @ ri), float(rg @ rg), float(ra @ ra)
    k = 21
    return dict(
        model='double_point_proxy',
        chi2=ci + cg + ca, chi2_I=ci, chi2_G=cg, chi2_AL=ca,
        k=k, bic=ci + cg + ca + k * math.log(jd.n_obs),
        t0_1=float(res.x[0]), tE_1=float(math.exp(res.x[1])),
        t0_2=float(res.x[5]), tE_2=float(math.exp(res.x[6])),
        success=bool(res.success),
    )


def fit_point_plus_orbit(jd, point_info):
    """Point lens + elliptical astrometric orbital wobble in Gaia AL.

    k = 15 (point) + 5 (period P + 4 linear orbital Fourier terms) = 20.
    """
    sgn = float(np.sign(point_info['u0']) or 1.0)
    ya = jd.pro(jd.wa / jd.swa)
    par5 = np.array([
        point_info['t0'], math.log(max(point_info['tE'], TE_MIN)),
        math.log(max(abs(point_info['u0']), U0_MIN)),
        point_info['phi'], point_info['piE'],
    ], dtype=float)
    fi_s = float(point_info['frac_I'])
    fg_s = float(point_info['frac_G'])
    _, _, ui = F.track(jd.ti, jd.ie, jd.in_, par5, sgn)
    mi, _ = lens.point(ui)
    ri, _ = _eval_phot_baseline(1.0 + fi_s * (mi - 1.0), jd.xfi, jd.sfi)
    _, _, ug = F.track(jd.tg, jd.ge, jd.gn, par5, sgn)
    mg, _ = lens.point(ug)
    rg, _ = _eval_phot_baseline(1.0 + fg_s * (mg - 1.0), jd.xfg, jd.sfg)
    ue, un, ua = F.track(jd.ta, jd.ae, jd.an, par5, sgn)
    ma, sc = lens.point(ua)
    wt = fg_s * ma / (1.0 - fg_s + fg_s * ma)
    k_vec = jd.pro(sc * (ue * jd.sin_a + un * jd.cos_a) * wt / jd.swa)
    ci, cg = float(ri @ ri), float(rg @ rg)

    def eval_period(P):
        om = 2.0 * math.pi * jd.ta / P
        sw_ = np.sin(om)
        cw_ = np.cos(om)
        cols = [
            k_vec,
            jd.pro(sw_ * jd.sin_a / jd.swa),
            jd.pro(cw_ * jd.sin_a / jd.swa),
            jd.pro(sw_ * jd.cos_a / jd.swa),
            jd.pro(cw_ * jd.cos_a / jd.swa),
        ]
        A = np.column_stack(cols)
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

    # Refine period locally around best grid period
    from scipy.optimize import minimize_scalar
    opt = minimize_scalar(
        lambda lp: eval_period(math.exp(lp))[0],
        bounds=(math.log(max(30.0, best_P * 0.65)), math.log(min(4000.0, best_P * 1.5))),
        method='bounded',
    )
    if opt.fun < best_ca:
        best_P = math.exp(float(opt.x))
        best_ca, best_th, best_oc = eval_period(best_P)

    k = 20
    return dict(
        model='point_plus_orbit',
        chi2=ci + cg + best_ca, chi2_I=ci, chi2_G=cg, chi2_AL=best_ca,
        k=k, bic=ci + cg + best_ca + k * math.log(jd.n_obs),
        period_d=float(best_P), thetaE=float(best_th),
        orb_amp_mas=float(np.linalg.norm(best_oc)),
    )
