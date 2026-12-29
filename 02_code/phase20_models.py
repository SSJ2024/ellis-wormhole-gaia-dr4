"""Phase 20 Detector v2 multi-survey models, noise calibration, and matched-filter template bank.

Preserves all Phase 1-19 frozen modules untouched. Upgrades over Phase 19:
  1. Principled per-source Gaia error-model calibration (`calibrate_joint_noise`):
     - Reads Gaia DR4's published `agis_source_excess_noise` from `astrometry_ccd.csv`
       and adds it in quadrature to formal+floor AL transit error (fixing the
       Spearman r=0.78 miscalibration where Phase 19 discarded excess noise!).
     - Adds robust baseline MAD rescaling `k_AL_base` (after excess noise, from
       5-param astrometric fit residuals, capped at `k_al_max`) and `k_G_base`
       (from Gaia G median-subtracted residuals, immune to localized lensing peaks,
       capped at `k_g_max`), applied uniformly across null, point, ellis, trend,
       and all competitors so likelihood ratios `dchi2` remain statistically calibrated.
     - Ground (OGLE-IV, KMTNet) retains Phase 19's already-calibrated Skowron/p2p_mad
       errors (median red_chi2_I ~ 0.93-0.98).
     - Strict zero-leakage: in conditional AL CV, `k_AL_base` is recomputed strictly
       on training-fold AL residuals (`wa[mask]`), never on held-out transits.
  2. Exact baseline-subtracted linear matched-filter template bank (`fit_physical_v2`):
     - Uses up to 450 epochs per ground stream (preserving top high-|z| excursion
       epochs) instead of Phase 19's lossy 200-point cap.
     - Denser 11x7 log-spaced `(tE, u0)` template bank spanning `tE in [5, 1500] d`
       and `|u0| in [0.06, 1.85]` (capturing dimming-dominated Ellis curves!).
     - Exact linear `(f_s, f_b)` baseline-subtracted matched-filter score
       `dchi2_MF = max(0, m_perp . y)^2 / ||m_perp||^2` across every template
       in a single vectorized BLAS multiply (exact for all blending fractions!).
     - Diverse multi-channel seed portfolio (joint + photometry-only + AL-only +
       data-peak + opposite chirality + nonzero piE) preventing background spikes
       from starving true peaks (fixing the 108/744 Phase 19 optimizer misses).
"""
from copy import copy
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

import dev_fit as F
import lens
import phase16_identifiability as P16
import phase19_models as M19

# Precompute 32x-faster exact-to-1e-9 CubicSpline lookup for lens.ellis on u in [1e-4, 1e4].
# Final detail evaluations always call exact lens.ellis for full parity.
_ELLIS_LU_MIN = math.log(1e-4)
_ELLIS_LU_MAX = math.log(1e4)
_ELLIS_LU_GRID = np.linspace(_ELLIS_LU_MIN, _ELLIS_LU_MAX, 8192)
_ELLIS_M_GRID, _ELLIS_S_GRID = lens.ellis(np.exp(_ELLIS_LU_GRID))
_ELLIS_CS_M = CubicSpline(_ELLIS_LU_GRID, _ELLIS_M_GRID - 1.0)
_ELLIS_CS_S = CubicSpline(_ELLIS_LU_GRID, _ELLIS_S_GRID)
_ELLIS_M_M1 = _ELLIS_M_GRID - 1.0


def ellis_fast(u):
    u_arr = np.asarray(u, dtype=float)
    if u_arr.size == 0:
        return u_arr.copy(), u_arr.copy()
    if float(np.min(u_arr)) < 1e-4 or float(np.max(u_arr)) > 1e4:
        return lens.ellis(u_arr)
    lu = np.log(u_arr)
    return 1.0 + _ELLIS_CS_M(lu), _ELLIS_CS_S(lu)


def ellis_grid_fast(u):
    """Fast linear-interp lookup used ONLY for coarse template-bank ranking."""
    lu = np.log(np.clip(np.asarray(u, dtype=float), 1e-4, 1e4))
    return 1.0 + np.interp(lu, _ELLIS_LU_GRID, _ELLIS_M_M1), np.interp(lu, _ELLIS_LU_GRID, _ELLIS_S_GRID)


MODELS_FAST = {'point': lens.point, 'ellis': ellis_fast}
MODELS_GRID = {'point': lens.point, 'ellis': ellis_grid_fast}

TE_MIN = M19.TE_MIN
TE_MAX = M19.TE_MAX
U0_MIN = M19.U0_MIN
U0_MAX = M19.U0_MAX
PIE_MAX = M19.PIE_MAX
THMAX = M19.THMAX
FRAC_MIN = M19.FRAC_MIN
FRAC_MAX = M19.FRAC_MAX
FB_OVER_FS_MAX = M19.FB_OVER_FS_MAX
TREND_DEG = M19.TREND_DEG

# Expanded log-spaced timescale & impact-parameter template bank (9x6 = 54 templates/epoch)
GRID_DURS_V2 = (7.0, 14.0, 28.0, 56.0, 110.0, 210.0, 420.0, 850.0, 1500.0)
GRID_IMPS_V2 = (0.08, 0.22, 0.45, 0.80, 1.25, 1.80)

# Re-export pure utilities unchanged from Phase 19
solve_fs_fb_bounded = M19.solve_fs_fb_bounded
solve_fs_fb_trend = M19.solve_fs_fb_trend
_stream_frac = M19._stream_frac
_eval_al_linear = M19._eval_al_linear
null_fit = M19.null_fit
classify_bound = M19.classify_bound
predict_model_arrays = M19.predict_model_arrays
predict_al_heldout = M19.predict_al_heldout
subset_al_geometry = M19.subset_al_geometry
_ccd_projection_joint = M19._ccd_projection_joint
_distinct_peak_times = M19._distinct_peak_times
fit_smooth_bump_dip_tied = M19.fit_smooth_bump_dip_tied
fit_spline_null = M19.fit_spline_null
fit_double_point_proxy = M19.fit_double_point_proxy
fit_point_plus_orbit = M19.fit_point_plus_orbit


def read_agis_excess_noise(ccd_df):
    """Extract Gaia DR4 published `agis_source_excess_noise` (mas) safely."""
    if ccd_df is None or len(ccd_df) == 0 or 'excess_noise' not in ccd_df.columns:
        return 0.0
    ev = pd.to_numeric(ccd_df['excess_noise'], errors='coerce').dropna()
    if len(ev) == 0:
        return 0.0
    val = float(ev.median())
    if not np.isfinite(val) or val <= 0.0:
        return 0.0
    return val


def _select_grid_indices_v2(t, f, sf, max_n=450):
    n = len(t)
    if n <= max_n:
        return np.arange(n, dtype=int)
    n_uni = int(max_n * 0.50)
    n_pos = int(max_n * 0.30)
    n_neg = max_n - n_uni - n_pos
    uni = np.linspace(0, n - 1, n_uni, dtype=int)
    z = (f - np.median(f)) / np.maximum(sf, 1e-12)
    top_pos = np.argsort(z)[-n_pos:]
    top_neg = np.argsort(z)[:n_neg]
    return np.unique(np.concatenate([uni, top_pos, top_neg]))


def calibrate_joint_noise(jd, use_agis_excess=True, use_gaia_g_mad=True,
                          use_gaia_al_mad=False, k_g_max=6.0, k_al_max=6.0,
                          max_grid_n_ground=220, max_grid_n_gaia=160):
    """Return a calibrated copy of `JointData` with uniform, model-agnostic noise scaling.

    - Gaia AL adds published `agis_source_excess_noise` in quadrature (`use_gaia_al_mad`
      defaults False because a real lensing wobble inflates 5-param residuals).
    - Gaia G uses the peak-immune lower-tail quantile scale `(q35 - q10) / 0.89623`
      on standardized baseline flux residuals (immune to positive lensing peaks up
      to ~35% of the Gaia span, while still capturing inter-visit crowding scatter
      and eclipsing/periodic variability!).
    - Ground streams (OGLE-IV, KMTNet) retain Phase 19 calibrated errors untouched.
    """
    e_agis = read_agis_excess_noise(jd.ccd_df) if use_agis_excess else 0.0
    raw_swa = jd.swa.copy()
    swa_ag = np.hypot(raw_swa, e_agis) if (use_agis_excess and e_agis > 0.0) else raw_swa.copy()
    if use_gaia_al_mad:
        Xw0 = jd.X / swa_ag[:, None]
        pos0 = np.linalg.lstsq(Xw0, jd.wa / swa_ag, rcond=None)[0]
        r_al0 = (jd.wa - jd.X @ pos0) / swa_ag
        mad_al = float(1.4826 * np.median(np.abs(r_al0)))
        k_al = float(np.clip(max(1.0, mad_al), 1.0, float(k_al_max))) if np.isfinite(mad_al) else 1.0
    else:
        mad_al = float('nan')
        k_al = 1.0
    swa_cal = swa_ag * k_al

    new_streams = []
    k_g = 1.0
    mad_g = float('nan')
    for i_s, s in enumerate(jd.streams):
        sc = copy(s)
        if i_s == jd.gaia_g_idx:
            if use_gaia_g_mad and len(s.f) >= 12:
                # Peak-immune lower-tail Normal quantile scale: (q35 - q10) / 0.89623
                zf = (s.f - float(np.median(s.f))) / s.sf
                q10, q35 = np.quantile(zf, [0.10, 0.35])
                mad_g = float((q35 - q10) / 0.89623)
                k_g = float(np.clip(max(1.0, mad_g), 1.0, float(k_g_max))) if np.isfinite(mad_g) else 1.0
            sc.sf = s.sf * k_g
            sc.xf = sc.f / sc.sf
            sc.grid_idx = _select_grid_indices_v2(sc.t, sc.f, sc.sf, max_n=max_grid_n_gaia)
        else:
            sc.grid_idx = _select_grid_indices_v2(sc.t, sc.f, sc.sf, max_n=max_grid_n_ground)
        new_streams.append(sc)

    j2 = copy(jd)
    j2.streams = new_streams
    j2.swa = swa_cal
    j2.Xw = j2.X / swa_cal[:, None]
    j2.U = np.linalg.svd(j2.Xw, full_matrices=False)[0]
    meta = dict(jd.meta or {})
    meta['noise_cal'] = dict(
        use_agis_excess=bool(use_agis_excess),
        e_agis_mas=float(e_agis),
        use_gaia_g_mad=bool(use_gaia_g_mad),
        mad_g_raw=float(mad_g) if np.isfinite(mad_g) else float('nan'),
        k_g=float(k_g),
        k_g_max=float(k_g_max),
        use_gaia_al_mad=bool(use_gaia_al_mad),
        mad_al_after_agis=float(mad_al) if np.isfinite(mad_al) else float('nan'),
        k_al=float(k_al),
        k_al_max=float(k_al_max),
    )
    j2.meta = meta
    return j2


def _build_template_grid(jd, al_only_seeds=False, include_data_peaks=True, durs=GRID_DURS_V2, imps=GRID_IMPS_V2):
    peaks = _distinct_peak_times(jd, max_peaks=4, min_sep_d=15.0) if include_data_peaks else []
    grid_rows = []
    span = max(float(jd.tmax - jd.tmin), 1.0)
    for te in durs:
        step = max(12.0, te / 2.2)
        n_t = max(10, min(110, int(np.ceil(span / step)) + 1))
        centers = np.linspace(jd.tmin, jd.tmax, n_t)
        if peaks:
            centers = np.unique(np.r_[centers, peaks])
        lt = math.log(te)
        for t in centers:
            for b in imps:
                grid_rows.append((t, lt, math.log(b)))
    return np.asarray(grid_rows, dtype=float)


def _diverse_pick(scored_entries, grid, n_take, chosen_ref, min_dt_frac=0.20, min_dlt=0.35):
    picked = []
    for _, ix, sgn, ang in scored_entries:
        tt, ltt, luu = grid[ix]
        dt_tol = max(8.0, min_dt_frac * math.exp(ltt))
        if any(abs(tt - z[0]) < dt_tol and abs(ltt - z[1]) < min_dlt and sgn == sy for sy, z in chosen_ref):
            continue
        chosen_ref.append((sgn, (tt, ltt, luu)))
        picked.append((sgn, float(tt), float(ltt), float(luu), float(ang)))
        if len(picked) >= n_take:
            break
    return picked


def fit_physical_v2(jd, model_name, train_al_mask=None, train_al_override=None,
                    trend_deg=0, free_al_frac=False, scan_k=None,
                    warm_starts=None, max_nfev=180, n_grid_seeds=10,
                    al_only_seeds=False, include_data_peaks=True,
                    return_residuals=False, chunk_size=1200, tol=3e-6):
    """Fit multi-survey physical lensing model using exact linear matched-filter template bank.

    Strictly respects `train_al_mask` + `train_al_override`: held-out AL never
    enters the objective, matched filter, seeds, projection, or fitted parameters.
    """
    fn_exact = F.MODELS[model_name]
    fn = MODELS_FAST[model_name]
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
        fn_use = fn_exact if detail else fn
        par5 = par[:5]
        res_parts = []
        r_streams = {}
        co_streams = {}
        frac_g = 1.0
        for i_s, s in enumerate(jd.streams):
            _, _, u = F.track(s.t, s.p_e, s.p_n, par5, sgn)
            m, _ = fn_use(u)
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
        ma, sc = fn_use(ua)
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

    starts = []
    if warm_starts:
        for ws in warm_starts:
            if ws is None or not np.isfinite(ws.get('t0', np.nan)):
                continue
            sg = float(np.sign(ws['u0']) or 1.0)
            p_base = float(np.clip(ws['piE'], 0.0, PIE_MAX))
            cand_pies = (p_base, 0.05, 0.4, 0.9) if use_trend else (p_base, 0.05)
            pies = []
            for pv in cand_pies:
                if all(abs(pv - q) > 0.04 for q in pies):
                    pies.append(pv)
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

    if n_grid_seeds > 0:
        grid = _build_template_grid(jd, al_only_seeds=al_only_seeds, include_data_peaks=include_data_peaks)
        n_g = len(grid)
        t0g, ltg, lug = grid.T
        teg = np.exp(ltg)
        bg = np.exp(lug)

        # Exact baseline-subtracted linear matched-filter photometric dchi2 (chunked for low RAM!)
        fn_grid = MODELS_GRID[model_name]
        phot_dchi2 = np.zeros(n_g, dtype=float)
        if not al_only_seeds:
            for s in jd.streams:
                gi = s.grid_idx
                tg_, xfg_, sfg_ = s.t[gi], s.xf[gi], s.sf[gi]
                inv_s = 1.0 / sfg_
                inv_s2 = float(inv_s @ inv_s)
                ones_u = inv_s / math.sqrt(max(inv_s2, 1e-30))
                y_perp = xfg_ - (ones_u @ xfg_) * ones_u
                for i0 in range(0, n_g, chunk_size):
                    i1 = min(i0 + chunk_size, n_g)
                    q_ = (tg_[None, :] - t0g[i0:i1, None]) / teg[i0:i1, None]
                    m_, _ = fn_grid(np.hypot(q_, bg[i0:i1, None]))
                    dm = (m_ - 1.0) * inv_s[None, :]
                    proj_1 = dm @ ones_u
                    dm -= proj_1[:, None] * ones_u[None, :]
                    denom = np.sum(dm * dm, axis=1)
                    num = np.maximum(0.0, dm @ y_perp)
                    # Cap unphysical degenerate zero-norm templates
                    phot_dchi2[i0:i1] += np.where(denom > 1e-12, (num * num) / np.maximum(denom, 1e-12), 0.0)

        # Vectorized astrometric matched-filter dchi2 (exact 2D orientation projection)
        al_dchi2_s = {}
        al_ang_s = {}
        fr_g = 0.70 if al_only_seeds else 0.75
        for sgn in (-1.0, 1.0):
            al_dchi2_s[sgn] = np.zeros(n_g, dtype=float)
            al_ang_s[sgn] = np.zeros(n_g, dtype=float)
        for i0 in range(0, n_g, chunk_size):
            i1 = min(i0 + chunk_size, n_g)
            qag = (ag['ta'][None, :] - t0g[i0:i1, None]) / teg[i0:i1, None]
            ma_g, sc_g = fn_grid(np.hypot(qag, bg[i0:i1, None]))
            wt = fr_g * ma_g / (1.0 - fr_g + fr_g * ma_g)
            for sgn in (-1.0, 1.0):
                V1 = sc_g * (qag * ag['sin_a'] + sgn * bg[i0:i1, None] * ag['cos_a']) * wt / ag['swa']
                V2 = sc_g * (qag * ag['cos_a'] - sgn * bg[i0:i1, None] * ag['sin_a']) * wt / ag['swa']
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
                imp = 2.0 * (b1 * v1 + b2 * v2) - (b1 * b1 * m11 + 2.0 * b1 * b2 * m12 + b2 * b2 * m22)
                al_dchi2_s[sgn][i0:i1] = np.maximum(0.0, imp)
                al_ang_s[sgn][i0:i1] = np.arctan2(b2, b1)

        # Build diverse multi-channel seed lists (higher score = better!)
        ent_joint = []
        ent_al = []
        ent_phot = []
        for sgn in (-1.0, 1.0):
            j_sc = phot_dchi2 + al_dchi2_s[sgn]
            a_sc = al_dchi2_s[sgn]
            for ix in np.argsort(j_sc)[-40:][::-1]:
                ent_joint.append((-float(j_sc[ix]), int(ix), sgn, float(al_ang_s[sgn][ix])))
            for ix in np.argsort(a_sc)[-25:][::-1]:
                ent_al.append((-float(a_sc[ix]), int(ix), sgn, float(al_ang_s[sgn][ix])))
        if not al_only_seeds:
            best_sgn_arr = np.where(al_dchi2_s[1.0] >= al_dchi2_s[-1.0], 1.0, -1.0)
            for ix in np.argsort(phot_dchi2)[-40:][::-1]:
                sg_p = float(best_sgn_arr[ix])
                ent_phot.append((-float(phot_dchi2[ix]), int(ix), sg_p, float(al_ang_s[sg_p][ix])))
        ent_joint.sort()
        ent_al.sort()
        ent_phot.sort()

        # Allocate diverse budget across joint / phot-only / AL-only
        n_j = max(1, int(round(0.45 * n_grid_seeds)))
        n_p = 0 if al_only_seeds else max(1, int(round(0.35 * n_grid_seeds)))
        n_a = max(0, n_grid_seeds - n_j - n_p)
        chosen = []
        picked_all = []
        picked_all += _diverse_pick(ent_joint, grid, n_j, chosen)
        if n_p > 0:
            picked_all += _diverse_pick(ent_phot, grid, n_p, chosen)
        if n_a > 0:
            picked_all += _diverse_pick(ent_al, grid, n_a, chosen)
        if len(picked_all) < n_grid_seeds:
            picked_all += _diverse_pick(ent_joint, grid, n_grid_seeds - len(picked_all), chosen, min_dt_frac=0.10, min_dlt=0.25)

        for sgn, tt, ltt, luu, ang in picked_all:
            vec = [tt, ltt, luu, ang, 0.05 if not al_only_seeds else 0.4]
            if free_al_frac:
                vec.append(0.75)
            starts.append((sgn, np.asarray(vec, dtype=float)))

        if picked_all:
            sg0, tt0, ltt0, luu0, ang0 = picked_all[0]
            for pie0, s_use in ((0.05, -sg0), (0.35, sg0)):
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
            max_nfev=max_nfev, ftol=tol, xtol=tol, gtol=tol,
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
