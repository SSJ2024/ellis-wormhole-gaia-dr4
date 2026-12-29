"""Phase 21 Detector v3 models: anti-dead-gradient 2D-phi seeding, dual-chirality
branch exploration, expanded dimming-capable template bank, and post-convergence
`thetaE=0` recovery.

All Phase 1-20 frozen modules remain strictly untouched. Retains Phase 20's
exact calibrated diagonal Gaia noise model (`agis_source_excess_noise` + peak-immune
lower-tail Gaia G quantile scale `k_G`), which the Phase 21 DEV covariance audit
confirmed is better calibrated (`med red_chi2_AL = 1.174`, `e_ag>0.4: 1.206`) than
block-GLS (`1.330`, `e_ag>0.4: 1.913`) or uncalibrated raw errors (`2.166`,
`e_ag>0.5: 10.482`).

Fixes the two optimizer / seeding defects quantified in the Phase 21 audit of all
448 Phase 20 blind Ellis trials:
  1. `ReLU` dead-gradient trap on `thetaE = max(0, (k_vec . ya) / ||k_vec||^2)`:
     whenever photometry-dominated optimization or a warm-start / opposite-chirality
     (`-u0`) flip enters a basin with `k_vec . ya <= 0`, `thetaE` clips to 0.0 and
     `phi` loses all astrometric gradient (causing e.g. `4057348196018425856`
     `dchi2_AL = 67.9` to collapse to `thetaE = 0.0` in 5/5 CV folds!).
     `fit_physical_v3` resolves this symmetrically for ALL models by:
       - Running a fast vectorized 8-angle `phi` scan (`_best_al_phi_for_state`)
         on warm starts, opposite-chirality flips, and `thetaE == 0` recovery.
       - Explicitly exploring both `sgn = +1` and `-1` chirality branches on the
         top diverse seeds (fixing the 20-37% wrong-chirality lock-in).
       - Launching a symmetric post-convergence recovery pass if a fit terminates
         at `thetaE <= 1e-6`.
  2. Expanded template bank (`tE in [5, 1500] d`, `|u0| in [0.08, 2.30]`,
     covering the 4.22% Ellis dimming trough at `u = 1.671` and short `tE`),
     higher grid-index budget (`240` ground / `160` Gaia), and deduplicated starts.
"""
from copy import copy
import math
import numpy as np
from scipy.optimize import least_squares

import dev_fit as F
import phase20_models as M20

# Re-export Phase 20 calibrated utilities unchanged
ellis_fast = M20.ellis_fast
ellis_grid_fast = M20.ellis_grid_fast
MODELS_FAST = M20.MODELS_FAST
MODELS_GRID = M20.MODELS_GRID
TE_MIN = M20.TE_MIN
TE_MAX = M20.TE_MAX
U0_MIN = M20.U0_MIN
U0_MAX = M20.U0_MAX
PIE_MAX = M20.PIE_MAX
THMAX = M20.THMAX
FRAC_MIN = M20.FRAC_MIN
FRAC_MAX = M20.FRAC_MAX
FB_OVER_FS_MAX = M20.FB_OVER_FS_MAX
TREND_DEG = M20.TREND_DEG

solve_fs_fb_bounded = M20.solve_fs_fb_bounded
solve_fs_fb_trend = M20.solve_fs_fb_trend
_stream_frac = M20._stream_frac
_eval_al_linear = M20._eval_al_linear
null_fit = M20.null_fit
classify_bound = M20.classify_bound
predict_model_arrays = M20.predict_model_arrays
predict_al_heldout = M20.predict_al_heldout
subset_al_geometry = M20.subset_al_geometry
_ccd_projection_joint = M20._ccd_projection_joint
_distinct_peak_times = M20._distinct_peak_times
fit_smooth_bump_dip_tied = M20.fit_smooth_bump_dip_tied
fit_spline_null = M20.fit_spline_null
fit_double_point_proxy = M20.fit_double_point_proxy
fit_point_plus_orbit = M20.fit_point_plus_orbit
read_agis_excess_noise = M20.read_agis_excess_noise
_diverse_pick = M20._diverse_pick

# Expanded template bank (10 x 7 = 70 templates/epoch, incl. short tE=5,10d and dimming |u0|=2.30)
GRID_DURS_V3 = (5.0, 10.0, 20.0, 40.0, 80.0, 150.0, 280.0, 520.0, 950.0, 1500.0)
GRID_IMPS_V3 = (0.08, 0.22, 0.45, 0.80, 1.25, 1.80, 2.30)


def calibrate_joint_noise_v3(jd, use_agis_excess=True, use_gaia_g_mad=True,
                             use_gaia_al_mad=False, k_g_max=6.0, k_al_max=6.0,
                             max_grid_n_ground=240, max_grid_n_gaia=160):
    """Same calibrated noise model as Phase 20, with denser template-bank epoch caps."""
    return M20.calibrate_joint_noise(
        jd,
        use_agis_excess=use_agis_excess,
        use_gaia_g_mad=use_gaia_g_mad,
        use_gaia_al_mad=use_gaia_al_mad,
        k_g_max=k_g_max,
        k_al_max=k_al_max,
        max_grid_n_ground=max_grid_n_ground,
        max_grid_n_gaia=max_grid_n_gaia,
    )


def _build_template_grid_v3(jd, include_data_peaks=True, durs=GRID_DURS_V3, imps=GRID_IMPS_V3):
    peaks = _distinct_peak_times(jd, max_peaks=5, min_sep_d=12.0) if include_data_peaks else []
    grid_rows = []
    span = max(float(jd.tmax - jd.tmin), 1.0)
    for te in durs:
        step = max(8.0, te / 2.6)
        n_t = max(12, min(130, int(np.ceil(span / step)) + 1))
        centers = np.linspace(jd.tmin, jd.tmax, n_t)
        if peaks:
            centers = np.unique(np.r_[centers, peaks])
        lt = math.log(te)
        for t in centers:
            for b in imps:
                grid_rows.append((t, lt, math.log(b)))
    return np.asarray(grid_rows, dtype=float)


def _best_al_phi_for_state(ag, ya, fn, sgn, t0, lt, lu, pie, fr_g=0.75, n_angles=8, phi_base=0.0):
    """Fast vectorized angular scan over `phi` to find the positive-thetaE astrometric basin.

    Uses ONLY training-fold `ag` and `ya` (strict zero leakage in CV).
    Returns `(best_phi, best_dchi2_al, best_thetaE)`.
    """
    best_imp = -1.0
    best_phi = float(phi_base)
    best_th = 0.0
    fr = float(np.clip(fr_g, FRAC_MIN, FRAC_MAX))
    for k in range(int(n_angles)):
        ph = float(phi_base + (2.0 * math.pi * k) / int(n_angles))
        par5 = np.array([t0, lt, lu, ph, pie], dtype=float)
        ue, un, ua = F.track(ag['ta'], ag['ae'], ag['an'], par5, sgn)
        ma, sc = fn(ua)
        wt = fr * ma / (1.0 - fr + fr * ma)
        k_vec = ag['pro'](sc * (ue * ag['sin_a'] + un * ag['cos_a']) * wt / ag['swa'])
        kk = float(k_vec @ k_vec)
        if kk <= 1e-20:
            continue
        dot = float(k_vec @ ya)
        if dot <= 0.0:
            continue
        th = min(THMAX, dot / kk)
        imp = 2.0 * th * dot - th * th * kk
        if imp > best_imp:
            best_imp = imp
            best_phi = ph
            best_th = th
    return best_phi, max(0.0, best_imp), best_th


def _dedup_starts(starts, dt_tol=2.0, dlt_tol=0.08, dlu_tol=0.08, dphi_tol=0.22, dpie_tol=0.04):
    """Drop near-identical `(sgn, x0)` starts while preserving distinct basins and chiralities."""
    kept = []
    for sgn, vec in starts:
        dup = False
        for ks, kv in kept:
            if ks != sgn or len(kv) != len(vec):
                continue
            dph = abs((float(vec[3]) - float(kv[3]) + math.pi) % (2.0 * math.pi) - math.pi)
            if (
                abs(float(vec[0]) - float(kv[0])) < dt_tol
                and abs(float(vec[1]) - float(kv[1])) < dlt_tol
                and abs(float(vec[2]) - float(kv[2])) < dlu_tol
                and dph < dphi_tol
                and abs(float(vec[4]) - float(kv[4])) < dpie_tol
            ):
                dup = True
                break
        if not dup:
            kept.append((sgn, vec))
    return kept


def fit_physical_v3(jd, model_name, train_al_mask=None, train_al_override=None,
                    trend_deg=0, free_al_frac=False, scan_k=None,
                    warm_starts=None, max_nfev=160, n_grid_seeds=10,
                    al_only_seeds=False, include_data_peaks=True,
                    return_residuals=False, chunk_size=1200, tol=2.5e-6,
                    enable_zero_th_recovery=True, n_dual_chirality_top=2,
                    allow_sign_flip_recovery=True):
    """Fit multi-survey physical lensing model with anti-dead-gradient `phi` & dual-chirality init.

    Strictly respects `train_al_mask` + `train_al_override`: held-out AL never
    enters the objective, matched filter, angular scan, seeds, recovery, or fits.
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

    def _mk_vec(t0, lt, lu, ph, pie, fr_al=0.75):
        v = [float(t0), float(lt), float(lu), float(ph), float(np.clip(pie, 0.0, PIE_MAX))]
        if free_al_frac:
            v.append(float(np.clip(fr_al, FRAC_MIN, FRAC_MAX)))
        return np.asarray(v, dtype=float)

    starts = []
    if warm_starts:
        for ws in warm_starts:
            if ws is None or not np.isfinite(ws.get('t0', np.nan)):
                continue
            sg = float(np.sign(ws['u0']) or 1.0)
            t0w = float(ws['t0'])
            ltw = math.log(max(float(ws['tE']), TE_MIN))
            luw = math.log(max(abs(float(ws['u0'])), U0_MIN))
            phw = float(ws['phi'])
            p_base = float(np.clip(ws['piE'], 0.0, PIE_MAX))
            fr_w = float(ws.get('frac_AL', ws.get('frac_G', 0.8)))
            # Keep original warm start + anti-dead-gradient optimal phi check
            cand_pies = (p_base, 0.05, 0.4, 0.9) if use_trend else (p_base, 0.05)
            pies = []
            for pv in cand_pies:
                if all(abs(pv - q) > 0.04 for q in pies):
                    pies.append(pv)
            for pie in pies:
                starts.append((sg, _mk_vec(t0w, ltw, luw, phw, pie, fr_w)))
                # Always also check the best positive-thetaE orientation phi (breaks ReLU dead zone!)
                ph_opt, imp_opt, _ = _best_al_phi_for_state(ag, ya, fn, sg, t0w, ltw, luw, pie, fr_g=fr_w, n_angles=8, phi_base=phw)
                if imp_opt > 0.0:
                    starts.append((sg, _mk_vec(t0w, ltw, luw, ph_opt, pie, fr_w)))

    if include_data_peaks and np.isfinite(jd.cat_t0) and np.isfinite(jd.cat_tau) and np.isfinite(jd.cat_u0):
        t0c = float(np.clip(jd.cat_t0, jd.tmin, jd.tmax))
        ltc = math.log(float(np.clip(jd.cat_tau, TE_MIN, TE_MAX)))
        luc = math.log(float(np.clip(abs(jd.cat_u0), U0_MIN, U0_MAX)))
        for sg in (-1.0, 1.0):
            ph_opt, _, _ = _best_al_phi_for_state(ag, ya, fn, sg, t0c, ltc, luc, 0.05, fr_g=0.8, n_angles=8)
            starts.append((sg, _mk_vec(t0c, ltc, luc, ph_opt, 0.05, 0.8)))

    if n_grid_seeds > 0:
        grid = _build_template_grid_v3(jd, include_data_peaks=include_data_peaks)
        n_g = len(grid)
        t0g, ltg, lug = grid.T
        teg = np.exp(ltg)
        bg = np.exp(lug)

        # Exact baseline-subtracted linear matched-filter photometric dchi2 (signed-amplitude allowing dimming!)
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
                    phot_dchi2[i0:i1] += np.where(denom > 1e-12, (num * num) / np.maximum(denom, 1e-12), 0.0)

        # Vectorized astrometric 2D orientation matched-filter dchi2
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

        ent_joint, ent_al, ent_phot = [], [], []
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

        n_j = max(1, int(round(0.45 * n_grid_seeds)))
        n_p = 0 if al_only_seeds else max(1, int(round(0.30 * n_grid_seeds)))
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
            starts.append((sgn, _mk_vec(tt, ltt, luu, ang, 0.05 if not al_only_seeds else 0.4, 0.75)))

        # Dual-chirality (+u0 and -u0 with 2D-optimal phi!) + nonzero piE on top seeds
        for sgn_t, tt0, ltt0, luu0, ang0 in picked_all[: int(n_dual_chirality_top)]:
            ph_opp, _, _ = _best_al_phi_for_state(ag, ya, fn, -sgn_t, tt0, ltt0, luu0, 0.05, fr_g=0.75, n_angles=8, phi_base=ang0)
            starts.append((-sgn_t, _mk_vec(tt0, ltt0, luu0, ph_opp, 0.05, 0.75)))
            starts.append((sgn_t, _mk_vec(tt0, ltt0, luu0, ang0, 0.30, 0.75)))

    starts = _dedup_starts(starts)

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

    # Anti-dead-gradient recovery: if winning fit collapsed to thetaE == 0,
    # probe optimal 2D phi orientation on both chiralities (+u0, -u0) and low/mod piE.
    if enable_zero_th_recovery and th <= 1e-6:
        rec_starts = []
        sg_list = (sgn, -sgn) if allow_sign_flip_recovery else (sgn,)
        for sg_r in sg_list:
            for pie_r in (float(x[4]), 0.05):
                ph_r, imp_r, _ = _best_al_phi_for_state(
                    ag, ya, fn, sg_r, float(x[0]), float(x[1]), float(x[2]), pie_r,
                    fr_g=fa_s, n_angles=8, phi_base=float(x[3]),
                )
                if imp_r > 0.0:
                    rec_starts.append((sg_r, _mk_vec(x[0], x[1], x[2], ph_r, pie_r, fa_s)))
        rec_starts = _dedup_starts(rec_starts)
        n_extra = len(rec_starts)
        for sg_r, x0r in rec_starts:
            init = np.clip(x0r, lo + 1e-7, hi - 1e-7)
            res = least_squares(
                lambda z: calc(z, sg_r),
                init, bounds=(lo, hi), x_scale=xscale,
                max_nfev=max(90, max_nfev // 2), ftol=tol, xtol=tol, gtol=tol,
            )
            n_conv += int(res.success)
            v = float(res.fun @ res.fun)
            if v < best[0]:
                best = (v, sg_r, res.x.copy(), bool(res.success))
        if n_extra > 0:
            chi, sgn, x, ok = best
            _, r_streams, ra, co_streams, frac_g, fa_s, th, hco, pos = calc(x, sgn, detail=True)
    else:
        n_extra = 0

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
        n_starts=int(len(starts) + n_extra), n_converged=int(n_conv), success=bool(ok),
        **{f'pos{i}': float(v) for i, v in enumerate(pos)},
    )
    info.update(classify_bound(info, jd.tmin, jd.tmax))
    if return_residuals:
        return info, pos, (r_streams, ra)
    return info, pos
