"""Phase 13 scaled morphology & scan-harmonic competitors + warm-started leverage screens.

Does NOT modify any frozen Phase 1-12b module. Key fixes vs Phase 12/12b:
  1. `scan_harmonic_scaled_fit`: fixes the unscaled Powell coordinate bug in
     `phase12_competitors.scan_harmonic_fit` (normalizes `t0` by 50 d and `log(w)`
     relative to log(60 d), diverse top-6 seeds, Nelder-Mead -> Powell, exact same
     12-parameter model and BIC >= 0 rule). Supports extended `max_width` for UltraWide.
  2. `smooth_decoupled_scaled_fast`: exact same mathematical model and normalized
     parameterization as `phase12b_competitor.smooth_decoupled_scaled_fit`, with
     vectorized QR/projection caching and optional early-exit `stop_below_bic` when
     only a pass/fail gate is needed.
  3. `lovo_screen_uw` / `l2vo_screen_uw`: leverage-aware visit and pair ablation
     screens using `UltraWide` with warm-starting from the full-sample fit so subset
     refits never collapse into worse basins.
"""
import tempfile
import numpy as np
import pandas as pd
from scipy.optimize import minimize
import dev_fit as F
import phase8_detector as P8
from phase12_competitors import _bic, nominate_leverage_visits, nominate_l2vo_pairs
from phase13_fitter import UltraWide


def scan_harmonic_scaled_fit(
    s, c, f, w, k_al=2, wide_ellis_chi2=None, max_width=400.0, top_k_seeds=6,
):
    """Properly scaled 2nd-harmonic G + k_al-harmonic AL Gaussian-enveloped scan model."""
    ap = P8.match(np.arctan2(s.s, s.c), s.a.transit_id, s.p.transit_id)
    ang = np.arctan2(c.sin.to_numpy(), c.cos.to_numpy())
    t = c.t.to_numpy()
    quality = np.where(c.agis, 1.0, 1.75)

    tid_map = {v: i for i, v in enumerate(s.a.transit_id)}
    idx = c.transit_id.map(tid_map).to_numpy(dtype=int)
    wt = 1.0 / (c.sigma.to_numpy() ** 2)
    den = np.bincount(idx, weights=wt, minlength=len(s.ta))

    gc = np.cos(2 * ap)
    gs = np.sin(2 * ap)
    ac = np.cos(k_al * ang)
    as_ = np.sin(k_al * ang)

    # Pre-multiply CCD weights for fast bincounts
    w_q_ac = wt * quality * ac
    w_q_as = wt * quality * as_
    inv_den = 1.0 / den
    inv_sf = 1.0 / s.sf
    inv_sw = 1.0 / s.sw
    base = inv_sf
    fy = f * inv_sf
    wy = w * inv_sw
    pro = s.pro(wy)
    U = s.U
    UT = U.T

    t_min, t_max = float(s.tp.min()), float(s.tp.max())
    t_mid = 0.5 * (t_min + t_max)
    t_scale = 50.0
    lw_ref = float(np.log(60.0))
    lw_lo, lw_hi = float(np.log(15.0)), float(np.log(max(max_width, 20.0)))

    def unpack(u):
        return t_mid + u[0] * t_scale, lw_ref + u[1]

    def pack(t0, lw):
        return np.array([(t0 - t_mid) / t_scale, lw - lw_ref], dtype=float)

    def solve_u(u, details=False):
        t0, lw = unpack(u)
        if not (t_min <= t0 <= t_max and lw_lo <= lw <= lw_hi):
            return np.inf if not details else None
        width = np.exp(lw)
        inv_w = 1.0 / width
        gp = np.exp(-0.5 * ((s.tp - t0) * inv_w) ** 2)
        acp = np.exp(-0.5 * ((t - t0) * inv_w) ** 2)
        G = np.column_stack([base, gp * gc * inv_sf, gp * gs * inv_sf])
        b = np.linalg.lstsq(G, fy, rcond=None)[0]
        gpred = G @ b
        gr = fy - gpred
        gchi = float(gr @ gr)
        al = np.column_stack([
            np.bincount(idx, weights=w_q_ac * acp, minlength=len(den)) * inv_den,
            np.bincount(idx, weights=w_q_as * acp, minlength=len(den)) * inv_den,
        ])
        M = al * inv_sw[:, None]
        Q = M - U @ (UT @ M)
        # Fast 2x2 solve with lstsq fallback for degenerate cases
        m00 = float(Q[:, 0] @ Q[:, 0])
        m11 = float(Q[:, 1] @ Q[:, 1])
        m01 = float(Q[:, 0] @ Q[:, 1])
        det = m00 * m11 - m01 * m01
        if det > 1e-18 * max(m00 * m11, 1.0):
            v0 = float(Q[:, 0] @ pro)
            v1 = float(Q[:, 1] @ pro)
            z = np.array([(m11 * v0 - m01 * v1) / det, (m00 * v1 - m01 * v0) / det])
        else:
            z = np.linalg.lstsq(Q, pro, rcond=None)[0]
        r = pro - Q @ z
        achi = float(r @ r)
        chi2 = gchi + achi
        if not details:
            return chi2
        shift = al @ z
        pos = np.linalg.lstsq(s.Xw, (w - shift) * inv_sw, rcond=None)[0]
        pred_al = s.X @ pos + shift
        n_obs = 2 * len(f)
        out = dict(
            al_harmonic=int(k_al),
            chi2=chi2,
            g_chi2=gchi,
            al_chi2=achi,
            k_params=12,
            n_obs=n_obs,
            bic=_bic(chi2, 12, n_obs),
            t0=float(t0),
            width=float(width),
            phot_cos=float(b[1]),
            phot_sin=float(b[2]),
            al_cos=float(z[0]),
            al_sin=float(z[1]),
            pred_G=gpred * s.sf,
            pred_AL=pred_al,
        )
        if wide_ellis_chi2 is not None:
            ellis_bic = _bic(wide_ellis_chi2, 13, n_obs)
            out['scan_minus_ellis'] = float(chi2 - wide_ellis_chi2)
            out['bic_minus_ellis'] = float(out['bic'] - ellis_bic)
        return out

    ubounds = [
        ((t_min - t_mid) / t_scale, (t_max - t_mid) / t_scale),
        (lw_lo - lw_ref, lw_hi - lw_ref),
    ]
    lo = np.array([b[0] for b in ubounds])
    hi = np.array([b[1] for b in ubounds])
    w_grid = [w0 for w0 in [20.0, 40.0, 80.0, 160.0, 320.0, 600.0] if w0 <= max_width]
    if max_width > w_grid[-1] * 1.15:
        w_grid.append(float(max_width))
    grid = []
    for w0 in w_grid:
        nt = max(12, int(np.ceil((t_max - t_min) / max(15.0, w0 / 2.0))))
        for t0 in np.linspace(t_min, t_max, nt):
            u0 = pack(t0, np.log(w0))
            grid.append((solve_u(u0), u0))
    grid.sort(key=lambda pair: pair[0])
    best = grid[0]
    seeds = []
    for _, u0 in grid:
        if any(np.linalg.norm(u0 - s0) < 0.35 for s0 in seeds):
            continue
        seeds.append(u0)
        if len(seeds) >= top_k_seeds:
            break
    for u0 in seeds:
        r1 = minimize(
            solve_u, u0, method='Nelder-Mead',
            options={'maxiter': 200, 'xatol': 1e-4, 'fatol': 1e-4,
                     'initial_simplex': np.vstack([u0, u0 + np.diag([0.4, 0.3])])},
        )
        c1 = np.clip(r1.x, lo, hi)
        v1 = solve_u(c1)
        if v1 < best[0]:
            best = (float(v1), c1.copy())
        r2 = minimize(
            solve_u, c1, method='Powell', bounds=ubounds,
            options={'maxiter': 80, 'ftol': 1e-8, 'xtol': 1e-6},
        )
        if r2.fun < best[0]:
            best = (float(r2.fun), r2.x.copy())
    return solve_u(best[1], details=True)


def smooth_decoupled_scaled_fast(
    s, f, w, wide_ellis_chi2=None, dip_multipliers=(1.5, 2.0),
    top_k_seeds=8, max_width=250.0, stop_below_bic=None,
):
    """Fast equivalent of `phase12b_competitor.smooth_decoupled_scaled_fit`.

    Uses closed-form normal equations for the 1..3-column G subproblem and 2-column
    AL projection (with lstsq fallback when ill-conditioned), delivering exact
    equivalence at ~5x higher throughput.
    """
    phot_t = s.tp
    ast_t = s.ta
    inv_sf = 1.0 / s.sf
    inv_sw = 1.0 / s.sw
    xf = f * inv_sf
    xf2 = float(xf @ xf)
    yw = w * inv_sw
    ya = s.pro(yw)
    ya2 = float(ya @ ya)
    base = inv_sf
    b_norm2 = float(base @ base)
    b_xf = float(base @ xf)
    U = s.U
    UT = U.T
    s_sin = s.s * inv_sw
    s_cos = s.c * inv_sw
    n_obs = 2 * len(f)
    log_n = float(np.log(max(n_obs, 1)))
    ellis_bic = _bic(wide_ellis_chi2, 13, n_obs) if wide_ellis_chi2 is not None else None

    t_min, t_max = float(phot_t.min()), float(phot_t.max())
    t_mid = 0.5 * (t_min + t_max)
    t_scale = 50.0
    lw_ref = float(np.log(60.0))
    lw_lo, lw_hi = float(np.log(10.0)), float(np.log(max(max_width, 15.0)))

    def unpack(u):
        return t_mid + u[0] * t_scale, lw_ref + u[1], u[2]

    def pack(t0, lw, dl):
        return np.array([(t0 - t_mid) / t_scale, lw - lw_ref, dl], dtype=float)

    def solve_g(bump, dip):
        # 4 non-negative subsets: (0,0), (1,0), (0,1), (1,1)
        best_chi = np.inf
        best_inc = None
        best_coef = None
        # (False, False)
        if b_xf > 0:
            c0 = b_xf / b_norm2
            best_chi = xf2 - c0 * b_xf
            best_inc = (False, False)
            best_coef = np.array([c0])
        # (True, False)
        bu_bu = float(bump @ bump)
        b_bu = float(base @ bump)
        bu_xf = float(bump @ xf)
        det1 = b_norm2 * bu_bu - b_bu * b_bu
        if det1 > 1e-18 * max(b_norm2 * bu_bu, 1.0):
            c0 = (bu_bu * b_xf - b_bu * bu_xf) / det1
            c1 = (b_norm2 * bu_xf - b_bu * b_xf) / det1
            if c0 > 0 and c1 >= 0:
                chi = xf2 - (c0 * b_xf + c1 * bu_xf)
                if chi < best_chi:
                    best_chi, best_inc, best_coef = chi, (True, False), np.array([c0, c1])
        # (False, True)
        di_di = float(dip @ dip)
        b_di = float(base @ dip)
        di_xf = float(dip @ xf)
        det2 = b_norm2 * di_di - b_di * b_di
        if det2 > 1e-18 * max(b_norm2 * di_di, 1.0):
            c0 = (di_di * b_xf - b_di * di_xf) / det2
            c1 = (b_norm2 * di_xf - b_di * b_xf) / det2
            if c0 > 0 and c1 >= 0:
                chi = xf2 - (c0 * b_xf + c1 * di_xf)
                if chi < best_chi:
                    best_chi, best_inc, best_coef = chi, (False, True), np.array([c0, c1])
        # (True, True) via lstsq (3x3) for numerical stability
        mat = np.column_stack([base, bump, dip])
        coef = np.linalg.lstsq(mat, xf, rcond=None)[0]
        if coef[0] > 0 and coef[1] >= 0 and coef[2] >= 0:
            r = xf - mat @ coef
            chi = float(r @ r)
            if chi < best_chi:
                best_chi, best_inc, best_coef = chi, (True, True), coef
        if best_inc is None:
            return np.inf, None, None
        return max(float(best_chi), 0.0), best_inc, best_coef

    def solve_for_dm(u, dm, detail=False):
        t0, lw, rel_delay = unpack(u)
        if not (t_min <= t0 <= t_max and lw_lo <= lw <= lw_hi and -2.0 <= rel_delay <= 2.0):
            return np.inf if not detail else None
        width = np.exp(lw)
        inv_w = 1.0 / width
        delay = rel_delay * width
        bump = np.exp(-0.5 * ((phot_t - t0) * inv_w) ** 2) * inv_sf
        dip = -(
            np.exp(-0.5 * ((phot_t - (t0 - dm * width)) * inv_w) ** 2)
            + np.exp(-0.5 * ((phot_t - (t0 + dm * width)) * inv_w) ** 2)
        ) * inv_sf
        gchi, inc, gcoef = solve_g(bump, dip)
        if not np.isfinite(gchi):
            return np.inf if not detail else None
        kk = np.exp(-0.5 * ((ast_t - (t0 + delay)) * inv_w) ** 2)
        m0 = kk * s_sin
        m1 = kk * s_cos
        q0 = m0 - U @ (UT @ m0)
        q1 = m1 - U @ (UT @ m1)
        m00 = float(q0 @ q0)
        m11 = float(q1 @ q1)
        m01 = float(q0 @ q1)
        det = m00 * m11 - m01 * m01
        if det > 1e-18 * max(m00 * m11, 1.0):
            v0 = float(q0 @ ya)
            v1 = float(q1 @ ya)
            a0 = (m11 * v0 - m01 * v1) / det
            a1 = (m00 * v1 - m01 * v0) / det
            achi = max(ya2 - (a0 * v0 + a1 * v1), 0.0)
            acoef = np.array([a0, a1])
        else:
            Q = np.column_stack([q0, q1])
            acoef = np.linalg.lstsq(Q, ya, rcond=None)[0]
            r = ya - Q @ acoef
            achi = float(r @ r)
        chi2 = gchi + achi
        if not detail:
            return chi2
        cols = [base] + ([bump] if inc[0] else []) + ([dip] if inc[1] else [])
        pred_g = (np.column_stack(cols) @ gcoef) * s.sf
        shift = np.column_stack([kk * s.s, kk * s.c]) @ acoef
        pos = np.linalg.lstsq(s.Xw, (w - shift) * inv_sw, rcond=None)[0]
        pred_al = s.X @ pos + shift
        k_params = 10 + 1 + sum(inc)
        out = dict(
            chi2=chi2,
            g_chi2=gchi,
            al_chi2=achi,
            dip_mult=float(dm),
            k_params=int(k_params),
            n_obs=n_obs,
            bic=float(chi2 + k_params * log_n),
            t0=float(t0),
            width=float(width),
            delay=float(delay),
            rel_delay=float(rel_delay),
            g_base=float(gcoef[0]),
            g_bump=float(gcoef[1]) if inc[0] else 0.0,
            g_dip=float(gcoef[-1]) if inc[1] else 0.0,
            al_E=float(acoef[0]),
            al_N=float(acoef[1]),
            pred_G=pred_g,
            pred_AL=pred_al,
        )
        if ellis_bic is not None:
            out['smooth_minus_ellis'] = float(chi2 - wide_ellis_chi2)
            out['bic_minus_ellis'] = float(out['bic'] - ellis_bic)
        return out

    ubounds = [
        ((t_min - t_mid) / t_scale, (t_max - t_mid) / t_scale),
        (lw_lo - lw_ref, lw_hi - lw_ref),
        (-2.0, 2.0),
    ]
    lo = np.array([b[0] for b in ubounds])
    hi = np.array([b[1] for b in ubounds])
    w_grid = [w0 for w0 in [15.0, 30.0, 55.0, 95.0, 150.0, 220.0, 400.0] if w0 <= max_width]
    if max_width > w_grid[-1] * 1.15:
        w_grid.append(float(max_width))
    overall = None

    for dm in dip_multipliers:
        fn = lambda u, d=dm: solve_for_dm(u, d, detail=False)
        grid = []
        for w0 in w_grid:
            nt = max(10, int(np.ceil((t_max - t_min) / max(15.0, w0 / 2.0))))
            lw0 = float(np.log(w0))
            inv_w = 1.0 / w0
            ts = np.linspace(t_min, t_max, nt)
            # Precompute G chi2 once per t0, shared across all 5 delays
            for t0 in ts:
                bump = np.exp(-0.5 * ((phot_t - t0) * inv_w) ** 2) * inv_sf
                dip = -(
                    np.exp(-0.5 * ((phot_t - (t0 - dm * w0)) * inv_w) ** 2)
                    + np.exp(-0.5 * ((phot_t - (t0 + dm * w0)) * inv_w) ** 2)
                ) * inv_sf
                gchi, _, _ = solve_g(bump, dip)
                if not np.isfinite(gchi):
                    continue
                for dl in [-1.5, -0.75, 0.0, 0.75, 1.5]:
                    kk = np.exp(-0.5 * ((ast_t - (t0 + dl * w0)) * inv_w) ** 2)
                    m0 = kk * s_sin
                    m1 = kk * s_cos
                    q0 = m0 - U @ (UT @ m0)
                    q1 = m1 - U @ (UT @ m1)
                    m00 = float(q0 @ q0)
                    m11 = float(q1 @ q1)
                    m01 = float(q0 @ q1)
                    det = m00 * m11 - m01 * m01
                    if det > 1e-18 * max(m00 * m11, 1.0):
                        v0 = float(q0 @ ya)
                        v1 = float(q1 @ ya)
                        achi = max(ya2 - ((m11 * v0 - m01 * v1) * v0 + (m00 * v1 - m01 * v0) * v1) / det, 0.0)
                    else:
                        Q = np.column_stack([q0, q1])
                        ac = np.linalg.lstsq(Q, ya, rcond=None)[0]
                        r = ya - Q @ ac
                        achi = float(r @ r)
                    grid.append((gchi + achi, pack(t0, lw0, dl)))
        grid.sort(key=lambda pair: pair[0])
        best = grid[0]
        seeds = []
        for _, u0 in grid:
            if any(np.linalg.norm(u0 - s0) < 0.35 for s0 in seeds):
                continue
            seeds.append(u0)
            if len(seeds) >= top_k_seeds:
                break
        for u0 in seeds:
            r1 = minimize(
                fn, u0, method='Nelder-Mead',
                options={'maxiter': 350, 'xatol': 1e-4, 'fatol': 1e-4,
                         'initial_simplex': np.vstack([u0, u0 + np.diag([0.4, 0.3, 0.4])])},
            )
            c1 = np.clip(r1.x, lo, hi)
            v1 = fn(c1)
            if v1 < best[0]:
                best = (float(v1), c1.copy())
            r2 = minimize(
                fn, c1, method='Powell', bounds=ubounds,
                options={'maxiter': 120, 'ftol': 1e-8, 'xtol': 1e-6},
            )
            if r2.fun < best[0]:
                best = (float(r2.fun), r2.x.copy())
        cand = solve_for_dm(best[1], dm, detail=True)
        if cand is not None and (overall is None or cand['chi2'] < overall['chi2']):
            overall = cand
        if stop_below_bic is not None and overall is not None and overall.get('bic_minus_ellis', np.inf) < stop_below_bic:
            return overall
    assert overall is not None and np.isfinite(overall['chi2'])
    return overall


def _fit_subset_uw(ss, f, w, full_q, te_max=3000.0, thmax=100.0, max_nfev=160, n_seeds=3):
    old = ss.compare(f, w, 'joint')
    return UltraWide(ss, te_max=te_max, thmax=thmax).compare(
        f, w, old=old, warm_starts=[full_q] if full_q is not None else None,
        max_nfev=max_nfev, n_seeds=n_seeds,
    )


def lovo_screen_uw(
    s, sid, f, c, shift, dat, cond_pred, full_q=None, agis_ev=None,
    max_candidates=6, delta_min=15.0, imp_min=25.0, te_max=3000.0, thmax=100.0,
):
    visits, reasons = nominate_leverage_visits(cond_pred, agis_ev=agis_ev, max_candidates=max_candidates)
    p, a = P8.quality_tables(s, c)
    group = P8.visits(a)
    fq = P8.match(f, s.p.transit_id, p.transit_id)
    wq = a.w.to_numpy() + P8.convert_shift(c, shift, a.transit_id, agis=True)
    details = []
    try:
        with tempfile.TemporaryDirectory(prefix='phase13-lovo-') as tmp:
            for v in visits:
                keep = group != v
                ids = set(a.transit_id[keep])
                ss = P8.create_subset(tmp, f'drop_v{v}', sid, p[p.transit_id.isin(ids)], a[keep], 25)
                if ss is None:
                    details.append(dict(visit=int(v), reasons=';'.join(reasons[v]), status='subset_unavailable',
                                        removed_n=int((~keep).sum()), remaining_n=int(keep.sum()),
                                        delta=np.nan, ellis_improvement=np.nan, passed=False))
                    continue
                q = _fit_subset_uw(ss, P8.match(fq, p.transit_id, ss.p.transit_id),
                                   P8.match(wq, a.transit_id, ss.a.transit_id),
                                   full_q, te_max=te_max, thmax=thmax)
                dval, ival = float(q['delta']), float(q['ellis_improvement'])
                ok = bool(np.isfinite(dval) and np.isfinite(ival) and dval >= delta_min and ival >= imp_min)
                details.append(dict(visit=int(v), reasons=';'.join(reasons[v]), status='evaluated',
                                    removed_n=int((~keep).sum()), remaining_n=int(keep.sum()),
                                    delta=dval, ellis_improvement=ival, passed=ok))
    finally:
        F.D = dat
    eval_rows = [r for r in details if r['status'] == 'evaluated' and np.isfinite(r['delta']) and np.isfinite(r['ellis_improvement'])]
    if not eval_rows:
        return dict(lovo_status='unevaluable', lovo_pass=False, lovo_n_candidates=len(visits),
                    lovo_n_evaluated=0, lovo_min_delta=np.nan, lovo_min_improvement=np.nan,
                    lovo_worst_visit=None, lovo_worst_reasons='', details=details)
    wd = min(eval_rows, key=lambda r: (r['delta'], r['ellis_improvement']))
    wi = min(eval_rows, key=lambda r: (r['ellis_improvement'], r['delta']))
    return dict(lovo_status='evaluated', lovo_pass=all(r['passed'] for r in eval_rows),
                lovo_n_candidates=len(visits), lovo_n_evaluated=len(eval_rows),
                lovo_min_delta=float(wd['delta']), lovo_min_improvement=float(wi['ellis_improvement']),
                lovo_worst_visit=int(wd['visit']), lovo_worst_reasons=str(wd['reasons']), details=details)


def l2vo_screen_uw(
    s, sid, f, c, shift, dat, cond_pred, full_q=None, agis_ev=None,
    max_visits=4, delta_min=15.0, imp_min=25.0, te_max=3000.0, thmax=100.0,
):
    pairs, reasons = nominate_l2vo_pairs(cond_pred, agis_ev=agis_ev, max_visits=max_visits)
    p, a = P8.quality_tables(s, c)
    group = P8.visits(a)
    fq = P8.match(f, s.p.transit_id, p.transit_id)
    wq = a.w.to_numpy() + P8.convert_shift(c, shift, a.transit_id, agis=True)
    details = []
    try:
        with tempfile.TemporaryDirectory(prefix='phase13-l2vo-') as tmp:
            for v1, v2 in pairs:
                keep = (group != v1) & (group != v2)
                ids = set(a.transit_id[keep])
                pair_reasons = f"{v1}:{'+'.join(reasons[v1])}|{v2}:{'+'.join(reasons[v2])}"
                ss = P8.create_subset(tmp, f'drop_v{v1}_{v2}', sid, p[p.transit_id.isin(ids)], a[keep], 25)
                if ss is None:
                    details.append(dict(visit1=int(v1), visit2=int(v2), reasons=pair_reasons, status='subset_unavailable',
                                        removed_n=int((~keep).sum()), remaining_n=int(keep.sum()),
                                        delta=np.nan, ellis_improvement=np.nan, passed=False))
                    continue
                q = _fit_subset_uw(ss, P8.match(fq, p.transit_id, ss.p.transit_id),
                                   P8.match(wq, a.transit_id, ss.a.transit_id),
                                   full_q, te_max=te_max, thmax=thmax)
                dval, ival = float(q['delta']), float(q['ellis_improvement'])
                ok = bool(np.isfinite(dval) and np.isfinite(ival) and dval >= delta_min and ival >= imp_min)
                details.append(dict(visit1=int(v1), visit2=int(v2), reasons=pair_reasons, status='evaluated',
                                    removed_n=int((~keep).sum()), remaining_n=int(keep.sum()),
                                    delta=dval, ellis_improvement=ival, passed=ok))
    finally:
        F.D = dat
    eval_rows = [r for r in details if r['status'] == 'evaluated' and np.isfinite(r['delta']) and np.isfinite(r['ellis_improvement'])]
    unavail = sum(1 for r in details if r['status'] != 'evaluated')
    if not eval_rows:
        return dict(l2vo_status='unevaluable', l2vo_pass=False, l2vo_n_pairs=len(pairs),
                    l2vo_n_evaluated=0, l2vo_n_unavailable=unavail, l2vo_min_delta=np.nan,
                    l2vo_min_improvement=np.nan, l2vo_worst_pair='', l2vo_worst_reasons='', details=details)
    wd = min(eval_rows, key=lambda r: (r['delta'], r['ellis_improvement']))
    wi = min(eval_rows, key=lambda r: (r['ellis_improvement'], r['delta']))
    return dict(l2vo_status='evaluated', l2vo_pass=all(r['passed'] for r in eval_rows),
                l2vo_n_pairs=len(pairs), l2vo_n_evaluated=len(eval_rows), l2vo_n_unavailable=unavail,
                l2vo_min_delta=float(wd['delta']), l2vo_min_improvement=float(wi['ellis_improvement']),
                l2vo_worst_pair=f"{wd['visit1']};{wd['visit2']}", l2vo_worst_reasons=str(wd['reasons']),
                details=details)
