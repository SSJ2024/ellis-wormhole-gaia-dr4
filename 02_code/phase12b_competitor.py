"""Phase 12b addendum: properly scaled optimization of the smooth decoupled morphology competitor.

Does NOT modify any frozen Phase 1-12 module (`phase12_competitors.py`, `phase12_detector.py`,
`03_validation/phase12/PROTOCOL.md`).

Root cause fixed relative to `phase12_competitors.smooth_decoupled_fit`:
In the unscaled `[t0 (~2500 d), log(width) (~4.5), rel_delay (~0.5)]` parameterization,
Powell optimization stalled near coarse grid points (producing `smooth_width = 75.0` or
`150.0` verbatim on the 3 surviving Phase 11 `multivisit_confound` cases).
This module:
  - Normalizes optimization coordinates to O(1): `[(t0 - t_mid)/50, (log_w - log(60)), rel_delay]`.
  - Refines the top-8 coarse grid seeds with bounded Powell + Nelder-Mead fallback.
  - Fits the exact same parameter family (11-13 params vs wide Ellis's 13 params).
"""
import numpy as np
from scipy.optimize import minimize
from phase12_competitors import _bic


def smooth_decoupled_scaled_fit(
    s, f, w, wide_ellis_chi2=None, dip_multipliers=(1.5, 2.0), top_k_seeds=8,
):
    """Properly scaled optimization of the Gaussian bump + side-dips + delayed AL model."""
    phot_t = s.tp
    ast_t = s.ta
    xf = f / s.sf
    yw = w / s.sw
    ya = s.pro(yw)
    base = np.ones(len(phot_t)) / s.sf
    t_min, t_max = float(phot_t.min()), float(phot_t.max())
    t_mid = 0.5 * (t_min + t_max)
    t_scale = 50.0
    lw_ref = float(np.log(60.0))

    def unpack(u):
        t0 = t_mid + u[0] * t_scale
        log_w = lw_ref + u[1]
        rel_delay = u[2]
        return t0, log_w, rel_delay

    def pack(t0, log_w, rel_delay):
        return np.array([(t0 - t_mid) / t_scale, log_w - lw_ref, rel_delay], dtype=float)

    def solve_for_dm(u, dm, detail=False):
        t0, log_w, rel_delay = unpack(u)
        if not (t_min <= t0 <= t_max and np.log(10.0) <= log_w <= np.log(250.0) and -2.0 <= rel_delay <= 2.0):
            return np.inf if not detail else None
        width = np.exp(log_w)
        delay = rel_delay * width
        k = lambda t, c: np.exp(-0.5 * ((t - c) / width) ** 2)
        bump = k(phot_t, t0) / s.sf
        dip = -(k(phot_t, t0 - dm * width) + k(phot_t, t0 + dm * width)) / s.sf
        gbest = None
        for include in [(True, True), (True, False), (False, True), (False, False)]:
            cols = [base] + ([bump] if include[0] else []) + ([dip] if include[1] else [])
            mat = np.column_stack(cols)
            coef = np.linalg.lstsq(mat, xf, rcond=None)[0]
            if coef[0] <= 0 or np.any(coef[1:] < 0):
                continue
            resid = xf - mat @ coef
            chi = float(resid @ resid)
            if gbest is None or chi < gbest[0]:
                gbest = (chi, mat @ coef * s.sf, coef, include)
        if gbest is None:
            return np.inf if not detail else None
        kk = k(ast_t, t0 + delay)
        M = np.column_stack([kk * s.s, kk * s.c])
        Mw = M / s.sw[:, None]
        Q = Mw - s.U @ (s.U.T @ Mw)
        acoef = np.linalg.lstsq(Q, ya, rcond=None)[0]
        ares = ya - Q @ acoef
        achi = float(ares @ ares)
        chi2 = gbest[0] + achi
        if not detail:
            return chi2
        shift = M @ acoef
        pos = np.linalg.lstsq(s.Xw, (w - shift) / s.sw, rcond=None)[0]
        pred_al = s.X @ pos + shift
        n_obs = 2 * len(f)
        k_params = 10 + 1 + sum(gbest[3])
        out = dict(
            chi2=chi2,
            g_chi2=float(gbest[0]),
            al_chi2=achi,
            dip_mult=float(dm),
            k_params=int(k_params),
            n_obs=n_obs,
            bic=_bic(chi2, k_params, n_obs),
            t0=float(t0),
            width=float(width),
            delay=float(delay),
            rel_delay=float(rel_delay),
            g_base=float(gbest[2][0]),
            g_bump=float(gbest[2][1]) if gbest[3][0] else 0.0,
            g_dip=float(gbest[2][-1]) if gbest[3][1] else 0.0,
            al_E=float(acoef[0]),
            al_N=float(acoef[1]),
            pred_G=gbest[1],
            pred_AL=pred_al,
        )
        if wide_ellis_chi2 is not None:
            ellis_bic = _bic(wide_ellis_chi2, 13, n_obs)
            out['smooth_minus_ellis'] = float(chi2 - wide_ellis_chi2)
            out['bic_minus_ellis'] = float(out['bic'] - ellis_bic)
        return out

    ubounds = [
        ((t_min - t_mid) / t_scale, (t_max - t_mid) / t_scale),
        (float(np.log(10.0) - lw_ref), float(np.log(250.0) - lw_ref)),
        (-2.0, 2.0),
    ]
    lo = np.array([b[0] for b in ubounds])
    hi = np.array([b[1] for b in ubounds])
    overall = None

    for dm in dip_multipliers:
        fn = lambda u, d=dm: solve_for_dm(u, d, detail=False)
        grid = []
        for w0 in [15.0, 30.0, 55.0, 95.0, 150.0, 220.0]:
            n_t = max(10, int(np.ceil((t_max - t_min) / max(15.0, w0 / 2.0))))
            for t0 in np.linspace(t_min, t_max, n_t):
                for dl in [-1.5, -0.75, 0.0, 0.75, 1.5]:
                    u0 = pack(t0, np.log(w0), dl)
                    grid.append((fn(u0), u0))
        grid.sort(key=lambda pair: pair[0])
        best = grid[0]
        # Diverse seed selection to avoid spending all refinements in one basin.
        seeds = []
        for val, u0 in grid:
            if any(np.linalg.norm(u0 - s0) < 0.35 for s0 in seeds):
                continue
            seeds.append(u0)
            if len(seeds) >= top_k_seeds:
                break
        for u0 in seeds:
            r1 = minimize(
                fn, u0, method='Nelder-Mead',
                options={'maxiter': 400, 'xatol': 1e-4, 'fatol': 1e-4,
                         'initial_simplex': np.vstack([u0, u0 + np.diag([0.4, 0.3, 0.4])])},
            )
            c1 = np.clip(r1.x, lo, hi)
            v1 = fn(c1)
            if v1 < best[0]:
                best = (float(v1), c1.copy())
            r2 = minimize(
                fn, c1, method='Powell', bounds=ubounds,
                options={'maxiter': 150, 'ftol': 1e-8, 'xtol': 1e-6},
            )
            if r2.fun < best[0]:
                best = (float(r2.fun), r2.x.copy())
        cand = solve_for_dm(best[1], dm, detail=True)
        if cand is not None and (overall is None or cand['chi2'] < overall['chi2']):
            overall = cand
    assert overall is not None and np.isfinite(overall['chi2'])
    return overall
