"""Phase 12 candidate competitors and leverage-aware visit-ablation diagnostics.

Exploratory/development library targeting the three surviving Phase 11 nuisance modes:
  1. `scan_correlated` -> `scan_harmonic_fit` (2nd and 3rd AL scan-angle harmonics + 2nd G harmonic).
  2. `visit_artifact` -> `lovo_leverage_screen` (multi-criterion leave-one-visit-out refit).
  3. `multivisit_confound` -> `smooth_decoupled_fit` (Gaussian bump + optional symmetric dips +
     delayed AL centroid) and `channel_timing_coherence` (G-only vs AL-only peak offset diagnostic).

This module does NOT modify any frozen Phase 1-11 detector or threshold. Any gate built from
these functions must be frozen and hashed in a Phase 12 protocol BEFORE prospective scoring.
"""
import tempfile
import numpy as np
import pandas as pd
from scipy.optimize import minimize
import dev_fit as F
import phase8_detector as P8


def _bic(chi2, k_params, n_obs):
    return float(chi2 + k_params * np.log(max(n_obs, 1)))


def scan_harmonic_fit(s, c, f, w, k_al=2, wide_ellis_chi2=None):
    """Fit a 2nd-harmonic G + k_al-harmonic AL Gaussian-enveloped scan-angle model.

    Parameter count: t0, log(width) [2] + G base/cos/sin [3] + AL cos/sin [2] +
    astrometric null linear terms [5] = 12 parameters.
    """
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

    base = np.ones(len(f)) / s.sf
    fy = f / s.sf
    wy = w / s.sw
    pro = s.pro(wy)

    def solve(x, details=False):
        t0, log_w = x[0], x[1]
        width = np.exp(log_w)
        gp = np.exp(-0.5 * ((s.tp - t0) / width) ** 2)
        acp = np.exp(-0.5 * ((t - t0) / width) ** 2) * quality
        G = np.column_stack([base, gp * gc / s.sf, gp * gs / s.sf])
        b = np.linalg.lstsq(G, fy, rcond=None)[0]
        gpred = G @ b
        gchi = float(np.sum((fy - gpred) ** 2))
        al = np.column_stack([
            np.bincount(idx, weights=wt * acp * ac, minlength=len(den)) / den,
            np.bincount(idx, weights=wt * acp * as_, minlength=len(den)) / den,
        ])
        M = al / s.sw[:, None]
        Q = M - s.U @ (s.U.T @ M)
        z = np.linalg.lstsq(Q, pro, rcond=None)[0]
        r = pro - Q @ z
        achi = float(r @ r)
        chi2 = gchi + achi
        if not details:
            return chi2
        shift = al @ z
        v = s.X @ np.linalg.lstsq(s.Xw, (w - shift) / s.sw, rcond=None)[0] + shift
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
            pred_AL=v,
        )
        if wide_ellis_chi2 is not None:
            ellis_bic = _bic(wide_ellis_chi2, 13, n_obs)
            out['scan_minus_ellis'] = float(chi2 - wide_ellis_chi2)
            out['bic_minus_ellis'] = float(out['bic'] - ellis_bic)
        return out

    lo, hi = float(s.tp.min()), float(s.tp.max())
    bounds = [(lo, hi), (np.log(15.0), np.log(400.0))]
    grid = [
        (solve([t0, np.log(w0)]), np.array([t0, np.log(w0)]))
        for w0 in [30.0, 60.0, 120.0, 240.0, 400.0]
        for t0 in np.linspace(lo, hi, 40)
    ]
    grid.sort(key=lambda pair: pair[0])
    best = grid[0]
    for _, x0 in grid[:6]:
        res = minimize(
            solve, x0, method='Powell', bounds=bounds,
            options={'maxiter': 100, 'ftol': 1e-8, 'xtol': 1e-7},
        )
        if res.fun < best[0]:
            best = (float(res.fun), res.x.copy())
    return solve(best[1], details=True)


def smooth_decoupled_fit(s, f, w, wide_ellis_chi2=None, dip_multipliers=(1.5, 2.0)):
    """Fit a smooth Gaussian central bump + optional symmetric side dips + delayed AL centroid.

    Extends `phase11_smooth_diagnostic.fit` to check relative delays in [-2.0, +2.0] widths
    and symmetric dip positions at `dip_multipliers * width` to test `multivisit_confound` shapes.
    Parameter count: t0, log(width), delay [3] + G base + active bump/dip [1..3] +
    AL E/N [2] + astrometric null [5] = 11..13 parameters (<= wide Ellis's 13).
    """
    phot_t = s.tp
    ast_t = s.ta
    xf = f / s.sf
    yw = w / s.sw
    ya = s.pro(yw)
    base = np.ones(len(phot_t)) / s.sf
    t_min, t_max = float(phot_t.min()), float(phot_t.max())

    def solve_for_dm(x, dm, detail=False):
        t0, log_w, rel_delay = x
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

    bounds = [(t_min, t_max), (np.log(10.0), np.log(250.0)), (-2.0, 2.0)]
    overall = None
    for dm in dip_multipliers:
        fn = lambda x, d=dm: solve_for_dm(x, d, detail=False)
        grid = [
            (fn([t0, np.log(w0), dl]), np.array([t0, np.log(w0), dl]))
            for w0 in [15.0, 35.0, 75.0, 150.0, 250.0]
            for t0 in np.linspace(t_min, t_max, max(8, int(np.ceil((t_max - t_min) / max(15.0, w0 / 2.0)))))
            for dl in [-1.5, -0.75, 0.0, 0.75, 1.5]
        ]
        grid.sort(key=lambda pair: pair[0])
        best = grid[0]
        for _, x0 in grid[:4]:
            res = minimize(
                fn, x0, method='Powell', bounds=bounds,
                options={'maxiter': 80, 'ftol': 1e-7, 'xtol': 1e-6},
            )
            if res.fun < best[0]:
                best = (float(res.fun), res.x.copy())
        cand = solve_for_dm(best[1], dm, detail=True)
        if cand is not None and (overall is None or cand['chi2'] < overall['chi2']):
            overall = cand
    assert overall is not None and np.isfinite(overall['chi2'])
    return overall


def nominate_leverage_visits(cond_pred, agis_ev=None, max_candidates=6):
    """Select a deterministic, deduplicated list of candidate influential visits.

    Returns (visit_ids, reasons_dict) where `reasons_dict[visit]` lists why the visit
    was nominated:
      - `cf_top_gain`: largest cross-fit (null - ellis) gain (Phase 10 rule).
      - `cf_abs_gain`: largest cross-fit |null - ellis| gain (catches high-leverage saboteurs).
      - `cf_top_ellis_pull`: largest cross-fit ellis_sq_pull (outlier under Ellis prediction).
      - `is_top_gap`: largest in-sample (point - ellis) gap (if `agis_ev` provided).
      - `is_top_ellis_chi2`: largest in-sample Ellis residual chi2 (if `agis_ev` provided).
      - `is_top_al_resid`: largest in-sample AL Ellis residual chi2 (if `agis_ev` provided).
    """
    assert cond_pred.transit_id.is_unique and len(cond_pred) > 0
    assert np.isfinite(cond_pred[['null_sq_pull', 'ellis_sq_pull', 'point_sq_pull']].to_numpy()).all()

    cp = cond_pred.copy()
    cp['gain'] = cp['null_sq_pull'] - cp['ellis_sq_pull']
    by_v = cp.groupby('visit', sort=True).agg(
        gain=('gain', 'sum'),
        ellis_pull=('ellis_sq_pull', 'sum'),
    )
    by_v['abs_gain'] = by_v['gain'].abs()

    picks = [
        ('cf_top_gain', int(by_v['gain'].idxmax())),
        ('cf_abs_gain', int(by_v['abs_gain'].idxmax())),
        ('cf_top_ellis_pull', int(by_v['ellis_pull'].idxmax())),
    ]

    if agis_ev is not None and len(agis_ev) > 0:
        ev = agis_ev.copy()
        if 'visit' not in ev.columns:
            raise ValueError('agis_ev must contain a visit column')
        ev_v = ev.groupby('visit', sort=True).agg(
            gap=('gap', 'sum'),
            g_e=('g_e', 'sum'),
            al_e=('al_e', 'sum'),
        )
        ev_v['tot_e'] = ev_v['g_e'] + ev_v['al_e']
        picks.extend([
            ('is_top_gap', int(ev_v['gap'].idxmax())),
            ('is_top_ellis_chi2', int(ev_v['tot_e'].idxmax())),
            ('is_top_al_resid', int(ev_v['al_e'].idxmax())),
        ])

    ordered = []
    reasons = {}
    for label, v in picks:
        if v not in reasons:
            if len(ordered) >= max_candidates:
                continue
            ordered.append(v)
            reasons[v] = []
        reasons[v].append(label)
    return ordered, reasons


def lovo_leverage_screen(s, sid, f, c, shift, dat, cond_pred, agis_ev=None, max_candidates=6, delta_min=15.0, imp_min=25.0):
    """Run full AGIS-subset refits removing each nominated high-leverage visit.

    Passes (`lovo_pass=True`) only if at least one subset refit was evaluable and EVERY
    evaluable single-visit removal maintains `delta >= delta_min` and
    `ellis_improvement >= imp_min`. Any unevaluable candidate is recorded separately.
    """
    visits, reasons = nominate_leverage_visits(cond_pred, agis_ev=agis_ev, max_candidates=max_candidates)
    p, a = P8.quality_tables(s, c)
    group = P8.visits(a)
    fq = P8.match(f, s.p.transit_id, p.transit_id)
    wq = a.w.to_numpy() + P8.convert_shift(c, shift, a.transit_id, agis=True)

    details = []
    try:
        with tempfile.TemporaryDirectory(prefix='phase12-lovo-') as tmp:
            for v in visits:
                keep = group != v
                ids = set(a.transit_id[keep])
                ss = P8.create_subset(
                    tmp, f'drop_v{v}', sid,
                    p[p.transit_id.isin(ids)], a[keep], 25,
                )
                if ss is None:
                    details.append(dict(
                        visit=int(v), reasons=';'.join(reasons[v]),
                        status='subset_unavailable', removed_n=int((~keep).sum()),
                        remaining_n=int(keep.sum()), delta=np.nan, ellis_improvement=np.nan,
                        passed=False,
                    ))
                    continue
                q = P8.fit_subset(
                    ss,
                    P8.match(fq, p.transit_id, ss.p.transit_id),
                    P8.match(wq, a.transit_id, ss.a.transit_id),
                )
                dval = float(q['delta'])
                ival = float(q['ellis_improvement'])
                ok = bool(np.isfinite(dval) and np.isfinite(ival) and dval >= delta_min and ival >= imp_min)
                details.append(dict(
                    visit=int(v), reasons=';'.join(reasons[v]),
                    status='evaluated', removed_n=int((~keep).sum()),
                    remaining_n=int(keep.sum()), delta=dval, ellis_improvement=ival,
                    passed=ok,
                ))
    finally:
        F.D = dat

    eval_rows = [r for r in details if r['status'] == 'evaluated' and np.isfinite(r['delta']) and np.isfinite(r['ellis_improvement'])]
    if not eval_rows:
        return dict(
            lovo_status='unevaluable',
            lovo_pass=False,
            lovo_n_candidates=len(visits),
            lovo_n_evaluated=0,
            lovo_min_delta=np.nan,
            lovo_min_improvement=np.nan,
            lovo_worst_visit=None,
            lovo_worst_reasons='',
            details=details,
        )

    worst_d = min(eval_rows, key=lambda r: (r['delta'], r['ellis_improvement']))
    worst_i = min(eval_rows, key=lambda r: (r['ellis_improvement'], r['delta']))
    lovo_pass = all(r['passed'] for r in eval_rows)
    return dict(
        lovo_status='evaluated',
        lovo_pass=bool(lovo_pass),
        lovo_n_candidates=len(visits),
        lovo_n_evaluated=len(eval_rows),
        lovo_min_delta=float(worst_d['delta']),
        lovo_min_improvement=float(worst_i['ellis_improvement']),
        lovo_worst_visit=int(worst_d['visit']),
        lovo_worst_reasons=str(worst_d['reasons']),
        details=details,
    )


def nominate_l2vo_pairs(cond_pred, agis_ev=None, max_visits=4):
    """Build deterministic visit pairs from top nominated high-leverage visits.

    Selects up to `max_visits` distinct visits from `nominate_leverage_visits` (so
    `max_visits=4` produces at most 6 unordered pairs). If all criteria unanimously
    nominate a single visit and at least two visits exist in `cond_pred`, appends
    the runner-up visit ranked by descending cross-fit `ellis_sq_pull` (ties broken
    by ascending visit ID) tagged `cf_runnerup_ellis_pull`, avoiding silent L2VO bypass.
    Returns `(pairs, reasons_dict)` where each pair is `(min_visit, max_visit)`.
    """
    from itertools import combinations
    visits, reasons = nominate_leverage_visits(cond_pred, agis_ev=agis_ev, max_candidates=max_visits)
    if len(visits) == 1:
        by_pull = cond_pred.groupby('visit', sort=True)['ellis_sq_pull'].sum()
        candidates = [( -float(val), int(v)) for v, val in by_pull.items() if int(v) != visits[0]]
        if candidates:
            candidates.sort()
            runner_up = candidates[0][1]
            visits.append(runner_up)
            reasons[runner_up] = ['cf_runnerup_ellis_pull']
    pairs = []
    seen = set()
    for v1, v2 in combinations(visits, 2):
        key = (min(int(v1), int(v2)), max(int(v1), int(v2)))
        if key not in seen:
            seen.add(key)
            pairs.append(key)
    return pairs, reasons


def l2vo_leverage_screen(
    s, sid, f, c, shift, dat, cond_pred, agis_ev=None,
    max_visits=4, delta_min=15.0, imp_min=25.0,
):
    """Run full AGIS-subset refits removing each nominated pair of high-leverage visits.

    Passes (`l2vo_pass=True`) only if at least one pair refit is evaluable and EVERY
    evaluable pair removal preserves `delta >= delta_min` and `ellis_improvement >= imp_min`.
    Unevaluable subsets (<25 matched transits or rank <5) are counted separately and
    never silently treated as negatives.
    """
    pairs, reasons = nominate_l2vo_pairs(cond_pred, agis_ev=agis_ev, max_visits=max_visits)
    p, a = P8.quality_tables(s, c)
    group = P8.visits(a)
    fq = P8.match(f, s.p.transit_id, p.transit_id)
    wq = a.w.to_numpy() + P8.convert_shift(c, shift, a.transit_id, agis=True)

    details = []
    try:
        with tempfile.TemporaryDirectory(prefix='phase12-l2vo-') as tmp:
            for v1, v2 in pairs:
                keep = (group != v1) & (group != v2)
                ids = set(a.transit_id[keep])
                pair_reasons = f"{v1}:{'+'.join(reasons[v1])}|{v2}:{'+'.join(reasons[v2])}"
                ss = P8.create_subset(
                    tmp, f'drop_v{v1}_{v2}', sid,
                    p[p.transit_id.isin(ids)], a[keep], 25,
                )
                if ss is None:
                    details.append(dict(
                        visit1=int(v1), visit2=int(v2), reasons=pair_reasons,
                        status='subset_unavailable', removed_n=int((~keep).sum()),
                        remaining_n=int(keep.sum()), delta=np.nan, ellis_improvement=np.nan,
                        passed=False,
                    ))
                    continue
                q = P8.fit_subset(
                    ss,
                    P8.match(fq, p.transit_id, ss.p.transit_id),
                    P8.match(wq, a.transit_id, ss.a.transit_id),
                )
                dval = float(q['delta'])
                ival = float(q['ellis_improvement'])
                ok = bool(np.isfinite(dval) and np.isfinite(ival) and dval >= delta_min and ival >= imp_min)
                details.append(dict(
                    visit1=int(v1), visit2=int(v2), reasons=pair_reasons,
                    status='evaluated', removed_n=int((~keep).sum()),
                    remaining_n=int(keep.sum()), delta=dval, ellis_improvement=ival,
                    passed=ok,
                ))
    finally:
        F.D = dat

    eval_rows = [
        r for r in details
        if r['status'] == 'evaluated' and np.isfinite(r['delta']) and np.isfinite(r['ellis_improvement'])
    ]
    unavail = sum(1 for r in details if r['status'] != 'evaluated')
    if not eval_rows:
        return dict(
            l2vo_status='unevaluable',
            l2vo_pass=False,
            l2vo_n_pairs=len(pairs),
            l2vo_n_evaluated=0,
            l2vo_n_unavailable=unavail,
            l2vo_min_delta=np.nan,
            l2vo_min_improvement=np.nan,
            l2vo_worst_pair='',
            l2vo_worst_reasons='',
            details=details,
        )

    worst_d = min(eval_rows, key=lambda r: (r['delta'], r['ellis_improvement']))
    worst_i = min(eval_rows, key=lambda r: (r['ellis_improvement'], r['delta']))
    l2vo_pass = all(r['passed'] for r in eval_rows)
    return dict(
        l2vo_status='evaluated',
        l2vo_pass=bool(l2vo_pass),
        l2vo_n_pairs=len(pairs),
        l2vo_n_evaluated=len(eval_rows),
        l2vo_n_unavailable=unavail,
        l2vo_min_delta=float(worst_d['delta']),
        l2vo_min_improvement=float(worst_i['ellis_improvement']),
        l2vo_worst_pair=f"{worst_d['visit1']};{worst_d['visit2']}",
        l2vo_worst_reasons=str(worst_d['reasons']),
        details=details,
    )

