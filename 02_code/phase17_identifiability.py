"""Phase 17 conditional visit-balanced trend-baseline identifiability veto.

Addresses the root cause discovered in the locked Phase 16 failure
(`3096079956177547008/r4_point`): real stars (e.g. SOLARLIKE variables) can
exhibit smooth low-order brightness drifts in G that an unblended/blended
point-lens model with a constant baseline cannot absorb (mag >= 1), causing
the joint G+AL point-lens fit to be pulled away from the astrometric lensing
signal while Ellis absorbs the stellar dimming drift via its demagnification
wings.

Also separates the interior rectilinear-motion limit (`piE == 0`) from true
artificial parameter caps (`tE` at bounds, `|u0|` at upper/lower bound, `piE`
at upper cap, `thetaE` at cap, `t0` at window edge) purely as diagnostic
metadata rather than a blunt boundary veto.

Design invariants:
  - Strictly cascades from locked Phase 16 (`never promotes` any rejection).
  - Zero truth labels or truth parameters enter any fit.
  - All AGIS G photometry is conditioned on; each of the 5 visit folds accepts
    ONLY training-fold AL values. Held-out AL never enters grid ranking, warm
    starting, optimization, or linear nuisance regression.
  - Same equal-visit proxy weighting (`sqrt(n_transits_in_visit)`) and same
    strict positivity rule (`visit_gap > EPS` and `delete_best_gap > EPS`) as
    Phase 16, with zero newly tuned numerical thresholds.
  - Errors, missing folds, and rank-deficient folds never pass silently.
"""
from copy import copy
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import dev_fit as F
import phase8_detector as P8
import phase13_detector as P13
import phase13b_detector as P13B
import phase16_identifiability as P16

EPS = P16.EPS
TREND_DEG = 2  # b0 + b1*tn + b2*tn^2 smooth stellar G baseline
SEED_PIES = (0.05, 1.0)
GRID_DURS = (7.0, 15.0, 30.0, 60.0, 110.0, 200.0, 350.0, 700.0, 1500.0)
GRID_IMPS = (0.1, 0.4, 1.0, 2.0)
GRID_FRAC = 0.7


def classify_point_bound(row, tmin, tmax, te_min=5.0, te_max=P13.TE_MAX,
                         u0_min=0.02, u0_max=3.0, pie_max=P13.PIE_MAX,
                         thmax=P13.THMAX, tol=1e-5):
    """Separate rectilinear `piE == 0` limit from artificial caps and edges.

    Returns a dict of explicit booleans so `piE == 0` (no parallax) is never
    conflated with an optimization or parameter-space cap failure.
    """
    t0 = float(row['t0'])
    tE = float(row['tE'])
    u0 = abs(float(row['u0']))
    piE = float(row['piE'])
    th = float(row['thetaE'])
    t0_edge = bool(np.isclose(t0, tmin, atol=1e-4) or np.isclose(t0, tmax, atol=1e-4))
    te_cap = bool(
        np.isclose(np.log(max(tE, 1e-12)), np.log(te_min), atol=tol)
        or np.isclose(np.log(max(tE, 1e-12)), np.log(te_max), atol=tol)
    )
    u0_lo = bool(np.isclose(np.log(max(u0, 1e-12)), np.log(u0_min), atol=tol))
    u0_hi = bool(np.isclose(np.log(max(u0, 1e-12)), np.log(u0_max), atol=tol))
    pie_zero = bool(np.isclose(piE, 0.0, atol=tol))
    pie_hi = bool(np.isclose(piE, pie_max, atol=tol))
    th_hi = bool(th > thmax - tol)
    artificial_cap = bool(te_cap or u0_lo or u0_hi or pie_hi or th_hi)
    return dict(
        t0_edge=t0_edge,
        te_cap=te_cap,
        u0_lo=u0_lo,
        u0_hi=u0_hi,
        pie_zero_limit=pie_zero,
        pie_hi_cap=pie_hi,
        theta_hi_cap=th_hi,
        artificial_cap=artificial_cap,
    )


def _trend_basis(tp, deg=TREND_DEG):
    t_mid = float(np.mean(tp))
    half_span = max(0.5 * float(np.max(tp) - np.min(tp)), 1.0)
    tn = (np.asarray(tp, dtype=float) - t_mid) / half_span
    return np.vander(tn, deg + 1, increasing=True)[:, 1:]  # [tn, tn^2, ...]


def fit_point_trend_fold(tr, fq, train_al, mask=None, warm=None, deg=TREND_DEG,
                         thmax=P13.THMAX, pie_max=P13.PIE_MAX, max_nfev=140):
    """Fit ordinary point lens + smooth polynomial G baseline on all-G + train-AL.

    Only training-fold AL values enter the objective, grid ranking, linear
    astrometric projection, and thetaE estimation.
    """
    tw = np.asarray(train_al, dtype=float)
    if tw.shape != (len(tr.ta),):
        raise ValueError('training AL length mismatch')
    if not (np.isfinite(fq).all() and np.isfinite(tw).all()):
        raise ValueError('nonfinite input in fit_point_trend_fold')

    poly_tail = _trend_basis(tr.tp, deg=deg)
    xf = np.asarray(fq, dtype=float) / tr.sf
    ya = tr.pro(tw / tr.sw)
    tmin, tmax = float(tr.tp.min()), float(tr.tp.max())
    lo = np.array([tmin, np.log(5.0), np.log(0.02), -8.0 * np.pi, 0.0, 0.2], dtype=float)
    hi = np.array([tmax, np.log(P13.TE_MAX), np.log(3.0), 8.0 * np.pi, float(pie_max), 1.0], dtype=float)
    model = F.MODELS['point']

    def calc(par, sgn, detail=False):
        _, _, u = F.track(tr.tp, tr.e, tr.n, par[:5], sgn)
        mag, _ = model(u)
        bm = 1.0 + par[5] * (mag - 1.0)
        M = np.column_stack([bm, poly_tail]) / tr.sf[:, None]
        gcoef = np.linalg.lstsq(M, xf, rcond=None)[0]
        if gcoef[0] < 0.0:
            gcoef = np.r_[0.0, np.linalg.lstsq(M[:, 1:], xf, rcond=None)[0]]
        rg = xf - M @ gcoef
        ue, un, u_a = F.track(tr.ta, tr.ae, tr.an, par[:5], sgn)
        ma, sc = model(u_a)
        wt = par[5] * ma / (1.0 - par[5] + par[5] * ma)
        k = tr.pro(sc * (ue * tr.s + un * tr.c) * wt / tr.sw)
        th = float(np.clip((k @ ya) / max(float(k @ k), 1e-20), 0.0, thmax))
        ra = ya - th * k
        if detail:
            shift = th * sc * (ue * tr.s + un * tr.c) * wt
            pos = np.linalg.lstsq(tr.Xw, (tw - shift) / tr.sw, rcond=None)[0]
            return np.r_[rg, ra], gcoef, th, pos, float(rg @ rg), float(ra @ ra)
        return np.r_[rg, ra]

    starts = []
    if warm is not None:
        for pref in ('point_', 'ellis_'):
            key_t0 = pref + 't0'
            if key_t0 in warm and np.isfinite(warm[key_t0]):
                sg = float(np.sign(warm[pref + 'u0']) or 1.0)
                tE0 = max(float(warm[pref + 'tE']), 5.0)
                u00 = max(abs(float(warm[pref + 'u0'])), 0.02)
                phi0 = float(warm[pref + 'phi'])
                pie0 = float(warm[pref + 'piE'])
                frac0 = float(np.clip(warm.get(pref + 'frac', 0.8), 0.2, 1.0))
                for pie in (pie0, *SEED_PIES):
                    starts.append((sg, np.array([
                        float(warm[key_t0]), np.log(tE0), np.log(u00),
                        phi0, float(np.clip(pie, 0.0, pie_max)), frac0,
                    ], dtype=float)))

    # Deterministic AL-only rectilinear multi-start so G variability never blinds
    # the optimizer to AL-supported point-lens trajectories.
    grid = np.array([
        (t, np.log(te), np.log(b))
        for te in GRID_DURS
        for t in np.linspace(tmin, tmax, max(8, int(np.ceil((tmax - tmin) / max(12.0, te / 2.0))) + 1))
        for b in GRID_IMPS
    ], dtype=float)
    t0g, ltg, lug = grid.T
    teg = np.exp(ltg)
    bg = np.exp(lug)
    qa = (tr.ta[None, :] - t0g[:, None]) / teg[:, None]
    ma, sc = model(np.hypot(qa, bg[:, None]))
    wt = GRID_FRAC * ma / (1.0 - GRID_FRAC + GRID_FRAC * ma)
    ya2 = float(ya @ ya)
    ent = []
    for sgn in (-1.0, 1.0):
        V1 = sc * (qa * tr.s + sgn * bg[:, None] * tr.c) * wt / tr.sw
        V2 = sc * (qa * tr.c - sgn * bg[:, None] * tr.s) * wt / tr.sw
        V1 -= V1 @ tr.U @ tr.U.T
        V2 -= V2 @ tr.U @ tr.U.T
        m11 = np.sum(V1 * V1, axis=1)
        m22 = np.sum(V2 * V2, axis=1)
        m12 = np.sum(V1 * V2, axis=1)
        det = np.maximum(m11 * m22 - m12 * m12, 1e-20)
        v1 = V1 @ ya
        v2 = V2 @ ya
        b1 = (m22 * v1 - m12 * v2) / det
        b2 = (m11 * v2 - m12 * v1) / det
        th = np.hypot(b1, b2)
        rate = np.minimum(1.0, thmax / np.maximum(th, 1e-20))
        b1 *= rate
        b2 *= rate
        sc_al = ya2 - 2.0 * (b1 * v1 + b2 * v2) + b1 * b1 * m11 + 2.0 * b1 * b2 * m12 + b2 * b2 * m22
        ang = np.arctan2(b2, b1)
        for ix in np.argsort(sc_al)[:10]:
            ent.append((float(sc_al[ix]), int(ix), sgn, float(ang[ix])))
    ent.sort()
    chosen = []
    for _, ix, sgn, ang in ent:
        tt, ltt, luu = grid[ix]
        if any(
            abs(tt - z[0]) < max(10.0, 0.25 * np.exp(ltt))
            and abs(ltt - z[1]) < 0.4
            and sgn == sy
            for sy, z in chosen
        ):
            continue
        chosen.append((sgn, (tt, ltt, luu)))
        starts.append((sgn, np.array([tt, ltt, luu, ang, 0.5, GRID_FRAC], dtype=float)))
        if len(chosen) >= 4:
            break

    best = None
    n_conv = 0
    for sgn, x0 in starts:
        init = np.clip(x0, lo + 1e-7, hi - 1e-7)
        rr = calc(init, sgn)
        v0 = float(rr @ rr)
        if best is None or v0 < best[0]:
            best = (v0, sgn, init.copy(), True)
        res = least_squares(
            lambda z: calc(z, sgn),
            init,
            bounds=(lo, hi),
            x_scale=[100.0, 1.0, 1.0, 1.0, 0.3, 0.3],
            max_nfev=max_nfev,
            ftol=1e-6,
            xtol=1e-6,
            gtol=1e-6,
        )
        n_conv += int(res.success)
        v = float(res.fun @ res.fun)
        if v < best[0]:
            best = (v, sgn, res.x.copy(), bool(res.success))

    chi, sgn, x, ok = best
    res, gcoef, th, pos, g_chi2, al_chi2 = calc(x, sgn, detail=True)
    if not (np.isfinite(chi) and np.isfinite(th) and np.isfinite(pos).all()):
        raise ValueError('nonfinite point_trend fold fit')
    info = dict(
        chi2=float(chi),
        g_chi2=float(g_chi2),
        al_chi2=float(al_chi2),
        t0=float(x[0]),
        tE=float(np.exp(x[1])),
        u0=float(sgn * np.exp(x[2])),
        phi=float(x[3]),
        piE=float(x[4]),
        frac=float(x[5]),
        thetaE=float(th),
        base_flux=float(gcoef[0]),
        n_starts=int(len(starts)),
        n_converged=int(n_conv),
        success=bool(ok),
        **{f'g_trend{i + 1}': float(gcoef[i + 1]) for i in range(deg)},
        **{f'pos{i}': float(v) for i, v in enumerate(pos)},
    )
    info.update(classify_point_bound(info, tmin, tmax, pie_max=pie_max, thmax=thmax))
    return info, pos


def trend_fold_prediction(qs, tr, fq, train_al, mask, warm=None, deg=TREND_DEG):
    """Return held-out AL predictions for point_trend using only training AL."""
    mask = np.asarray(mask, dtype=bool)
    info, pos = fit_point_trend_fold(tr, fq, train_al, mask=mask, warm=warm, deg=deg)
    shift = P8.model_shift(qs, {f'point_{k}': v for k, v in info.items()}, 'point')
    pred = qs.X[~mask] @ pos + shift[~mask]
    if not np.isfinite(pred).all():
        raise ValueError('nonfinite point_trend held-out prediction')
    return pred, info


def score_trend_tab(tab, eps=EPS):
    """Equal-visit gap and single-best-visit deletion against P16 Ellis."""
    if tab is None or len(tab) == 0:
        raise ValueError('empty prediction table')
    req = {'visit', 'point_trend_sq_pull', 'ellis_sq_pull'}
    if not req.issubset(tab.columns):
        raise ValueError(f'missing columns: {sorted(req - set(tab.columns))}')
    if not np.isfinite(tab[['point_trend_sq_pull', 'ellis_sq_pull']].to_numpy()).all():
        raise ValueError('nonfinite squared pull')
    z = tab.assign(gap=tab['point_trend_sq_pull'] - tab['ellis_sq_pull']).groupby('visit').gap.mean()
    if len(z) < 3:
        raise ValueError('insufficient visits')
    g = float(z.sum())
    worst = float(g - z.max())
    passed = bool(g > eps and worst > eps)
    return dict(
        point_trend_visit_gap=g,
        point_trend_delete_best_gap=worst,
        point_trend_positive_visits=int((z > 0).sum()),
        point_trend_negative_visits=int((z < 0).sum()),
        point_trend_transit_gap=float((tab['point_trend_sq_pull'] - tab['ellis_sq_pull']).sum()),
        identified=passed,
    )


def conditional_compare_trend(qs, c, fq, wq, p16_tab, p16_pars, deg=TREND_DEG):
    """Run training-AL-only 5-fold point_trend comparison reusing P16's Ellis folds."""
    group = P8.visits(qs.a)
    uniq = np.sort(np.unique(group))
    nf = min(P13.CV_FOLDS, len(uniq))
    if nf < 3:
        raise ValueError('insufficient visits')
    if p16_tab is None or p16_pars is None or len(p16_pars) != nf or set(p16_pars.fold.astype(int)) != set(range(nf)):
        raise ValueError('invalid or incomplete P16 fold evidence')
    if len(p16_tab) != len(qs.a) or not p16_tab.transit_id.is_unique:
        raise ValueError('invalid P16 prediction table')

    gidx = np.searchsorted(uniq, group)
    raw = qs.sw.copy()
    q = copy(qs)
    q.sw = raw * P16.visit_weights(group)

    order = q.a.transit_id.astype(str)
    tab = p16_tab.copy()
    tab['transit_id'] = tab['transit_id'].astype(str)
    tab = tab.set_index('transit_id').loc[order].copy()
    tab['point_trend_pred_al'] = np.nan
    params = []

    tmin, tmax = float(q.tp.min()), float(q.tp.max())
    for k in range(nf):
        mask = gidx % nf != k
        tr = P13B.training_geometry(q, mask)
        if tr is None:
            raise ValueError(f'rank-deficient fold {k}')
        warm = p16_pars[p16_pars.fold.astype(int).eq(k)].iloc[0].to_dict()
        pred, info = trend_fold_prediction(q, tr, fq, np.asarray(wq)[mask].copy(), mask, warm=warm, deg=deg)
        tab.loc[order[~mask], 'point_trend_pred_al'] = pred
        # Diagnostic classification of the inherited P16 point fit (without conflating piE==0 with caps).
        p16_pt_row = {
            't0': warm['point_t0'], 'tE': warm['point_tE'], 'u0': warm['point_u0'],
            'piE': warm['point_piE'], 'thetaE': warm['point_thetaE'],
        }
        p16_cls = classify_point_bound(p16_pt_row, tmin, tmax)
        params.append(dict(
            fold=int(k),
            n_train=int(mask.sum()),
            n_test=int((~mask).sum()),
            p16_point_pie_zero=p16_cls['pie_zero_limit'],
            p16_point_artificial_cap=p16_cls['artificial_cap'],
            p16_point_t0_edge=p16_cls['t0_edge'],
            **{f'pt_trend_{m}': v for m, v in info.items()},
        ))

    tab['point_trend_sq_pull'] = ((tab['observed_al'] - tab['point_trend_pred_al']) / raw) ** 2
    tab = tab.reset_index()
    if not np.isfinite(tab.select_dtypes('number').to_numpy()).all():
        raise ValueError('nonfinite values in P17 prediction table')
    z = score_trend_tab(tab)
    pt_df = pd.DataFrame(params)
    z['n_folds_pie_zero'] = int(pt_df['pt_trend_pie_zero_limit'].sum())
    z['n_folds_artificial_cap'] = int(pt_df['pt_trend_artificial_cap'].sum())
    z['p16_n_folds_pie_zero'] = int(pt_df['p16_point_pie_zero'].sum())
    z['p16_n_folds_artificial_cap'] = int(pt_df['p16_point_artificial_cap'].sum())
    return z, tab, pt_df


def veto(s, sid, c, f, ccd_shift, dat, baseline, evidence=None, p16_tab=None, p16_pars=None):
    """Strict P16-only cascade; ambiguity is neither a candidate nor an error."""
    res = dict(p17_screened=False, p17_status='not_p16_screened')
    if not baseline.get('p16_screened', False):
        if baseline.get('p16_status') in ('error', 'unevaluable'):
            res['p17_status'] = baseline['p16_status']
        return res
    try:
        ep = Path(evidence) if evidence is not None else None
        if p16_tab is None and ep is not None and (ep / 'p16_cv_predictions.csv').is_file():
            p16_tab = pd.read_csv(ep / 'p16_cv_predictions.csv', dtype={'transit_id': str})
        if p16_pars is None and ep is not None and (ep / 'p16_fold_parameters.csv').is_file():
            p16_pars = pd.read_csv(ep / 'p16_fold_parameters.csv')
        if p16_tab is None or p16_pars is None:
            return dict(p17_screened=False, p17_status='unevaluable', p17_error='missing P16 fold tables')

        p, a = P8.quality_tables(s, c)
        with tempfile.TemporaryDirectory(prefix='phase17-') as tmp:
            qs = P8.create_subset(tmp, 'agis', sid, p, a, 25)
            if qs is None:
                return dict(p17_screened=False, p17_status='unevaluable')
            fq = P8.match(f, s.p.transit_id, qs.p.transit_id)
            wq = qs.wa + P8.convert_shift(c, ccd_shift, qs.a.transit_id, agis=True)
            z, tab, params = conditional_compare_trend(qs, c, fq, wq, p16_tab, p16_pars)
            if ep is not None:
                ep.mkdir(parents=True, exist_ok=True)
                tab.to_csv(ep / 'p17_cv_predictions.csv', index=False)
                params.to_csv(ep / 'p17_fold_parameters.csv', index=False)
                tab.assign(
                    point_gap=tab.point_sq_pull - tab.ellis_sq_pull,
                    tied_gap=tab.tied_sq_pull - tab.ellis_sq_pull,
                    point_trend_gap=tab.point_trend_sq_pull - tab.ellis_sq_pull,
                ).groupby('visit')[['point_gap', 'tied_gap', 'point_trend_gap']].mean().to_csv(
                    ep / 'p17_visit_gaps.csv'
                )
            res.update(
                {f'p17_{k}': v for k, v in z.items()},
                p17_screened=bool(z['identified']),
                p17_status='identified' if z['identified'] else 'ambiguous',
            )
    except Exception as exc:
        res.update(p17_screened=False, p17_status='error', p17_error=repr(exc))
    finally:
        F.D = dat
    return res
