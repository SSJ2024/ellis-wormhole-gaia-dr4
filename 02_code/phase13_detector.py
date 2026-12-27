"""Locked Phase 13 sensitivity-improved detector (parallel to frozen Phases 1-12b).

Frozen on 27 December 2026 in `03_validation/phase13/PROTOCOL.md` BEFORE any F19-F24
blind holdout or F25-F32 real Gaia DR4 hunt acquisition or scoring.

Does NOT modify any frozen Phase 1-12b module, threshold, or flag. Key changes vs P12b:
  1. UltraWide fitter (`tE in [5, 3000] d`, `thetaE in [0, 100] mas`, `piE in [0, 3]`,
     warm-started refits, tighter convergence).
  2. Uses AGIS-selected `quality_absolute_pass` (`g_chi2/n <= 2, al_chi2/n <= 2`) instead
     of full-sample `absolute_pass` (avoids rejecting genuine events due to a single bad
     non-AGIS transit).
  3. Requires photometric support (`g_improvement >= 9` and `quality_g_improvement >= 9`)
     while dropping the brittle `al_improvement >= 9` and `delta_al >= -9` gates that
     discarded weak-AL 10^5-10^6 km wormholes.
  4. Replaces brittle 2-fold (`visit % 2`) cold CV with warm-started round-robin 5-fold
     visit CV (`cv5w_null_gap >= 9`, `cv5w_point_gap >= -9`), and removes the redundant
     `influence_ablation_pass` gate (strictly covered by `visit_pass + LOVO + L2VO`).
  5. Fixes unscaled Powell coordinates in `scan_harmonic_fit` (now normalized, Nelder-Mead
     -> Powell, `max_width = 600 d`) alongside fast vectorized scaled `smooth` (`max_width = 250 d`),
     both at `BIC >= 0.0`.
  6. Runs warm-started UltraWide `LOVO` (up to 6 visits) and `L2VO` (up to 4 visits / 6 pairs
     with `cf_runnerup_ellis_pull` fallback) at `delta >= 15.0, ellis_improvement >= 25.0`.
"""
import tempfile
import time
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import dev_fit as F
import phase8_detector as P8
from dip_veto import Dips
from phase6_orbit import Orbit
from prepare import matrix
import phase13_fitter as UW
import phase13_competitors as P13C

# Locked Phase 13 constants (must match 03_validation/phase13/PROTOCOL.md).
TE_MIN = UW.TE_MIN_UW
TE_MAX = UW.TE_MAX_UW
THMAX = UW.THMAX_UW
PIE_MAX = UW.PIE_MAX_UW
REFIT_DELTA_MIN = 15.0
REFIT_IMPROVEMENT_MIN = 25.0
ABS_REDUCED_CHI2_MAX = 2.0
G_IMPROVEMENT_MIN = 9.0
CV_FOLDS = 5
CV_NULL_GAP_MIN = 9.0
CV_POINT_GAP_MIN = -9.0
SCAN_HARMONICS = (2, 3)
SCAN_MAX_WIDTH = 600.0
SCAN_BIC_MIN = 0.0
SMOOTH_DIP_MULTIPLIERS = (1.5, 2.0)
SMOOTH_MAX_WIDTH = 250.0
SMOOTH_BIC_MIN = 0.0
LOVO_MAX_CANDIDATES = 6
L2VO_MAX_VISITS = 4


def _light_tr(qs, mask):
    a = qs.a.loc[mask].copy()
    if len(a) < 12 or np.linalg.matrix_rank(matrix(a)) < 5:
        return None
    X = matrix(a)
    sw = qs.sw[mask]
    Xw = X / sw[:, None]
    U = np.linalg.svd(Xw, full_matrices=False)[0]
    lo = np.r_[qs.lo, 0.2].copy()
    hi = np.r_[qs.hi, 1.0].copy()
    lo[1] = np.log(TE_MIN)
    hi[1] = np.log(TE_MAX)
    hi[4] = PIE_MAX
    return SimpleNamespace(
        p=qs.p, a=a, tp=qs.tp, ta=qs.ta[mask], e=qs.e, n=qs.n,
        ae=qs.ae[mask], an=qs.an[mask], s=qs.s[mask], c=qs.c[mask],
        sf=qs.sf, sw=sw, X=X, Xw=Xw, U=U, lo=lo, hi=hi,
        pro=lambda y, U=U: y - U @ (U.T @ y),
    )


def _fit_warm_uw(tr, f, w, full_q, thmax=THMAX, max_nfev=150):
    xf = f / tr.sf
    ya = tr.pro(w / tr.sw)
    out = {}
    for name in ['point', 'ellis']:
        model = F.MODELS[name]

        def calc(par, sign):
            x = par[:5]
            frac = par[5]
            _, _, u = F.track(tr.tp, tr.e, tr.n, x, sign)
            mag, _ = model(u)
            m = (1.0 + frac * (mag - 1.0)) / tr.sf
            f0 = (m @ xf) / max(m @ m, 1e-20)
            ue, un, u = F.track(tr.ta, tr.ae, tr.an, x, sign)
            ma, sc = model(u)
            weight = frac * ma / (1.0 - frac + frac * ma)
            v = sc * (ue * tr.s + un * tr.c) * weight / tr.sw
            k = tr.pro(v)
            theta = np.clip((k @ ya) / max(k @ k, 1e-20), 0.0, thmax)
            return np.r_[xf - m * f0, ya - k * theta]

        sg = float(np.sign(full_q[name + '_u0']) or 1.0)
        init = np.array([
            full_q[name + '_t0'], np.log(max(full_q[name + '_tE'], 1e-3)),
            np.log(max(abs(full_q[name + '_u0']), 1e-6)), full_q[name + '_phi'],
            full_q[name + '_piE'], full_q.get(name + '_frac', 1.0),
        ], dtype=float)
        init = np.clip(init, tr.lo + 1e-7, tr.hi - 1e-7)
        res = least_squares(
            lambda z: calc(z, sg), init, bounds=(tr.lo, tr.hi),
            max_nfev=max_nfev, x_scale=[100.0, 1.0, 1.0, 1.0, 0.3, 0.3],
            ftol=1e-6, xtol=1e-6, gtol=1e-6,
        )
        x = res.x
        ue, un, u = F.track(tr.ta, tr.ae, tr.an, x[:5], sg)
        ma, sc = model(u)
        weight = x[5] * ma / (1.0 - x[5] + x[5] * ma)
        v = sc * (ue * tr.s + un * tr.c) * weight / tr.sw
        k = tr.pro(v)
        theta = float(np.clip((k @ ya) / max(k @ k, 1e-20), 0.0, thmax))
        out[name] = dict(
            chi2=float(res.fun @ res.fun), t0=float(x[0]), tE=float(np.exp(x[1])),
            u0=float(sg * np.exp(x[2])), phi=float(x[3]), piE=float(x[4]),
            frac=float(x[5]), thetaE=theta,
        )
    return {f'{k}_{key}': v for k, r in out.items() for key, v in r.items()}


def kfold_conditional_cv(qs, fq, wq, group, full_q, n_folds=CV_FOLDS, thmax=THMAX):
    """Photometry-conditioned warm-started K-fold AL visit cross-fit."""
    uniq = np.sort(np.unique(group))
    vmap = {v: i for i, v in enumerate(uniq)}
    gidx = np.array([vmap[v] for v in group], dtype=int)
    nf = min(n_folds, len(uniq))
    if nf < 2:
        return None, None
    null_t = point_t = ellis_t = 0.0
    tabs = []
    for k in range(nf):
        mask = (gidx % nf) != k
        if len(np.unique(group[mask])) < 3 or (~mask).sum() == 0:
            return None, None
        tr = _light_tr(qs, mask)
        if tr is None:
            return None, None
        tw = wq[mask].copy()
        q = _fit_warm_uw(tr, fq.copy(), tw, full_q, thmax=thmax)
        tab = pd.DataFrame(dict(
            transit_id=qs.a.transit_id[~mask].to_numpy(),
            visit=group[~mask],
            fold=k,
        ))
        for name in ['null', 'point', 'ellis']:
            trshift = np.zeros(len(tr.a)) if name == 'null' else P8.model_shift(tr, q, name)
            shift = np.zeros(len(qs.a)) if name == 'null' else P8.model_shift(qs, q, name)
            co = np.linalg.lstsq(tr.Xw, (tw - trshift) / tr.sw, rcond=None)[0]
            pred = qs.X[~mask] @ co + shift[~mask]
            sq = ((wq[~mask] - pred) / qs.sw[~mask]) ** 2
            tab[name + '_sq_pull'] = sq
            if name == 'null':
                null_t += float(sq.sum())
            elif name == 'point':
                point_t += float(sq.sum())
            else:
                ellis_t += float(sq.sum())
        tabs.append(tab)
    t = pd.concat(tabs, ignore_index=True)
    assert len(t) == len(qs.a) and t.transit_id.is_unique
    return (
        dict(
            cv_folds=int(nf),
            null_chi2=null_t,
            point_chi2=point_t,
            ellis_chi2=ellis_t,
            null_gap=null_t - ellis_t,
            point_gap=point_t - ellis_t,
        ),
        t,
    )


def evaluate_p13_flags(
    uw_after_orbit, conv_pass, q_initial, q_abs_pass, g_ch_pass, visit_pass,
    cv_res, scan_results, smooth_res, lovo_res, l2vo_res,
):
    """Apply locked Phase 13 boolean gates cleanly, distinguishing unevaluable states."""
    pre_ok = bool(uw_after_orbit and conv_pass and q_initial and q_abs_pass and g_ch_pass and visit_pass)
    cv_ok = cv_res is not None and bool(
        np.isfinite(cv_res['null_gap']) and np.isfinite(cv_res['point_gap'])
        and cv_res['null_gap'] >= CV_NULL_GAP_MIN
        and cv_res['point_gap'] >= CV_POINT_GAP_MIN
    )
    scan_bics = [float(r['bic_minus_ellis']) for r in scan_results]
    assert len(scan_bics) == len(SCAN_HARMONICS) and np.isfinite(scan_bics).all()
    scan_best_bic = min(scan_bics)
    scan_ok = bool(scan_best_bic >= SCAN_BIC_MIN)
    smooth_bic = float(smooth_res['bic_minus_ellis'])
    assert np.isfinite(smooth_bic)
    smooth_ok = bool(smooth_bic >= SMOOTH_BIC_MIN)
    lovo_ok = lovo_res.get('lovo_status') == 'evaluated' and bool(lovo_res.get('lovo_pass', False))
    l2vo_ok = l2vo_res.get('l2vo_status') == 'evaluated' and bool(l2vo_res.get('l2vo_pass', False))
    uneval = (
        cv_res is None
        or lovo_res.get('lovo_status') != 'evaluated'
        or l2vo_res.get('l2vo_status') != 'evaluated'
    )
    status = 'unevaluable' if uneval else 'evaluated'
    screened = bool(pre_ok and (not uneval) and cv_ok and scan_ok and smooth_ok and lovo_ok and l2vo_ok)
    return dict(
        p13_status=status,
        p13_cv_pass=cv_ok,
        p13_scan_best_bic_minus_ellis=float(scan_best_bic),
        p13_scan_pass=scan_ok,
        p13_smooth_bic_minus_ellis=float(smooth_bic),
        p13_smooth_pass=smooth_ok,
        p13_lovo_pass=lovo_ok,
        p13_l2vo_pass=l2vo_ok,
        p13_screened=screened,
    )


def screen(s, sid, f, w, c, shift, dat, prev_old=None, prev_wide=None, evidence=None, uw_obj=None):
    """Run the full locked Phase 13 pipeline using exact cascade ordering."""
    t0 = time.monotonic()
    z = dict(
        p13_screened=False,
        p13_status='not_uw_flag',
        p13_uw_ellis_flag=False,
        p13_uw_robust_flag=False,
        p13_uw_final_flag=False,
        p13_uw_after_orbit=False,
        p13_conv_pass=False,
        p13_q_initial=False,
        p13_q_abs_pass=False,
        p13_g_ch_pass=False,
        p13_visit_pass=False,
        p13_cv_pass=False,
        p13_scan_pass=False,
        p13_smooth_pass=False,
        p13_lovo_pass=False,
        p13_l2vo_pass=False,
    )
    try:
        old = prev_old if prev_old is not None else s.compare(f, w, 'joint')
        ws = [prev_wide] if prev_wide is not None else None
        uw = uw_obj if uw_obj is not None else UW.UltraWide(s, te_max=TE_MAX, thmax=THMAX, pie_max=PIE_MAX)
        q = uw.compare(f, w, old=old, warm_starts=ws, max_nfev=160, n_seeds=3)
        z.update({f'p13_uw_{k}': v for k, v in q.items()})
        if not q['ellis_flag']:
            z['p13_seconds'] = float(time.monotonic() - t0)
            return z

        rob = UW.uw_robust(s, sid, f, w, q)
        z.update({f'p13_uw_{k}': v for k, v in rob.items()})
        if not rob['robust_flag']:
            z['p13_status'] = 'failed_robust'
            z['p13_seconds'] = float(time.monotonic() - t0)
            return z

        dname, dd = Dips(s).fit(f, w)
        dip = float(dd[dname])
        uw_final = bool(dip - q['ellis_chi2'] >= REFIT_DELTA_MIN)
        z.update(p13_dip_model=dname, p13_dip_chi2=dip, p13_uw_final_flag=uw_final)
        if not uw_final:
            z['p13_status'] = 'failed_dip'
            z['p13_seconds'] = float(time.monotonic() - t0)
            return z

        orb = float(Orbit(s).fit(f, w)['orbit_chi2'])
        uw_ao = bool(orb - q['ellis_chi2'] >= REFIT_DELTA_MIN)
        z.update(p13_orbit_chi2=orb, p13_uw_after_orbit=uw_ao)
        if not uw_ao:
            z['p13_status'] = 'failed_orbit'
            z['p13_seconds'] = float(time.monotonic() - t0)
            return z

        # Full-sample conventional + photometric support
        ev_full = UW.uw_evidence(s, f, w, q)
        g0, _ = s.null(f, w)
        g_imp = float(g0 - ev_full.g_e.sum())
        conv = P8.conventional(s, f, w, q)
        z.update(p13_g_improvement=g_imp, p13_conv_gap=float(conv['conventional_gap']),
                 p13_conv_pass=bool(conv['conventional_pass']))
        if not z['p13_conv_pass'] or g_imp < G_IMPROVEMENT_MIN:
            z['p13_status'] = 'failed_full_pre'
            z['p13_seconds'] = float(time.monotonic() - t0)
            return z

        p_q, a_q = P8.quality_tables(s, c)
        with tempfile.TemporaryDirectory(prefix='phase13-') as tmp:
            try:
                qs = P8.create_subset(tmp, 'agis', sid, p_q, a_q, 25)
                if qs is None:
                    z['p13_status'] = 'unevaluable'
                    z['p13_seconds'] = float(time.monotonic() - t0)
                    return z
                fq = P8.match(f, s.p.transit_id, qs.p.transit_id)
                wq = qs.wa + P8.convert_shift(c, shift, qs.a.transit_id, agis=True)
                q_old = qs.compare(fq, wq, 'joint')
                zq = UW.UltraWide(qs, te_max=TE_MAX, thmax=THMAX, pie_max=PIE_MAX).compare(
                    fq, wq, old=q_old, warm_starts=[q], max_nfev=160, n_seeds=3,
                )
                qe = UW.uw_evidence(qs, fq, wq, zq)
                qg0, qa0 = qs.null(fq, wq)
                qn = len(qs.p)
                qge, qae = float(qe.g_e.sum()), float(qe.al_e.sum())
                qg_imp = float(qg0 - qge)
                qa_imp = float(qa0 - qae)
                q_init = bool(zq['ellis_flag'])
                q_abs = bool(qge / qn <= ABS_REDUCED_CHI2_MAX and qae / qn <= ABS_REDUCED_CHI2_MAX)
                g_ch = bool(g_imp >= G_IMPROVEMENT_MIN and qg_imp >= G_IMPROVEMENT_MIN)
                z.update(
                    p13_q_delta=float(zq['delta']), p13_q_improvement=float(zq['ellis_improvement']),
                    p13_q_g_chi2_per_obs=float(qge / qn), p13_q_al_chi2_per_obs=float(qae / qn),
                    p13_q_g_improvement=qg_imp, p13_q_al_improvement=qa_imp,
                    p13_q_initial=q_init, p13_q_abs_pass=q_abs, p13_g_ch_pass=g_ch,
                )
                if not (q_init and q_abs and g_ch):
                    z['p13_status'] = 'failed_quality_pre'
                    z['p13_seconds'] = float(time.monotonic() - t0)
                    return z

                group = P8.visits(qs.a)
                qe['visit'] = P8.match(group, qs.a.transit_id, qe.transit_id)
                top = int(qe.groupby('visit').gap.sum().idxmax())
                keep = group != top
                ids = set(qs.a.transit_id[keep])
                ds = P8.create_subset(tmp, 'visit_rm', sid, qs.p[qs.p.transit_id.isin(ids)], qs.a[keep], 25)
                if ds is None:
                    z['p13_status'] = 'unevaluable'
                    z['p13_seconds'] = float(time.monotonic() - t0)
                    return z
                d_old = ds.compare(P8.match(fq, qs.p.transit_id, ds.p.transit_id),
                                   P8.match(wq, qs.a.transit_id, ds.a.transit_id), 'joint')
                dq = UW.UltraWide(ds, te_max=TE_MAX, thmax=THMAX, pie_max=PIE_MAX).compare(
                    P8.match(fq, qs.p.transit_id, ds.p.transit_id),
                    P8.match(wq, qs.a.transit_id, ds.a.transit_id),
                    old=d_old, warm_starts=[zq], max_nfev=150, n_seeds=3,
                )
                v_pass = bool(dq['ellis_flag'])
                z.update(p13_visit_delta=float(dq['delta']), p13_visit_imp=float(dq['ellis_improvement']),
                         p13_visit_pass=v_pass)
                if not v_pass:
                    z['p13_status'] = 'failed_visit'
                    z['p13_seconds'] = float(time.monotonic() - t0)
                    return z

                # Warm-started 5-fold CV
                cv_res, cv_tab = kfold_conditional_cv(qs, fq, wq, group, zq, n_folds=CV_FOLDS, thmax=THMAX)
                if cv_res is None:
                    z['p13_status'] = 'unevaluable'
                    z['p13_seconds'] = float(time.monotonic() - t0)
                    return z
                z.update(
                    p13_cv_folds=cv_res['cv_folds'],
                    p13_cv_null_gap=float(cv_res['null_gap']),
                    p13_cv_point_gap=float(cv_res['point_gap']),
                )
                cv_ok = bool(cv_res['null_gap'] >= CV_NULL_GAP_MIN and cv_res['point_gap'] >= CV_POINT_GAP_MIN)
                z['p13_cv_pass'] = cv_ok
                if not cv_ok:
                    z['p13_status'] = 'failed_cv'
                    z['p13_seconds'] = float(time.monotonic() - t0)
                    return z

                # Scaled scan harmonics (k=2, 3)
                wide_e = float(q['ellis_chi2'])
                scan_res = []
                for k in SCAN_HARMONICS:
                    sr = P13C.scan_harmonic_scaled_fit(
                        s, c, f, w, k_al=k, wide_ellis_chi2=wide_e, max_width=SCAN_MAX_WIDTH,
                    )
                    scan_res.append(sr)
                    z[f'p13_scan{k}_chi2'] = float(sr['chi2'])
                    z[f'p13_scan{k}_bic_minus_ellis'] = float(sr['bic_minus_ellis'])
                z['p13_scan_best_bic_minus_ellis'] = float(min(r['bic_minus_ellis'] for r in scan_res))
                z['p13_scan_pass'] = bool(z['p13_scan_best_bic_minus_ellis'] >= SCAN_BIC_MIN)
                if not z['p13_scan_pass']:
                    z['p13_status'] = 'failed_scan'
                    z['p13_seconds'] = float(time.monotonic() - t0)
                    return z

                # Scaled smooth morphology (exact P12b model, vectorized)
                smooth_res = P13C.smooth_decoupled_scaled_fast(
                    s, f, w, wide_ellis_chi2=wide_e,
                    dip_multipliers=SMOOTH_DIP_MULTIPLIERS,
                    max_width=SMOOTH_MAX_WIDTH,
                )
                z.update(
                    p13_smooth_chi2=float(smooth_res['chi2']),
                    p13_smooth_bic_minus_ellis=float(smooth_res['bic_minus_ellis']),
                    p13_smooth_width=float(smooth_res['width']),
                    p13_smooth_rel_delay=float(smooth_res['rel_delay']),
                    p13_smooth_pass=bool(smooth_res['bic_minus_ellis'] >= SMOOTH_BIC_MIN),
                )
                if not z['p13_smooth_pass']:
                    z['p13_status'] = 'failed_smooth'
                    z['p13_seconds'] = float(time.monotonic() - t0)
                    return z

                # Warm-started UltraWide LOVO & L2VO
                lovo = P13C.lovo_screen_uw(
                    s, sid, f, c, shift, dat, cv_tab, full_q=zq, agis_ev=qe,
                    max_candidates=LOVO_MAX_CANDIDATES,
                    delta_min=REFIT_DELTA_MIN, imp_min=REFIT_IMPROVEMENT_MIN,
                    te_max=TE_MAX, thmax=THMAX,
                )
                lovo_details = lovo.pop('details')
                z.update({f'p13_{k}': v for k, v in lovo.items()})

                l2vo = P13C.l2vo_screen_uw(
                    s, sid, f, c, shift, dat, cv_tab, full_q=zq, agis_ev=qe,
                    max_visits=L2VO_MAX_VISITS,
                    delta_min=REFIT_DELTA_MIN, imp_min=REFIT_IMPROVEMENT_MIN,
                    te_max=TE_MAX, thmax=THMAX,
                )
                l2vo_details = l2vo.pop('details')
                z.update({f'p13_{k}': v for k, v in l2vo.items()})

                gate = evaluate_p13_flags(
                    uw_ao, z['p13_conv_pass'], q_init, q_abs, g_ch, v_pass,
                    cv_res, scan_res, smooth_res, lovo, l2vo,
                )
                z.update(gate)
                if evidence is not None:
                    evidence.mkdir(parents=True, exist_ok=True)
                    cv_tab.to_csv(evidence / 'p13_cv5w_predictions.csv', index=False)
                    pd.DataFrame(lovo_details).to_csv(evidence / 'p13_lovo_details.csv', index=False)
                    pd.DataFrame(l2vo_details).to_csv(evidence / 'p13_l2vo_details.csv', index=False)
            finally:
                F.D = dat
        z['p13_seconds'] = float(time.monotonic() - t0)
    except Exception as exc:
        z.update(p13_status='error', p13_error=repr(exc), p13_seconds=float(time.monotonic() - t0))
    finally:
        F.D = dat
    return z
