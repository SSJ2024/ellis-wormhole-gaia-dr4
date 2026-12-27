"""Ultra-fast Phase 11 dev completion of remaining `qabs=True` rows (no redundant cold grid build in warm CV)."""
import argparse
import concurrent.futures as cf
import sys
import tempfile
import time
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

REPO = Path('/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
DATA = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
OUT = Path('/home/antigravity/ellis_work/p13_dev')
OUT.mkdir(parents=True, exist_ok=True)


def setup_imports():
    sys.path.insert(0, str(DATA / '02_code'))
    if str(REPO / '02_code') not in sys.path:
        sys.path.append(str(REPO / '02_code'))


def _light_tr(qs, mask):
    import dev_fit as F
    from prepare import matrix
    a = qs.a.loc[mask].copy()
    if len(a) < 12 or np.linalg.matrix_rank(matrix(a)) < 5:
        return None
    X = matrix(a)
    sw = qs.sw[mask]
    Xw = X / sw[:, None]
    U = np.linalg.svd(Xw, full_matrices=False)[0]
    lo = np.r_[qs.lo, 0.2].copy(); hi = np.r_[qs.hi, 1.0].copy()
    lo[1] = np.log(5.0); hi[1] = np.log(1000.0); hi[4] = 3.0
    return SimpleNamespace(
        p=qs.p, a=a, tp=qs.tp, ta=qs.ta[mask], e=qs.e, n=qs.n,
        ae=qs.ae[mask], an=qs.an[mask], s=qs.s[mask], c=qs.c[mask],
        sf=qs.sf, sw=sw, X=X, Xw=Xw, U=U, lo=lo, hi=hi,
        pro=lambda y, U=U: y - U @ (U.T @ y),
    )


def fit_warm(tr, f, w, full_q, THMAX=40.0):
    import dev_fit as F
    xf = f / tr.sf
    ya = tr.pro(w / tr.sw)
    out = {}
    for name in ['point', 'ellis']:
        model = F.MODELS[name]
        def calc(par, sign):
            x = par[:5]; frac = par[5]
            _, _, u = F.track(tr.tp, tr.e, tr.n, x, sign)
            mag, _ = model(u); m = (1 + frac * (mag - 1)) / tr.sf
            f0 = (m @ xf) / (m @ m)
            ue, un, u = F.track(tr.ta, tr.ae, tr.an, x, sign)
            ma, sc = model(u); weight = frac * ma / (1 - frac + frac * ma)
            v = sc * (ue * tr.s + un * tr.c) * weight / tr.sw
            k = tr.pro(v); theta = np.clip((k @ ya) / max(k @ k, 1e-20), 0, THMAX)
            return np.r_[xf - m * f0, ya - k * theta]
        sg = float(np.sign(full_q[name + '_u0']) or 1.0)
        init = np.array([
            full_q[name + '_t0'], np.log(full_q[name + '_tE']),
            np.log(abs(full_q[name + '_u0'])), full_q[name + '_phi'],
            full_q[name + '_piE'], full_q[name + '_frac'],
        ])
        init = np.clip(init, tr.lo + 1e-7, tr.hi - 1e-7)
        res = least_squares(lambda z: calc(z, sg), init, bounds=(tr.lo, tr.hi),
                            max_nfev=150, x_scale=[100, 1, 1, 1, 0.3, 0.3],
                            ftol=1e-6, xtol=1e-6, gtol=1e-6)
        x = res.x
        ue, un, u = F.track(tr.ta, tr.ae, tr.an, x[:5], sg)
        ma, sc = model(u); weight = x[5] * ma / (1 - x[5] + x[5] * ma)
        v = sc * (ue * tr.s + un * tr.c) * weight / tr.sw
        k = tr.pro(v); theta = float(np.clip((k @ ya) / max(k @ k, 1e-20), 0, THMAX))
        out[name] = dict(chi2=float(res.fun @ res.fun), t0=x[0], tE=np.exp(x[1]),
                         u0=sg * np.exp(x[2]), phi=x[3], piE=x[4], frac=x[5], thetaE=theta)
    return {f'{k}_{key}': v for k, r in out.items() for key, v in r.items()}


def kfold_cond(qs, fq, wq, group, n_folds, full_q):
    import phase8_detector as P8
    null_t = point_t = ellis_t = 0.0
    tabs = []
    uniq = np.sort(np.unique(group))
    vmap = {v: i for i, v in enumerate(uniq)}
    gidx = np.array([vmap[v] for v in group], dtype=int)
    nf = min(n_folds, len(uniq))
    for k in range(nf):
        mask = (gidx % nf) != k
        if len(np.unique(group[mask])) < 3 or (~mask).sum() == 0:
            return None, None
        tr = _light_tr(qs, mask)
        if tr is None:
            return None, None
        tw = wq[mask].copy()
        q = fit_warm(tr, fq.copy(), tw, full_q)
        tab = pd.DataFrame(dict(transit_id=qs.a.transit_id[~mask].to_numpy(), visit=group[~mask], fold=k))
        for name in ['null', 'point', 'ellis']:
            trshift = np.zeros(len(tr.a)) if name == 'null' else P8.model_shift(tr, q, name)
            shift = np.zeros(len(qs.a)) if name == 'null' else P8.model_shift(qs, q, name)
            co = np.linalg.lstsq(tr.Xw, (tw - trshift) / tr.sw, rcond=None)[0]
            pred = qs.X[~mask] @ co + shift[~mask]
            sq = ((wq[~mask] - pred) / qs.sw[~mask]) ** 2
            tab[name + '_sq_pull'] = sq
            if name == 'null': null_t += float(sq.sum())
            elif name == 'point': point_t += float(sq.sum())
            else: ellis_t += float(sq.sum())
        tabs.append(tab)
    return dict(null_gap=null_t - ellis_t, point_gap=point_t - ellis_t), pd.concat(tabs, ignore_index=True)


def worker(args):
    records, deadline = args
    setup_imports()
    import dev_fit as F
    import phase8_detector as P8
    import phase12_competitors as P12
    import phase13_competitors as P13C
    from phase6_wide import wide_evidence

    sid = records[0]['source_id']
    dat = DATA / records[0]['data_dir']
    F.D = dat
    s = F.Search(sid, 1.0, 1.0)
    c = P8.ccd_data(s, dat, sid)
    p_q, a_q = P8.quality_tables(s, c)
    out = []
    for r in records:
        if time.time() >= deadline:
            break
        z = np.load(DATA / r['injection_path'])
        f, w, shift = z['G_flux'], z['AL'], z['ccd_shift']
        wide_e = float(r['wide_ellis_chi2'])
        rec = dict(
            source_id=sid, trial=r['trial'], truth=r['truth'],
            log10_radius_lower=r.get('log10_radius_lower', np.nan),
            absolute_pass=bool(r['absolute_pass']),
            quality_absolute_pass=bool(r['quality_absolute_pass']),
            joint_supported=bool(r['joint_supported']),
            conditional_predictive=bool(r['conditional_predictive']),
            influence_screened=bool(r['influence_screened']),
            g_improvement=float(r['g_improvement']),
            quality_g_improvement=float(r['quality_g_improvement']),
            al_improvement=float(r['al_improvement']),
            quality_al_improvement=float(r['quality_al_improvement']),
            delta_al=float(r['delta_al']),
            quality_delta_al=float(r['quality_delta_al']),
            wide_delta=float(r['wide_delta']),
            wide_ellis_imp=float(r['wide_ellis_improvement']),
            scan2_bic=np.nan, scan3_bic=np.nan, scan_bic=np.nan, smooth_bic=np.nan, morph_pass=False,
        )
        with tempfile.TemporaryDirectory(prefix='p13dev-') as tmp:
            try:
                qs = P8.create_subset(tmp, 'agis', sid, p_q, a_q, 25)
                if qs is not None:
                    fq = P8.match(f, s.p.transit_id, qs.p.transit_id)
                    wq = qs.wa + P8.convert_shift(c, shift, qs.a.transit_id, agis=True)
                    group = P8.visits(qs.a)
                    full_q = {k.replace('wide_', ''): r[k] for k in r if k.startswith('wide_point_') or k.startswith('wide_ellis_')}
                    kf5, tab5 = kfold_cond(qs, fq, wq, group, 5, full_q)
                    if kf5 is not None:
                        rec['cv5w_null_gap'] = kf5['null_gap']
                        rec['cv5w_point_gap'] = kf5['point_gap']
                        rec['cv5w_pass'] = bool(kf5['null_gap'] >= 9 and kf5['point_gap'] >= -9)
                        gains = tab5.assign(gain=tab5.null_sq_pull - tab5.ellis_sq_pull).groupby('visit').gain.sum()
                        rec['cv5w_no_top'] = float(gains.sum() - gains.max())
                        rec['cv5w_ablate_pass'] = bool(rec['cv5w_no_top'] >= 9)
                        if rec['cv5w_pass']:
                            sc2 = P13C.scan_harmonic_scaled_fit(s, c, f, w, k_al=2, wide_ellis_chi2=wide_e)
                            rec['scan2_bic'] = float(sc2['bic_minus_ellis'])
                            if rec['scan2_bic'] >= 0:
                                sc3 = P13C.scan_harmonic_scaled_fit(s, c, f, w, k_al=3, wide_ellis_chi2=wide_e)
                                rec['scan3_bic'] = float(sc3['bic_minus_ellis'])
                                rec['scan_bic'] = min(rec['scan2_bic'], rec['scan3_bic'])
                            else:
                                rec['scan_bic'] = rec['scan2_bic']
                            if rec['scan_bic'] >= 0:
                                sm = P13C.smooth_decoupled_scaled_fast(s, f, w, wide_ellis_chi2=wide_e, stop_below_bic=-1e-6)
                                rec['smooth_bic'] = float(sm['bic_minus_ellis'])
                                rec['morph_pass'] = bool(rec['smooth_bic'] >= 0)
                                if rec['morph_pass']:
                                    # Build ev using warm-start fit on qs (also instant!) + run LOVO/L2VO with P12
                                    qfull = P8.fit_subset(qs, fq, wq)
                                    ev = wide_evidence(qs, fq, wq, qfull)
                                    ev['visit'] = P8.match(group, qs.a.transit_id, ev.transit_id)
                                    lovo = P12.lovo_leverage_screen(s, sid, f, c, shift, dat, tab5, agis_ev=ev)
                                    rec['lovo_pass'] = bool(lovo['lovo_pass'])
                                    rec['lovo_min_delta'] = lovo['lovo_min_delta']
                                    rec['lovo_min_imp'] = lovo['lovo_min_improvement']
                                    if rec['lovo_pass']:
                                        l2vo = P12.l2vo_leverage_screen(s, sid, f, c, shift, dat, tab5, agis_ev=ev)
                                        rec['l2vo_pass'] = bool(l2vo['l2vo_pass'])
                                        rec['l2vo_min_delta'] = l2vo['l2vo_min_delta']
                                        rec['l2vo_min_imp'] = l2vo['l2vo_min_improvement']
            finally:
                F.D = dat
        out.append(rec)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--budget', type=float, default=420.0)
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    t0 = time.time()

    cal = pd.read_csv(DATA / '03_validation/phase11/calibration/injection_scores.csv', dtype={'source_id': str}, low_memory=False)
    tr = pd.read_csv(DATA / '03_validation/phase11/transfer/injection_scores.csv', dtype={'source_id': str}, low_memory=False)
    df = pd.concat([cal, tr], ignore_index=True)
    for k in ['wide_after_orbit', 'conventional_pass', 'quality_initial', 'visit_pass',
              'absolute_pass', 'quality_absolute_pass', 'joint_supported', 'conditional_predictive', 'influence_screened']:
        df[k] = df[k].infer_objects(copy=False).fillna(False).astype(bool)

    sub = df[df.wide_after_orbit & df.conventional_pass & df.quality_initial & df.visit_pass & df.quality_absolute_pass].copy()
    done_path = OUT / 'probe_ab.csv'
    prev = pd.read_csv(done_path, dtype={'source_id': str, 'trial': str}) if done_path.exists() else pd.DataFrame()
    done_keys = set(zip(prev.source_id, prev.trial)) if len(prev) else set()
    rem = sub[~sub.apply(lambda r: (r.source_id, r.trial) in done_keys, axis=1)]
    print(f'qabs Target={len(sub)}, prev_total={len(done_keys)}, remaining={len(rem)}', flush=True)

    deadline = time.time() + args.budget
    groups = [g.to_dict('records') for _, g in rem.groupby('source_id')]
    rows = prev.to_dict('records') if len(prev) else []
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(worker, (g, deadline)) for g in groups]
        for fut in cf.as_completed(futs):
            res = fut.result()
            if res:
                rows.extend(res)
                pd.DataFrame(rows).to_csv(done_path, index=False)
    res_df = pd.DataFrame(rows)
    qdf = res_df[res_df.quality_absolute_pass.astype('boolean').fillna(False).astype(bool)].copy()
    print(f'DONE in {time.time()-t0:.1f}s: qabs_done={len(qdf)}/{len(sub)}', flush=True)
    p13q = (qdf.morph_pass.astype('boolean').fillna(False).astype(bool)
            & qdf.cv5w_pass.astype('boolean').fillna(False).astype(bool)
            & qdf.lovo_pass.astype('boolean').fillna(False).astype(bool)
            & qdf.l2vo_pass.astype('boolean').fillna(False).astype(bool))
    e = qdf.truth == 'ellis'
    ne = qdf.truth != 'ellis'
    print(f'P10  (on qabs_done): Ellis={int(qdf.influence_screened[e].sum())}/{int(e.sum())}, Non-Ellis={int(qdf.influence_screened[ne].sum())}/{int(ne.sum())}', flush=True)
    print(f'P13q (on qabs_done): Ellis={int(p13q[e].sum())}/{int(e.sum())}, Non-Ellis={int(p13q[ne].sum())}/{int(ne.sum())}', flush=True)
    if (p13q & ne).any():
        print('\nNON-ELLIS SURVIVORS:')
        print(qdf[p13q & ne][['source_id', 'trial', 'truth', 'absolute_pass', 'al_improvement', 'delta_al', 'scan2_bic', 'scan3_bic', 'smooth_bic', 'cv5w_null_gap', 'cv5w_point_gap', 'lovo_min_delta', 'l2vo_min_delta']].to_string(index=False))
    lost = qdf[e & qdf.influence_screened & (~p13q)]
    if len(lost):
        print('\nP10 ELLIS DROPPED BY P13q:')
        print(lost[['source_id', 'trial', 'scan_bic', 'smooth_bic', 'cv5w_null_gap', 'cv5w_point_gap', 'lovo_min_delta', 'l2vo_min_delta']].to_string(index=False))
    print('\nP13q Ellis by radius:', qdf[p13q & e].groupby('log10_radius_lower').size().to_dict(), flush=True)
    print('P10  Ellis by radius:', qdf[e & qdf.influence_screened].groupby('log10_radius_lower').size().to_dict(), flush=True)
    print('P13q + al>=0: Ellis=', int((p13q & e & (qdf.al_improvement >= 0) & (qdf.quality_al_improvement >= 0)).sum()),
          'NE=', int((p13q & ne & (qdf.al_improvement >= 0) & (qdf.quality_al_improvement >= 0)).sum()), flush=True)
    print('P13q + al>=4: Ellis=', int((p13q & e & (qdf.al_improvement >= 4) & (qdf.quality_al_improvement >= 4)).sum()),
          'NE=', int((p13q & ne & (qdf.al_improvement >= 4) & (qdf.quality_al_improvement >= 4)).sum()), flush=True)


if __name__ == '__main__':
    main()
