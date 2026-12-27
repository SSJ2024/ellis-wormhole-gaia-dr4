"""Focused Phase 11 dev probe for UltraWide fitter on ALL 73 oob Ellis + 21 neg-gap Ellis + 18 P10 NE."""
import argparse
import concurrent.futures as cf
import sys
import tempfile
import time
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path('/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
DATA = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
OUT = Path('/home/antigravity/ellis_work/p13_dev')
OUT.mkdir(parents=True, exist_ok=True)


def setup_imports():
    sys.path.insert(0, str(DATA / '02_code'))
    if str(REPO / '02_code') not in sys.path:
        sys.path.append(str(REPO / '02_code'))


def worker(args):
    records, deadline = args
    setup_imports()
    import dev_fit as F
    import phase8_detector as P8
    import phase13_fitter as UW
    from dip_veto import Dips
    from phase6_orbit import Orbit

    sid = records[0]['source_id']
    dat = DATA / records[0]['data_dir']
    F.D = dat
    s = F.Search(sid, 1.0, 1.0)
    uw = UW.UltraWide(s)
    out = []
    for r in records:
        if time.time() >= deadline:
            break
        z = np.load(DATA / r['injection_path'])
        f, w = z['G_flux'], z['AL']
        old = s.compare(f, w, 'joint')
        ws = {k.replace('wide_', ''): r[k] for k in r if k.startswith('wide_point_') or k.startswith('wide_ellis_')}
        q = uw.compare(f, w, old=old, warm_starts=[ws], max_nfev=160, n_seeds=3)
        rob = UW.uw_robust(s, sid, f, w, q)
        dip = np.nan; orb = np.nan; dname = ''
        if rob['robust_flag']:
            dname, dd = Dips(s).fit(f, w)
            dip = float(dd[dname])
        final = bool(rob['robust_flag'] and dip - q['ellis_chi2'] >= 15.0)
        if final:
            orb = float(Orbit(s).fit(f, w)['orbit_chi2'])
        after_orb = bool(final and orb - q['ellis_chi2'] >= 15.0)
        # Also check fast quality_absolute_pass + conventional_pass
        c = P8.ccd_data(s, dat, sid)
        p_q, a_q = P8.quality_tables(s, c)
        conv = P8.conventional(s, f, w, q)
        qabs = False; gimp = np.nan; alimp = np.nan
        if after_orb:
            with tempfile.TemporaryDirectory(prefix='p13c-') as tmp:
                try:
                    qs = P8.create_subset(tmp, 'agis', sid, p_q, a_q, 25)
                    if qs is not None:
                        fq = P8.match(f, s.p.transit_id, qs.p.transit_id)
                        wq = qs.wa + P8.convert_shift(c, z['ccd_shift'], qs.a.transit_id, agis=True)
                        q_old = qs.compare(fq, wq, 'joint')
                        zq = UW.UltraWide(qs).compare(fq, wq, old=q_old, warm_starts=[q], max_nfev=150, n_seeds=2)
                        ev = UW.uw_evidence(qs, fq, wq, zq)
                        g0, a0 = qs.null(fq, wq)
                        n = len(qs.p)
                        ge, ae = float(ev.g_e.sum()), float(ev.al_e.sum())
                        qabs = bool(ge / n <= 2.0 and ae / n <= 2.0)
                        gimp = float(g0 - ge); alimp = float(a0 - ae)
                finally:
                    F.D = dat
        out.append(dict(
            source_id=sid, trial=r['trial'], truth=r['truth'],
            log10_radius_lower=r.get('log10_radius_lower', np.nan),
            true_tE=r.get('true_tE', np.nan), true_thetaE=r.get('true_thetaE', np.nan),
            old_wide_after_orbit=bool(r['wide_after_orbit']),
            old_wide_delta=float(r['wide_delta']),
            uw_delta=q['delta'], uw_ellis_imp=q['ellis_improvement'],
            uw_ellis_chi2=q['ellis_chi2'], uw_ellis_tE=q['ellis_tE'],
            uw_ellis_thetaE=q['ellis_thetaE'], uw_ellis_flag=q['ellis_flag'],
            uw_robust_flag=rob['robust_flag'], uw_dip_model=dname,
            uw_dip_minus_ellis=(dip - q['ellis_chi2']) if np.isfinite(dip) else np.nan,
            uw_final_flag=final,
            uw_orbit_minus_ellis=(orb - q['ellis_chi2']) if np.isfinite(orb) else np.nan,
            uw_after_orbit=after_orb,
            uw_conv_pass=bool(conv['conventional_pass']),
            uw_qabs_pass=qabs, uw_qg_imp=gimp, uw_qal_imp=alimp,
            uw_ellis_at_bound=q['ellis_at_bound'],
        ))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--budget', type=float, default=360.0)
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    t0 = time.time()

    cal = pd.read_csv(DATA / '03_validation/phase11/calibration/injection_scores.csv', dtype={'source_id': str}, low_memory=False)
    tr = pd.read_csv(DATA / '03_validation/phase11/transfer/injection_scores.csv', dtype={'source_id': str}, low_memory=False)
    df = pd.concat([cal, tr], ignore_index=True)
    for k in ['wide_in_bounds', 'wide_after_orbit', 'wide_ellis_flag', 'wide_robust_flag', 'wide_final_flag', 'influence_screened']:
        df[k] = df[k].infer_objects(copy=False).fillna(False).astype(bool)

    e = df[df.truth == 'ellis']
    e_oob = e[~e.wide_in_bounds]
    e_neg = e[e.wide_in_bounds & (
        (e.wide_robust_flag & ((e.dip_chi2 - e.wide_ellis_chi2) < 0))
        | (e.wide_final_flag & ((e.orbit_chi2 - e.wide_ellis_chi2) < 0))
        | (e.delta_al < -15)
    )]
    sub = pd.concat([e_oob, e_neg], ignore_index=True).drop_duplicates(['source_id', 'trial'])
    print(f'Focused UltraWide Ellis probe: {len(sub)} events (e_oob={len(e_oob)}, e_neg={len(e_neg)})', flush=True)

    done_path = OUT / 'probe_c_ellis.csv'
    prev = pd.read_csv(done_path, dtype={'source_id': str, 'trial': str}) if done_path.exists() else pd.DataFrame()
    done_keys = set(zip(prev.source_id, prev.trial)) if len(prev) else set()
    rem = sub[~sub.apply(lambda r: (r.source_id, r.trial) in done_keys, axis=1)]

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
    print(f'DONE in {time.time()-t0:.1f}s: {len(res_df)}/{len(sub)} Ellis events saved', flush=True)
    if len(res_df):
        print(f'old_w_orbit={int(res_df.old_wide_after_orbit.sum())}, uw_flag={int(res_df.uw_ellis_flag.sum())}, uw_rob={int(res_df.uw_robust_flag.sum())}, uw_fin={int(res_df.uw_final_flag.sum())}, uw_after_orb={int(res_df.uw_after_orbit.sum())}, uw_qabs={int((res_df.uw_after_orbit & res_df.uw_qabs_pass & res_df.uw_conv_pass).sum())}', flush=True)
        g = res_df[(~res_df.old_wide_after_orbit) & res_df.uw_after_orbit]
        print(f'NEW Ellis reaching after_orbit: {len(g)} (with conv+qabs: {int((g.uw_qabs_pass & g.uw_conv_pass).sum())})', flush=True)
        if len(g):
            print(g[['source_id', 'trial', 'true_tE', 'true_thetaE', 'uw_ellis_tE', 'uw_ellis_thetaE', 'uw_delta', 'uw_qabs_pass', 'uw_qg_imp', 'uw_qal_imp', 'uw_ellis_at_bound']].to_string(index=False))


if __name__ == '__main__':
    main()
