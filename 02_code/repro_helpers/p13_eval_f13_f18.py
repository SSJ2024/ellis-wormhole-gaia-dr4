"""Evaluate locked Phase 13 side-by-side against locked Phase 12b on untouched Phase 12 F13-F18 data.

Strictly read-only on all Phase 12 files and frozen modules. Writes only under
/home/antigravity/ellis_work/Ellis_Wormhole/03_validation/phase13_on_p12/.
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
import sys
import time
import traceback
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path('/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
DATA = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
OUT = DATA / '03_validation/phase13_on_p12'


def _worker_sim(args):
    sid, records, deadline = args
    sys.path.insert(0, str(DATA / '02_code'))
    if str(REPO / '02_code') not in sys.path:
        sys.path.append(str(REPO / '02_code'))
    import dev_fit as F
    import phase8_detector as P8
    import phase13_fitter as UW
    import phase13_detector as P13D
    from dip_veto import Dips
    from phase6_orbit import Orbit

    dat = DATA / records[0]['data_dir']
    F.D = dat
    s = F.Search(sid, 1.0, 1.0)
    c = P8.ccd_data(s, dat, sid)
    uw_obj = UW.UltraWide(s, te_max=P13D.TE_MAX, thmax=P13D.THMAX, pie_max=P13D.PIE_MAX)
    orig_dip_cls = P13D.Dips
    orig_orb_cls = P13D.Orbit

    shard = OUT / 'sim_shards' / f'{sid}.csv'
    rows = pd.read_csv(shard, dtype={'source_id': str, 'trial': str}, low_memory=False).to_dict('records') if shard.exists() else []
    done = {r['trial'] for r in rows}
    added = 0; errs = 0

    for r in records:
        if r['trial'] in done:
            continue
        if time.time() >= deadline:
            break
        try:
            z = np.load(DATA / r['injection_path'])
            f, w, shift = z['G_flux'], z['AL'], z['ccd_shift']
            old = s.compare(f, w, 'joint')
            ws = None
            if np.isfinite(r.get('wide_ellis_chi2', np.nan)):
                ws = {k.replace('wide_', ''): r[k] for k in r if k.startswith('wide_point_') or k.startswith('wide_ellis_')}
            # Bit-identical cache for model-independent Dips(s,f,w) and Orbit(s,f,w)
            cached_dip = float(r['dip_chi2']) if np.isfinite(r.get('dip_chi2', np.nan)) else None
            cached_dname = str(r.get('dip_model', ''))
            cached_orb = float(r['orbit_chi2']) if np.isfinite(r.get('orbit_chi2', np.nan)) else None
            if cached_dip is not None:
                class _CachedDips:
                    def __init__(self, _s): pass
                    def fit(self, _f, _w): return cached_dname, {cached_dname: cached_dip}
                P13D.Dips = _CachedDips
            else:
                P13D.Dips = orig_dip_cls
            if cached_orb is not None:
                class _CachedOrbit:
                    def __init__(self, _s): pass
                    def fit(self, _f, _w): return {'orbit_chi2': cached_orb}
                P13D.Orbit = _CachedOrbit
            else:
                P13D.Orbit = orig_orb_cls

            ep = OUT / 'evidence' / f"{sid}_{r['trial']}"
            try:
                z13 = P13D.screen(s, sid, f, w, c, shift, dat, prev_old=old, prev_wide=ws, evidence=ep, uw_obj=uw_obj)
            finally:
                P13D.Dips = orig_dip_cls
                P13D.Orbit = orig_orb_cls
            rows.append(dict(
                source_id=sid, trial=r['trial'], truth=r['truth'], field=r['field'],
                log10_radius_lower=r.get('log10_radius_lower', np.nan),
                physical_visible=bool(r.get('physical_visible', False)),
                wide_in_bounds=bool(r.get('wide_in_bounds', False)),
                true_tE=r.get('true_tE', np.nan), true_thetaE=r.get('true_thetaE', np.nan),
                true_piE=r.get('true_piE', np.nan),
                wide_after_orbit=bool(r.get('wide_after_orbit', False)),
                influence_screened=bool(r.get('influence_screened', False)),
                p12_screened=bool(r.get('p12_screened', False)),
                p12b_screened=bool(r.get('p12b_screened', False)),
                **z13,
            ))
            added += 1
        except Exception as exc:
            errs += 1
            rows.append(dict(source_id=sid, trial=r['trial'], truth=r['truth'], p13_status='error', p13_error=repr(exc), p13_screened=False))
            added += 1
    if added:
        shard.parent.mkdir(parents=True, exist_ok=True)
        tmp = shard.with_suffix('.tmp')
        pd.DataFrame(rows).to_csv(tmp, index=False)
        tmp.replace(shard)
    return sid, added, len(rows), errs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--budget', type=float, default=400.0)
    args = ap.parse_args()
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'sim_shards').mkdir(exist_ok=True)

    # Verify locked Phase 13 code + protocol hashes
    p13_fc = json.loads((REPO / '03_validation/phase13/frozen_code.json').read_text())
    for name, expected in p13_fc.items():
        assert hashlib.sha256((REPO / '02_code' / name).read_bytes()).hexdigest() == expected, name
    p13_ph = (REPO / '03_validation/phase13/protocol_sha256.txt').read_text().strip().split()[0]
    assert hashlib.sha256((REPO / '03_validation/phase13/PROTOCOL.md').read_bytes()).hexdigest() == p13_ph

    p12_df = pd.read_csv(DATA / '03_validation/phase12_holdout/sim/injection_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    for k in ['wide_after_orbit', 'influence_screened', 'p12_screened', 'p12b_screened', 'physical_visible', 'wide_in_bounds']:
        p12_df[k] = p12_df[k].infer_objects(copy=False).fillna(False).astype(bool)

    expected = p12_df.groupby('source_id').size().to_dict()
    todo = []
    done_n = 0
    for sid, g in p12_df.groupby('source_id', sort=True):
        sp = OUT / 'sim_shards' / f'{sid}.csv'
        if sp.exists():
            nd = len(pd.read_csv(sp, usecols=['trial']))
            done_n += nd
            if nd >= expected[sid]:
                continue
        todo.append((sid, g.to_dict('records'), time.time() + args.budget))
    print(f'P13 ON F13-F18: progress={done_n}/{len(p12_df)}, todo_sources={len(todo)}', flush=True)

    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        for fut in cf.as_completed([ex.submit(_worker_sim, item) for item in todo]):
            sid, added, tot, errs = fut.result()
            if added or errs:
                print(f'  {sid}: +{added} ({tot}/{expected[sid]}), errs={errs}', flush=True)

    parts = [pd.read_csv(p, dtype={'source_id': str, 'trial': str}, low_memory=False) for p in sorted((OUT / 'sim_shards').glob('*.csv'))]
    res = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if len(res):
        res.to_csv(OUT / 'scores.csv', index=False)
    print(f'DONE in {time.time()-t0:.1f}s: {len(res)}/{len(p12_df)} rows', flush=True)
    if len(res):
        for k in ['wide_after_orbit', 'influence_screened', 'p12_screened', 'p12b_screened', 'p13_screened', 'p13_uw_after_orbit']:
            res[k] = res[k].infer_objects(copy=False).fillna(False).astype(bool)
        e = res[res.truth == 'ellis']
        ne = res[res.truth != 'ellis']
        for col, lbl in [('wide_after_orbit', 'Wide+Orbit'), ('influence_screened', 'P10'), ('p12_screened', 'P12'), ('p12b_screened', 'P12b'), ('p13_uw_after_orbit', 'P13_UW+Orb'), ('p13_screened', 'P13')]:
            ev = int(e[col].sum()); nv = int(ne[col].sum())
            print(f'  {lbl:11s}: Ellis={ev:3d}/{len(e)} ({100*ev/max(len(e),1):.2f}%) | NE={nv:3d}/{len(ne)} ({100*nv/max(len(ne),1):.2f}%)', flush=True)
        print('P13 by radius decade (Ellis):')
        for r, g in e.groupby('log10_radius_lower'):
            print(f'  10^{int(r)}-{int(r)+1}: P12b={int(g.p12b_screened.sum())}/{len(g)} ({100*g.p12b_screened.mean():.1f}%) -> P13={int(g.p13_screened.sum())}/{len(g)} ({100*g.p13_screened.mean():.1f}%)', flush=True)
        print('P13 status counts (Ellis):', e.p13_status.value_counts().to_dict(), flush=True)
        print('P13 status counts (NE):', ne.p13_status.value_counts().to_dict(), flush=True)
        if ne.p13_screened.any():
            print('\nP13 NON-ELLIS FALSE POSITIVES:')
            print(ne[ne.p13_screened][['source_id', 'trial', 'truth', 'p13_uw_delta', 'p13_cv_null_gap', 'p13_scan_best_bic_minus_ellis', 'p13_smooth_bic_minus_ellis', 'p13_lovo_min_delta', 'p13_l2vo_min_delta']].to_string(index=False))


if __name__ == '__main__':
    main()
