"""Run locked Phase 13 on already-acquired real Gaia DR4 cohorts (F13-F18, F9-F12, and earlier ok sources).

Read-only on all prior data directories and frozen outputs. Writes only under
/home/antigravity/ellis_work/Ellis_Wormhole/03_validation/phase13_on_existing_real/.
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
OUT = DATA / '03_validation/phase13_on_existing_real'


def _score_one(args):
    data_dir, sid, prior_meta, deadline = args
    if time.time() >= deadline:
        return sid, 'deferred', {}
    sys.path.insert(0, str(DATA / '02_code'))
    if str(REPO / '02_code') not in sys.path:
        sys.path.append(str(REPO / '02_code'))
    import dev_fit as F
    import phase8_detector as P8
    import phase13_fitter as UW
    import phase13_detector as P13D

    sp = OUT / 'shards' / f'{Path(data_dir).name}_{sid}.json'
    if sp.exists():
        return sid, 'cached', json.loads(sp.read_text())
    D = DATA / data_dir
    F.D = D
    try:
        s = F.Search(sid, 1.0, 1.0)
        c = P8.ccd_data(s, D, sid)
        f, w = s.ft.copy(), s.wa.copy()
        shift = np.zeros(len(c), dtype=float)
        ep = OUT / 'evidence' / f'{Path(data_dir).name}_{sid}'
        old = s.compare(f, w, 'joint')
        ws = None
        if prior_meta.get('wide_ellis_chi2') is not None and np.isfinite(prior_meta.get('wide_ellis_chi2')):
            ws = prior_meta
        z13 = P13D.screen(
            s, sid, f, w, c, shift, D,
            prev_old=old, prev_wide=ws, evidence=ep,
            uw_obj=UW.UltraWide(s, te_max=P13D.TE_MAX, thmax=P13D.THMAX, pie_max=P13D.PIE_MAX),
        )
        _, aq = P8.quality_tables(s, c)
        rec = dict(
            cohort=Path(data_dir).name, source_id=sid, status='ok',
            n_transits=len(s.a), n_agis_transits=len(aq),
            agis_ccd_fraction=float(c.agis.mean()),
            **z13,
        )
        clean = {}
        for k, v in rec.items():
            if isinstance(v, (np.floating, float)):
                clean[k] = None if not np.isfinite(v) else float(v)
            elif isinstance(v, (np.integer, int)):
                clean[k] = int(v)
            elif isinstance(v, (np.bool_, bool)):
                clean[k] = bool(v)
            else:
                clean[k] = v
        sp.parent.mkdir(parents=True, exist_ok=True)
        tmp = sp.with_suffix('.tmp')
        tmp.write_text(json.dumps(clean))
        tmp.replace(sp)
        return sid, 'ok', clean
    except Exception as exc:
        return sid, 'error', dict(cohort=Path(data_dir).name, source_id=sid, status='error', error=repr(exc), trace=traceback.format_exc())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohorts', nargs='+', default=['phase12', 'phase11'])
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--budget', type=float, default=380.0)
    args = ap.parse_args()
    t0 = time.time()
    deadline = t0 + args.budget
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'shards').mkdir(exist_ok=True)

    p13_fc = json.loads((REPO / '03_validation/phase13/frozen_code.json').read_text())
    for name, expected in p13_fc.items():
        assert hashlib.sha256((REPO / '02_code' / name).read_bytes()).hexdigest() == expected, name

    jobs = []
    meta_rows = []
    for coh in args.cohorts:
        D = DATA / '01_data' / coh
        samp = pd.read_csv(D / 'sample.csv', dtype={'source_id': str}) if (D / 'sample.csv').exists() else pd.DataFrame()
        # Only sources with ingested photometry, astrometry, and CCD tables
        for sub in sorted((D / 'derived').glob('*')):
            if not sub.is_dir():
                continue
            sid = sub.name
            if not ((sub / 'photometry_transit.csv').exists() and (sub / 'astrometry_transit.csv').exists() and (sub / 'astrometry_ccd.csv').exists()):
                continue
            # Deduplicate previously_seen flags if present
            row_s = samp[samp.source_id == sid]
            field = str(row_s['field'].iloc[0]) if len(row_s) and 'field' in row_s else ''
            grp = str(row_s['group'].iloc[0]) if len(row_s) and 'group' in row_s else (str(row_s['class'].iloc[0]) if len(row_s) and 'class' in row_s else '')
            prev_seen = bool(row_s['previously_seen'].iloc[0]) if len(row_s) and 'previously_seen' in row_s else False
            if prev_seen:
                continue
            meta_rows.append(dict(cohort=coh, source_id=sid, field=field, group=grp))
            if not (OUT / 'shards' / f'{coh}_{sid}.json').exists():
                jobs.append((f'01_data/{coh}', sid, {}, deadline))

    print(f'EXISTING REAL ({args.cohorts}): total={len(meta_rows)}, todo={len(jobs)}', flush=True)
    errs = 0
    if jobs:
        with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(_score_one, j) for j in jobs]
            for fut in cf.as_completed(futs):
                sid, st, rec = fut.result()
                if st == 'deferred':
                    continue
                if st == 'error':
                    errs += 1
                    print(f'  ERROR {sid}: {rec.get("error")}', flush=True)
                elif rec.get('p13_screened') or rec.get('p13_uw_after_orbit'):
                    print(f'  AO/HIT {rec["cohort"]} {sid}: p13_ao={rec.get("p13_uw_after_orbit")} p13={rec.get("p13_screened")} status={rec.get("p13_status")}', flush=True)

    rows = [json.loads(p.read_text()) for p in sorted((OUT / 'shards').glob('*.json'))]
    if rows:
        df = pd.DataFrame(meta_rows).merge(pd.DataFrame(rows), on=['cohort', 'source_id'], how='inner')
        df.to_csv(OUT / 'scores.csv', index=False)
        print(f'DONE in {time.time()-t0:.1f}s: scored={len(df)}/{len(meta_rows)}, errs={errs}', flush=True)
        for coh, g in df.groupby('cohort'):
            print(f'  {coh}: n={len(g)}, uw_flag={int(g.p13_uw_ellis_flag.sum())}, uw_rob={int(g.p13_uw_robust_flag.sum())}, uw_fin={int(g.p13_uw_final_flag.sum())}, uw_ao={int(g.p13_uw_after_orbit.sum())}, p13={int(g.p13_screened.sum())}, errs={int(g.p13_status.eq("error").sum())}, uneval={int(g.p13_status.eq("unevaluable").sum())}', flush=True)
        if df.p13_screened.any():
            print('\nREAL P13 CANDIDATES:')
            print(df[df.p13_screened][['cohort', 'field', 'group', 'source_id', 'p13_uw_delta', 'p13_uw_tE', 'p13_uw_thetaE', 'p13_cv_null_gap', 'p13_scan_best_bic_minus_ellis', 'p13_smooth_bic_minus_ellis', 'p13_lovo_min_delta', 'p13_l2vo_min_delta']].to_string(index=False))


if __name__ == '__main__':
    main()
