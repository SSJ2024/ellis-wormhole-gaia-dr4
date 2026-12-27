"""Parallel ingestion and frozen P8-P12b + P13 scoring for real Gaia DR4 sources.

Works cleanly for both `--cohort holdout` (F19-F24 real sources) and `--cohort hunt`
(F25-F32 scaled real Gaia DR4 hunt). Uses atomic per-source shards and a soft deadline.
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


def _ingest_one(args):
    data_root, rel_data, sid = args
    data_root = Path(data_root)
    sys.path.insert(0, str(data_root / '02_code'))
    import prepare
    import phase6_pilot as B
    D = data_root / rel_data
    prepare.D = D; prepare.R = D / 'raw'; prepare.O = D / 'derived'
    B.D = D; B.R = D / 'raw'
    # Locate raw files matching source_id
    pfile = D / 'raw' / f'{sid}_epoch_photometry.xml'
    afile = D / 'raw' / f'{sid}_epoch_astrometry.xml'
    if not (pfile.exists() and afile.exists()):
        # Fall back to phase7_real / glob patterns
        ps = list((D / 'raw').glob(f'*{sid}*phot*'))
        as_ = list((D / 'raw').glob(f'*{sid}*ast*'))
        if not ps or not as_:
            return dict(source_id=sid, status='missing_raw')
        pfile, afile = ps[0], as_[0]
    try:
        out = D / 'derived' / sid
        if (out / 'photometry_transit.csv').exists() and (out / 'astrometry_transit.csv').exists() and (out / 'astrometry_ccd.csv').exists():
            p = pd.read_csv(out / 'photometry_transit.csv')
            return dict(source_id=sid, status='ok', n_transits=len(p))
        r = prepare.one(sid, pfile, afile) if hasattr(prepare, 'one') else None
        if r is None:
            # Use phase11_real_stream style ingest
            import phase11_real_stream as RS
            RS.D = D
            r = RS.ingest_pair(sid, pfile, afile)
        return dict(r)
    except Exception as exc:
        return dict(source_id=sid, status='error', error=repr(exc))


def _score_one(args):
    data_root, repo_root, rel_data, rel_val, sid, deadline = args
    if time.time() >= deadline:
        return sid, 'deferred', {}
    data_root = Path(data_root)
    repo_root = Path(repo_root)
    sys.path.insert(0, str(data_root / '02_code'))
    if str(repo_root / '02_code') not in sys.path:
        sys.path.append(str(repo_root / '02_code'))
    import dev_fit as F
    import phase8_detector as P8
    import phase9_detector as P9
    import phase10_influence as P10
    import phase12b_detector as P12B_DET
    import phase13_fitter as UW
    import phase13_detector as P13D
    from phase6_wide import Wide

    D = data_root / rel_data
    V = data_root / rel_val / 'real'
    sp = V / 'shards' / f'{sid}.json'
    if sp.exists():
        return sid, 'cached', json.loads(sp.read_text())
    F.D = D
    try:
        s = F.Search(sid, 1.0, 1.0)
        c = P8.ccd_data(s, D, sid)
        f = s.ft.copy()
        w = s.wa.copy()
        shift = np.zeros(len(c), dtype=float)
        ep = V / 'evidence' / sid
        old = s.compare(f, w, 'joint')
        ref, q = P8.reference(s, sid, f, w, D, Wide(s))
        z8 = P8.screen(s, sid, f, w, c, shift, q, ref, D, ep)
        z9 = P9.screen(s, sid, f, w, c, shift, q, ref, D, z8, ep)
        z10 = P10.screen(s, sid, f, c, shift, D, z9, ep)
        z12 = P12B_DET.screen(s, sid, f, w, c, shift, D, {**ref, **z8, **z9, **z10}, ep)
        orig_dip_cls, orig_orb_cls = P13D.Dips, P13D.Orbit
        cached_dip = float(ref['dip_chi2']) if np.isfinite(ref.get('dip_chi2', np.nan)) else None
        cached_dname = str(ref.get('dip_model', ''))
        cached_orb = float(ref['orbit_chi2']) if np.isfinite(ref.get('orbit_chi2', np.nan)) else None
        if cached_dip is not None:
            class _CachedDips:
                def __init__(self, _s): pass
                def fit(self, _f, _w): return cached_dname, {cached_dname: cached_dip}
            P13D.Dips = _CachedDips
        if cached_orb is not None:
            class _CachedOrbit:
                def __init__(self, _s): pass
                def fit(self, _f, _w): return {'orbit_chi2': cached_orb}
            P13D.Orbit = _CachedOrbit
        try:
            z13 = P13D.screen(
                s, sid, f, w, c, shift, D,
                prev_old=old, prev_wide=q, evidence=ep,
                uw_obj=UW.UltraWide(s, te_max=P13D.TE_MAX, thmax=P13D.THMAX, pie_max=P13D.PIE_MAX),
            )
        finally:
            P13D.Dips, P13D.Orbit = orig_dip_cls, orig_orb_cls
        _, aq = P8.quality_tables(s, c)
        rec = dict(
            source_id=sid, status='ok', n_transits=len(s.a), n_agis_transits=len(aq),
            agis_ccd_fraction=float(c.agis.mean()),
            **ref, **z8, **z9, **z10, **z12, **z13,
        )
        # JSON-safe conversion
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
        return sid, 'error', dict(source_id=sid, status='error', error=repr(exc), trace=traceback.format_exc())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', choices=['holdout', 'hunt'], required=True)
    ap.add_argument('--data-root', default='/home/antigravity/ellis_work/Ellis_Wormhole')
    ap.add_argument('--repo-root', default='/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--budget', type=float, default=400.0)
    ap.add_argument('--ingest-only', action='store_true')
    args = ap.parse_args()
    if not args.ingest_only: ap.error('fresh ingestion only; use phase13b_fresh_sim.py for corrected scoring')

    t0 = time.time()
    deadline = t0 + args.budget
    data_root = Path(args.data_root).resolve()
    repo_root = Path(args.repo_root).resolve()
    rel_data = '01_data/phase13b_fresh'
    rel_val = '03_validation/phase13b_fresh'
    D = data_root / rel_data
    V = data_root / rel_val / 'real'
    V.mkdir(parents=True, exist_ok=True)

    # Verify locked Phase 13 hashes before scoring real data
    p13_fc = json.loads((repo_root / '03_validation/phase13/frozen_code.json').read_text())
    for name, expected in p13_fc.items():
        actual = hashlib.sha256((repo_root / '02_code' / name).read_bytes()).hexdigest()
        assert actual == expected, f'LOCK BROKEN: {name}'

    sample = pd.read_csv(D / 'sample.csv', dtype={'source_id': str})
    acq = pd.read_csv(V / 'acquisition_audit.csv', dtype={'source_id': str})
    paired = acq[acq.previously_seen.eq(False) & acq.has_phot.eq(True) & acq.has_ast.eq(True)].source_id.tolist()
    print(f'COHORT={args.cohort}: selected={len(sample)}, paired={len(paired)}', flush=True)

    # Step 1: Verify raw SHA-256s and ingest pairs using frozen `dev_prepare.process(sid)`.
    sys.path.insert(0, str(data_root / '02_code'))
    import dev_prepare as DP
    DP.D = D; DP.R = D / 'raw'; DP.O = D / 'derived'
    bmanifest = json.loads((V / 'batch_manifest.json').read_text())
    available = {(x['source_id'], rec['product']): x for rec in bmanifest for x in rec.get('received', [])}
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

    ing_path = V / 'ingest.csv'
    ing_rows = pd.read_csv(ing_path, dtype={'source_id': str}).to_dict('records') if ing_path.exists() else []
    ing_map = {r['source_id']: r for r in ing_rows}
    need_ing = [sid for sid in paired if sid not in ing_map or ing_map[sid].get('status') not in ('ok', 'too_few_transits')]
    for sid in need_ing:
        try:
            for prod in ['epoch_photometry', 'epoch_astrometry']:
                x = available[(sid, prod)]
                assert sha(data_root / x['file']) == x['sha256'], f'corrupt raw {sid} {prod}'
            if (D / 'derived' / sid / 'photometry_transit.csv').exists() and (D / 'derived' / sid / 'astrometry_transit.csv').exists():
                p = pd.read_csv(D / 'derived' / sid / 'photometry_transit.csv')
                ing_map[sid] = dict(source_id=sid, status='ok', n_transits=len(p))
            else:
                ing_map[sid] = dict(DP.process(sid))
        except Exception as exc:
            ing_map[sid] = dict(source_id=sid, status='error', error=repr(exc))
    if need_ing:
        pd.DataFrame(list(ing_map.values())).to_csv(ing_path, index=False)
    ing_df = pd.DataFrame(list(ing_map.values())) if ing_map else pd.DataFrame(columns=['source_id', 'status'])
    ok_ids = sorted(ing_df.loc[ing_df.status.eq('ok'), 'source_id'].tolist())
    print(f'INGESTED: ok={len(ok_ids)}/{len(paired)}, counts={ing_df.status.value_counts().to_dict()}', flush=True)
    if args.ingest_only:
        return

    # Step 2: Score in parallel
    shards_dir = V / 'shards'
    shards_dir.mkdir(parents=True, exist_ok=True)
    todo = [sid for sid in ok_ids if not (shards_dir / f'{sid}.json').exists()]
    print(f'SCORING TODO: {len(todo)}/{len(ok_ids)}', flush=True)
    errs = 0
    if todo:
        with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {
                ex.submit(_score_one, (str(data_root), str(repo_root), rel_data, rel_val, sid, deadline)): sid
                for sid in todo
            }
            for fut in cf.as_completed(futs):
                sid, st, rec = fut.result()
                if st == 'deferred':
                    continue
                if st == 'error':
                    errs += 1
                    print(f'  ERROR {sid}: {rec.get("error")}', flush=True)
                elif rec.get('p13_screened') or rec.get('p12b_screened') or rec.get('wide_after_orbit'):
                    print(f'  HIT/AO {sid}: w_ao={rec.get("wide_after_orbit")} p10={rec.get("influence_screened")} p12b={rec.get("p12b_screened")} p13_ao={rec.get("p13_uw_after_orbit")} p13={rec.get("p13_screened")}', flush=True)

    rows = [json.loads(p.read_text()) for p in sorted(shards_dir.glob('*.json'))]
    if rows:
        out_df = sample[['source_id', 'field', 'group', 'ra', 'dec', 'phot_g_mean_mag', 'ruwe', 'phot_variable_flag', 'phot_variable_best_class']].merge(
            pd.DataFrame(rows), on='source_id', how='inner',
        )
        out_df.to_csv(V / 'scores.csv', index=False)
        print(f'DONE in {time.time()-t0:.1f}s: scored={len(out_df)}/{len(ok_ids)}, errors={errs}', flush=True)
        for col, label in [
            ('old_final_flag', 'Orig'),
            ('wide_after_orbit', 'Wide+Orbit'),
            ('conditional_predictive', 'P9'),
            ('influence_screened', 'P10'),
            ('p12_screened', 'P12'),
            ('p12b_screened', 'P12b'),
            ('p13_uw_after_orbit', 'P13_UW+Orbit'),
            ('p13_screened', 'P13'),
        ]:
            if col in out_df.columns:
                n = int(out_df[col].astype('boolean').fillna(False).sum())
                print(f'  {label:13s}: {n}/{len(out_df)}', flush=True)
        if out_df['p13_status'].eq('error').any() if 'p13_status' in out_df.columns else False:
            print('P13 ERRORS:', int(out_df['p13_status'].eq('error').sum()), flush=True)
        if out_df['p13_status'].eq('unevaluable').any() if 'p13_status' in out_df.columns else False:
            print('P13 UNEVALUABLE:', int(out_df['p13_status'].eq('unevaluable').sum()), flush=True)


if __name__ == '__main__':
    main()
