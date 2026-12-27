"""Phase 13 paired blind validation on disjoint F19-F24 Gaia DR4 holdout.

Evaluates BOTH locked Phase 12b (`p12b_screened`) and locked Phase 13 (`p13_screened`)
— plus frozen P8, P9, P10, P12 — side-by-side on the exact same Galactic-prior draws
across all complete F19-F24 stable-labelled Gaia DR4 cadences (10^4-10^7 km, 3 matched
Ellis/point pairs + 8 nuisance families including DPAC-like `scan_correlated_h3`).

Uses atomic per-source shards and a soft wall-clock budget for clean resumption.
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

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / '02_code'))
import phase12_galactic_sim as G12

FAMILIES = G12.FAMILIES
R_DECADES = G12.R_DECADES


def rng_for(sid, family, rep):
    key = f'phase13b-transfer-locked-20261228:{sid}:{family}:{rep}'
    return np.random.default_rng(int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], 'big'))


def build_draws(data_root):
    sys.path.insert(0, str(data_root / '02_code'))
    import dev_fit as F
    import phase11_simulate as S11
    from phase4_physics import theta_mas, MAS, PC, RSUN
    from phase6_develop import draw_until

    D = data_root / '01_data/phase13_hunt'
    V_real = data_root / '03_validation/phase13_hunt/real'
    sample = pd.read_csv(D / 'sample.csv', dtype={'source_id': str})
    ingest = pd.read_csv(V_real / 'ingest.csv', dtype={'source_id': str})
    ok_ids = set(ingest.loc[ingest.status.eq('ok'), 'source_id'])
    cad = sample[
        sample.group.eq('stable')
        & sample.previously_seen.eq(False)
        & sample.source_id.isin(ok_ids)
    ].sort_values(['field','random_index','source_id']).groupby('field',sort=True).head(2).sort_values('source_id').reset_index(drop=True)
    assert len(cad)==16 and set(cad.groupby('field').size())=={2}

    rows = []
    F.D = D
    for rec in cad.to_dict('records'):
        sid = rec['source_id']
        l_deg, b_deg = G12.gal_lb(float(rec['ra']), float(rec['dec']))
        p, a = F.load(sid)
        base_meta = dict(
            source_id=sid, field=rec['field'], group=rec['group'],
            data_dir='01_data/phase13_hunt',
            phot_g_mean_mag=float(rec['phot_g_mean_mag']),
            gal_l=l_deg, gal_b=b_deg, abs_b=abs(b_deg),
        )
        for k in R_DECADES:
            pr = G12.physical_draw(
                rng_for(sid, f'phys_{k}', 0), p, rec, k, l_deg, b_deg,
                theta_mas, MAS, PC, RSUN, draw_until,
            )
            pr['uw_in_bounds'] = bool(
                5.0 <= pr['true_tE'] <= 3000.0
                and pr['true_piE'] <= 3.0
                and pr['true_thetaE'] <= 100.0
            )
            for truth in ['ellis', 'point']:
                rows.append(dict(**base_meta, trial=f'r{k}_0_{truth}', truth=truth, **pr))
        for fam in FAMILIES:
            nr = S11.nuisance(
                rng_for(sid, fam, 0), p, a,
                'scan_correlated' if fam == 'scan_correlated_h3' else fam,
            )
            rows.append(dict(**base_meta, trial=f'{fam}_0', truth=fam, **nr))
    return cad, pd.DataFrame(rows)


def _worker(args):
    data_root, repo_root, sid, records, deadline = args
    data_root = Path(data_root)
    repo_root = Path(repo_root)
    sys.path.insert(0, str(data_root / '02_code'))
    if str(repo_root / '02_code') not in sys.path:
        sys.path.append(str(repo_root / '02_code'))
    import dev_fit as F
    import phase8_detector as P8
    import phase9_detector as P9
    import phase10_influence as P10
    import phase11_simulate as S11
    import phase12b_detector as P12B_DET
    import phase13_fitter as UW
    import phase13_detector as P13D
    import phase13b_detector as P13B
    from phase6_wide import Wide

    V = data_root / '03_validation/phase13b_transfer/sim'
    dat = data_root / records[0]['data_dir']
    F.D = dat
    s = F.Search(sid, 1.0, 1.0)
    c = P8.ccd_data(s, dat, sid)
    W = Wide(s)
    uw_obj = UW.UltraWide(s, te_max=P13D.TE_MAX, thmax=P13D.THMAX, pie_max=P13D.PIE_MAX)
    _, aq = P8.quality_tables(s, c)
    shard = V / 'shards' / f'{sid}.csv'
    rows = (
        pd.read_csv(shard, dtype={'source_id': str, 'trial': str, 'old_drop_transit': str, 'wide_drop_transit': str, 'p13_uw_drop_transit': str}, low_memory=False).to_dict('records')
        if shard.exists() else []
    )
    done = {r['trial'] for r in rows}
    errors = []
    added = 0

    for r in records:
        if r['trial'] in done:
            continue
        if time.time() >= deadline:
            break
        try:
            ep = V / 'evidence' / f"{sid}_{r['trial']}"
            ratio, shift = G12.gen_signal(s, c, r, S11, P8)
            f = s.ft + s.fbase * (ratio - 1.0)
            alshift = P8.convert_shift(c, shift, s.a.transit_id)
            w = s.wa + alshift

            n_g_3sig = int(np.sum(np.abs(s.fbase * (ratio - 1.0)) / s.sf >= 3.0))
            n_al_3sig = int(np.sum(np.abs(alshift) / s.sw >= 3.0))
            phys_vis = bool(n_g_3sig >= 2 or n_al_3sig >= 2)

            out_inj = V / 'injections'
            out_inj.mkdir(parents=True, exist_ok=True)
            ip = out_inj / f"{sid}_{r['trial']}.npz"
            tmp = ip.with_suffix('.tmp')
            with tmp.open('wb') as of:
                np.savez_compressed(of, ratio=ratio, ccd_shift=shift, G_flux=f, AL=w, al_shift=alshift)
            tmp.replace(ip)
            inj_sha = hashlib.sha256(ip.read_bytes()).hexdigest()

            # Exact locked P8 -> P9 -> P10 -> P12 -> P12b
            old = s.compare(f, w, 'joint')
            ref, q = P8.reference(s, sid, f, w, dat, W)
            z8 = P8.screen(s, sid, f, w, c, shift, q, ref, dat, ep)
            z9 = P9.screen(s, sid, f, w, c, shift, q, ref, dat, z8, ep)
            z10 = P10.screen(s, sid, f, c, shift, dat, z9, ep)
            z12 = P12B_DET.screen(s, sid, f, w, c, shift, dat, {**ref, **z8, **z9, **z10}, ep)

            # Bit-identical cache for model-independent Dips(s,f,w) and Orbit(s,f,w)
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
                # Locked P13 (parallel, zero modification to P8-P12b)
                z13 = P13B.screen(
                    s, sid, f, w, c, shift, dat,
                    prev_old=old, prev_wide=q, evidence=ep, uw_obj=uw_obj,
                )
            finally:
                P13D.Dips, P13D.Orbit = orig_dip_cls, orig_orb_cls

            rec = dict(
                **r, **ref, **z8, **z9, **z10, **z12, **z13,
                n_g_3sig=n_g_3sig, n_al_3sig=n_al_3sig, phys_visible=phys_vis,
                n_transits=len(s.a), n_agis_transits=len(aq),
                agis_ccd_fraction=float(c.agis.mean()),
                injection_sha256=inj_sha,
                injection_path=str(ip.relative_to(data_root)),
            )
            rows.append(rec)
            added += 1
            # Flush atomically after each event so progress is never lost
            shard.parent.mkdir(parents=True, exist_ok=True)
            tmps = shard.with_suffix('.tmp')
            pd.DataFrame(rows).to_csv(tmps, index=False)
            tmps.replace(shard)
        except Exception as exc:
            errors.append(dict(source_id=sid, trial=r['trial'], error=repr(exc), trace=traceback.format_exc()))

    if errors:
        ef = V / 'errors' / f'{sid}.json'
        ef.parent.mkdir(parents=True, exist_ok=True)
        ef.write_text(json.dumps(errors, indent=2))
    return sid, added, len(rows), len(errors)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data-root', default='/home/antigravity/ellis_work/Ellis_Wormhole')
    ap.add_argument('--repo-root', default='/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--budget', type=float, default=400.0)
    ap.add_argument('--draw-only', action='store_true')
    args = ap.parse_args()

    t0 = time.time()
    data_root = Path(args.data_root).resolve()
    repo_root = Path(args.repo_root).resolve()
    V = data_root / '03_validation/phase13b_transfer/sim'
    V.mkdir(parents=True, exist_ok=True)
    (V / 'shards').mkdir(parents=True, exist_ok=True)

    # Verify locked Phase 13 code + protocol hashes BEFORE scoring
    p13_fc = json.loads((repo_root / '03_validation/phase13b/frozen_code.json').read_text())
    for name, expected in p13_fc.items():
        actual = hashlib.sha256((repo_root / '02_code' / name).read_bytes()).hexdigest()
        assert actual == expected, f'LOCK BROKEN: {name}'
    p13_ph = (repo_root / '03_validation/phase13b/protocol_sha256.txt').read_text().strip().split()[0]
    assert hashlib.sha256((repo_root / '03_validation/phase13b/PROTOCOL.md').read_bytes()).hexdigest() == p13_ph

    dpath = V / 'draws.csv'
    cpath = V / 'cadences.csv'
    if dpath.exists() and cpath.exists():
        cad = pd.read_csv(cpath, dtype={'source_id': str})
        draws = pd.read_csv(dpath, dtype={'source_id': str, 'trial': str})
    else:
        cad, draws = build_draws(data_root)
        cad.to_csv(cpath, index=False)
        draws.to_csv(dpath, index=False)
        sha = hashlib.sha256(dpath.read_bytes()).hexdigest()
        (V / 'draws_manifest.json').write_text(json.dumps(dict(
            n_cadences=len(cad), n_draws=len(draws),
            n_ellis=int((draws.truth == 'ellis').sum()),
            n_non_ellis=int((draws.truth != 'ellis').sum()),
            draws_sha256=sha,
        ), indent=2))
    print(f'DRAWS READY: {len(cad)} cadences, {len(draws)} events (Ellis={(draws.truth=="ellis").sum()}, NE={(draws.truth!="ellis").sum()})', flush=True)
    if args.draw_only:
        return

    expected_per = draws.groupby('source_id').size().to_dict()
    todo = []
    done_total = 0
    for sid, g in draws.groupby('source_id', sort=True):
        sp = V / 'shards' / f'{sid}.csv'
        if sp.exists():
            nd = len(pd.read_csv(sp, usecols=['trial']))
            done_total += nd
            if nd >= expected_per[sid]:
                continue
        todo.append((str(data_root), str(repo_root), sid, g.to_dict('records'), time.time() + args.budget))
    print(f'PROGRESS BEFORE: {done_total}/{len(draws)} (sources remaining: {len(todo)})', flush=True)

    n_err = 0
    if todo:
        with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(_worker, item) for item in todo]
            for fut in cf.as_completed(futs):
                sid, added, total_s, errs = fut.result()
                n_err += errs
                if added or errs:
                    print(f'  {sid}: +{added} ({total_s}/{expected_per[sid]}), errors={errs}', flush=True)

    # Merge completed shards
    parts = [pd.read_csv(p, dtype={'source_id': str, 'trial': str}, low_memory=False) for p in sorted((V / 'shards').glob('*.csv'))]
    merged = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if len(merged):
        merged.to_csv(V / 'injection_scores.csv', index=False)
    print(f'DONE in {time.time()-t0:.1f}s: {len(merged)}/{len(draws)} events, errors={n_err}', flush=True)
    if len(merged):
        e = merged[merged.truth == 'ellis']
        ne = merged[merged.truth != 'ellis']
        for col, label in [
            ('wide_after_orbit', 'Wide+Orbit'),
            ('conditional_predictive', 'P9'),
            ('influence_screened', 'P10'),
            ('p12_screened', 'P12'),
            ('p12b_screened', 'P12b'),
            ('p13b_screened', 'P13b'),
        ]:
            ev = int(e[col].astype('boolean').fillna(False).sum())
            nv = int(ne[col].astype('boolean').fillna(False).sum())
            print(f'  {label:11s}: Ellis={ev:3d}/{len(e)} ({100*ev/max(len(e),1):.2f}%) | NE={nv:3d}/{len(ne)} ({100*nv/max(len(ne),1):.2f}%)', flush=True)


if __name__ == '__main__':
    main()
