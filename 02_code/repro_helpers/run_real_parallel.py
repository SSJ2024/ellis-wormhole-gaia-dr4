"""Parallel 4-worker finisher for remaining F13-F18 real Gaia DR4 sources."""
import concurrent.futures as cf
import hashlib
import json
import sys
import time
import traceback
from pathlib import Path
import pandas as pd

ROOT = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
REPO = Path('/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
D = ROOT / '01_data/phase12'
V = ROOT / '03_validation/phase12_holdout/real'


def score_one(args):
    sid, avail = args
    sys.path.insert(0, str(ROOT / '02_code'))
    sys.path.append(str(REPO / '02_code'))
    import dev_fit as F
    import dev_prepare as P
    import phase8_detector as P8
    import phase9_detector as P9
    import phase10_influence as P10
    import phase12b_detector as P12B_DET
    from phase6_wide import Wide

    F.D = D; P.D = D; P.R = D / 'raw'; P.O = D / 'derived'
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    try:
        for prod in ['epoch_photometry', 'epoch_astrometry']:
            x = avail[prod]
            assert sha(ROOT / x['file']) == x['sha256'], f'corrupt {sid} {prod}'
        ing = P.process(sid)
        if ing['status'] != 'ok':
            return ('ingest_skip', sid, ing, None)
        s = F.Search(sid, 1.0, 1.0)
        c = P8.ccd_data(s, D, sid)
        W = Wide(s)
        _, aq = P8.quality_tables(s, c)
        ep = V / sid
        t0 = time.monotonic()
        ref, q = P8.reference(s, sid, s.ft, s.wa, D, W)
        zero_shift = c.index.to_numpy(dtype=float) * 0.0
        z8 = P8.screen(s, sid, s.ft, s.wa, c, zero_shift, q, ref, D, ep)
        z9 = P9.screen(s, sid, s.ft, s.wa, c, zero_shift, q, ref, D, z8, ep)
        z10 = P10.screen(s, sid, s.ft, c, zero_shift, D, z9, ep)
        z12 = P12B_DET.screen(s, sid, s.ft, s.wa, c, zero_shift, D, {**ref, **z8, **z9, **z10}, ep)
        rec = dict(
            source_id=sid, n_transits=len(s.p), n_agis_transits=len(aq),
            agis_ccd_fraction=float(c.agis.mean()),
            total_seconds=round(time.monotonic() - t0, 2),
            **ref, **z8, **z9, **z10, **z12,
        )
        return ('ok', sid, ing, rec)
    except Exception as exc:
        return ('fail', sid, None, dict(source_id=sid, fit_error=repr(exc), traceback=traceback.format_exc()))


def main():
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    for mf in ['frozen_code.json', 'p12b_frozen_code.json']:
        for name, h in json.loads((REPO / '03_validation/phase12' / mf).read_text()).items():
            cand = (REPO / '02_code' / name) if name.startswith('phase12') else (ROOT / '02_code' / name)
            assert sha(cand) == h, f'Hash mismatch on {name}'

    acq = pd.read_csv(V / 'acquisition_audit.csv', dtype={'source_id': str})
    ids = acq.loc[acq.has_phot.eq(True) & acq.has_ast.eq(True) & acq.previously_seen.eq(False), 'source_id'].tolist()
    bmanifest = json.loads((V / 'batch_manifest.json').read_text())
    available = {(x['source_id'], rec['product']): x for rec in bmanifest for x in rec.get('received', [])}

    ip = V / 'ingest.csv'; sp = V / 'scores.csv'; fp = V / 'fit_failures.csv'
    ig = pd.read_csv(ip, dtype={'source_id': str}).to_dict('records') if ip.exists() else []
    rows = pd.read_csv(sp, dtype={'source_id': str, 'old_drop_transit': str, 'wide_drop_transit': str}, low_memory=False).to_dict('records') if sp.exists() else []
    fails = pd.read_csv(fp, dtype={'source_id': str}).to_dict('records') if fp.exists() else []
    ig_map = {r['source_id']: r for r in ig}
    done = {r['source_id'] for r in rows + fails} | {r['source_id'] for r in ig if r['status'] != 'ok'}
    todo = [(sid, {'epoch_photometry': available[(sid, 'epoch_photometry')], 'epoch_astrometry': available[(sid, 'epoch_astrometry')]}) for sid in sorted(set(ids) - done)]
    print(f'REAL_PARALLEL total={len(ids)} already_done={len(done)} todo={len(todo)}', flush=True)

    t0 = time.time()
    with cf.ProcessPoolExecutor(max_workers=4) as pool:
        for i, (kind, sid, ing, rec) in enumerate(pool.map(score_one, todo), 1):
            if ing is not None:
                ig_map[sid] = ing
            if kind == 'ok':
                rows.append(rec)
                print(f"[{i}/{len(todo)}] SCORE {sid} orig={int(rec['old_final_flag'])} w={int(rec['wide_after_orbit'])} p9={int(rec['conditional_predictive'])} p10={int(rec['influence_screened'])} p12={int(rec['p12_screened'])} p12b={int(rec['p12b_screened'])} ({rec['total_seconds']}s)", flush=True)
            elif kind == 'ingest_skip':
                print(f"[{i}/{len(todo)}] INGEST_SKIP {sid} {ing['status']}", flush=True)
            else:
                fails.append(rec)
                print(f"[{i}/{len(todo)}] FAIL {sid}: {rec['fit_error']}", flush=True)
            if i % 10 == 0:
                pd.DataFrame(list(ig_map.values())).to_csv(ip, index=False)
                pd.DataFrame(rows).to_csv(sp, index=False)
                pd.DataFrame(fails, columns=['source_id', 'fit_error', 'traceback'] if not fails else None).to_csv(fp, index=False)

    pd.DataFrame(list(ig_map.values())).to_csv(ip, index=False)
    pd.DataFrame(rows).to_csv(sp, index=False)
    pd.DataFrame(fails, columns=['source_id', 'fit_error', 'traceback'] if not fails else None).to_csv(fp, index=False)
    acq['ingested'] = acq.source_id.isin({k for k, v in ig_map.items() if v['status'] == 'ok'})
    acq['scored'] = acq.source_id.isin({r['source_id'] for r in rows})
    acq.to_csv(V / 'audit.csv', index=False)
    print(f'REAL_PARALLEL_DONE selected={len(acq)} ingested={int(acq.ingested.sum())} scored={len(rows)} fails={len(fails)} elapsed={time.time()-t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
