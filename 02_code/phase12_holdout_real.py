"""Blind prospective scoring of acquired F13-F18 Gaia DR4 sources under frozen P1-P12b tiers.

Preserves all Phase 1-11 scores and adds `p12_screened` (frozen Phase 12) and
`p12b_screened` (frozen Phase 12b addendum) alongside every source.
"""
import argparse
import hashlib
import json
import sys
import time
import traceback
from pathlib import Path
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data-root', default='/home/antigravity/ellis_work/Ellis_Wormhole')
    ap.add_argument('--repo-root', default='/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
    args = ap.parse_args()

    root = Path(args.data_root).resolve()
    repo = Path(args.repo_root).resolve()
    sys.path.insert(0, str(root / '02_code'))
    sys.path.append(str(repo / '02_code'))
    import dev_fit as F
    import dev_prepare as P
    import phase8_detector as P8
    import phase9_detector as P9
    import phase10_influence as P10
    import phase12b_detector as P12B_DET
    from phase6_wide import Wide

    D = root / '01_data/phase12'
    V = root / '03_validation/phase12_holdout/real'
    V.mkdir(parents=True, exist_ok=True)
    F.D = D; P.D = D; P.R = D / 'raw'; P.O = D / 'derived'

    # Verify frozen Phase 12 & 12b checksums before scoring any real source.
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    for mf in ['frozen_code.json', 'p12b_frozen_code.json']:
        for name, h in json.loads((repo / '03_validation/phase12' / mf).read_text()).items():
            cand = (repo / '02_code' / name) if name.startswith('phase12') else (root / '02_code' / name)
            assert sha(cand) == h, f'Hash mismatch on {name}'

    acq = pd.read_csv(V / 'acquisition_audit.csv', dtype={'source_id': str})
    ids = acq.loc[acq.has_phot.eq(True) & acq.has_ast.eq(True) & acq.previously_seen.eq(False), 'source_id'].tolist()
    bmanifest = json.loads((V / 'batch_manifest.json').read_text())
    available = {(x['source_id'], rec['product']): x for rec in bmanifest for x in rec.get('received', [])}

    ip = V / 'ingest.csv'
    sp = V / 'scores.csv'
    fp = V / 'fit_failures.csv'
    ig = pd.read_csv(ip, dtype={'source_id': str}).to_dict('records') if ip.exists() else []
    rows = pd.read_csv(sp, dtype={'source_id': str, 'old_drop_transit': str, 'wide_drop_transit': str}, low_memory=False).to_dict('records') if sp.exists() else []
    fails = pd.read_csv(fp, dtype={'source_id': str}).to_dict('records') if fp.exists() else []
    ig_map = {r['source_id']: r for r in ig}
    done = {r['source_id'] for r in rows + fails} | {r['source_id'] for r in ig if r['status'] != 'ok'}

    print(f'REAL_F13_F18 total_pairs={len(ids)} already_done={len(done)}', flush=True)
    for idx, sid in enumerate(sorted(set(ids) - done), 1):
        try:
            for prod in ['epoch_photometry', 'epoch_astrometry']:
                x = available[(sid, prod)]
                assert sha(root / x['file']) == x['sha256'], f'corrupt raw {sid} {prod}'
            if sid not in ig_map:
                x = P.process(sid)
                ig_map[sid] = x
                ig = list(ig_map.values())
                pd.DataFrame(ig).to_csv(ip, index=False)
            else:
                x = ig_map[sid]
            if x['status'] != 'ok':
                print(f'[{idx}] INGEST_SKIP {sid} {x["status"]}', flush=True)
                continue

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
                source_id=sid,
                n_transits=len(s.p),
                n_agis_transits=len(aq),
                agis_ccd_fraction=float(c.agis.mean()),
                total_seconds=round(time.monotonic() - t0, 2),
                **ref, **z8, **z9, **z10, **z12,
            )
            rows.append(rec)
            pd.DataFrame(rows).to_csv(sp, index=False)
            print(
                f"[{idx}] SCORE {sid} orig={int(rec['old_final_flag'])} "
                f"w={int(rec['wide_after_orbit'])} p8={int(rec['predictive_screened'])} "
                f"p9={int(rec['conditional_predictive'])} p10={int(rec['influence_screened'])} "
                f"p12={int(rec['p12_screened'])} p12b={int(rec['p12b_screened'])} "
                f"({rec['total_seconds']}s)",
                flush=True,
            )
        except Exception as exc:
            fails.append(dict(source_id=sid, fit_error=repr(exc), traceback=traceback.format_exc()))
            pd.DataFrame(fails).to_csv(fp, index=False)
            print(f'[{idx}] FAIL {sid}: {exc!r}', flush=True)
        finally:
            F.D = D

    pd.DataFrame(list(ig_map.values())).to_csv(ip, index=False)
    pd.DataFrame(rows).to_csv(sp, index=False)
    pd.DataFrame(fails, columns=['source_id', 'fit_error', 'traceback'] if not fails else None).to_csv(fp, index=False)

    acq['ingested'] = acq.source_id.isin({k for k, v in ig_map.items() if v['status'] == 'ok'})
    acq['scored'] = acq.source_id.isin({r['source_id'] for r in rows})
    acq.to_csv(V / 'audit.csv', index=False)
    print(f'REAL_F13_F18_DONE selected={len(acq)} ingested={int(acq.ingested.sum())} scored={len(rows)} fails={len(fails)}', flush=True)


if __name__ == '__main__':
    main()
