"""Two-stage fast ESA Gaia DR4 hunt acquirer (bypasses 60s anonymous JOIN timeout).

Stage 1: Query `gaiadr4.gaia_source` alone on compact cones (0.6-1.5 deg), no JOIN, no ORDER BY.
Stage 2: Filter `has_epoch_photometry` & `has_epoch_astrometry` via `all_source_flags WHERE source_id IN (...)`
         and enrich with `gaiadr4.ap_xp WHERE source_id IN (...)`.
Stage 3: Gentle DataLink downloads (`batch_workers=2`, batch sizes 5 -> 3 -> 2).
"""
import argparse
import concurrent.futures as cf
import io
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path('/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
DATA = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
TAP_SYNC = 'https://gea.esac.esa.int/tap-server/tap/sync'

# All >= 15.1 deg from F1-F24, pilot, dev_ac, bulge, near_Iz and from each other
FIELDS = [
    ('F25', 270.0, -50.0, 0.7),  # l=342.9, b=-12.8
    ('F26', 306.0, +12.0, 0.7),  # l= 54.8, b=-14.3
    ('F27', 232.0, -30.0, 0.8),  # l=339.0, b=+21.7
    ('F28', 298.0, -18.0, 0.8),  # l= 22.9, b=-21.2
    ('F29', 156.0, -38.0, 0.8),  # l=273.4, b=+16.3
    ('F30', 105.0, +35.0, 1.0),  # l=181.7, b=+16.8
    ('F31',  55.0, -15.0, 1.5),  # l=204.5, b=-49.1
    ('F32', 220.0, +20.0, 1.5),  # l= 22.8, b=+64.2
]
GROUPS = [
    ('stable', 8, "phot_variable_flag='NON_VARIABLE'"),
    ('unclassified', 32, "phot_variable_flag IN ('VARIABLE','POSSIBLE') AND phot_variable_best_class IS NULL"),
    ('classified', 10, "phot_variable_flag='VARIABLE' AND phot_variable_best_class IS NOT NULL AND phot_variable_best_class NOT IN ('MICROLENSING')"),
]


def tap_csv(query, timeout=35):
    data = urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': query}).encode()
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP_SYNC, data=data), timeout=timeout) as r:
                raw = r.read().decode()
            if raw.lstrip().startswith('<'):
                time.sleep(2.0 * (attempt + 1))
                continue
            return pd.read_csv(io.StringIO(raw), dtype={'source_id': str})
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError('TAP returned HTML/error 3 times')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--skip-datalink', action='store_true')
    ap.add_argument('--skip-catalogue', action='store_true')
    ap.add_argument('--batch-workers', type=int, default=2)
    ap.add_argument('--budget', type=float, default=400.0)
    args = ap.parse_args()
    deadline = time.time() + args.budget

    D = DATA / '01_data/phase13_hunt'
    V = DATA / '03_validation/phase13_hunt'
    C = D / 'catalogue'
    C.mkdir(parents=True, exist_ok=True)
    (V / 'real').mkdir(parents=True, exist_ok=True)
    (D / 'raw').mkdir(parents=True, exist_ok=True)
    (D / 'batches').mkdir(parents=True, exist_ok=True)

    prior = {'4511290951726598656'}
    for p in (DATA / '01_data').glob('*/sample.csv'):
        if p.parent != D:
            prior.update(pd.read_csv(p, dtype={'source_id': str}).source_id)

    if not args.skip_catalogue:
        for fn, ra, dec, rad in FIELDS:
            for grp, n, clause in GROUPS:
                cp = C / f'{fn}_{grp}.csv'
                if cp.exists() and len(pd.read_csv(cp)) > 0:
                    continue
                if time.time() >= deadline:
                    break
                tcut, rcut = (45, 1.4) if grp == 'stable' else (30, 2.0)
                top_n = int(n * 1.4) + 4  # slight oversample for epoch-flag filter
                q1 = (
                    f"SELECT TOP {top_n} source_id, ra, dec, parallax, parallax_error, pmra, pmdec, "
                    f"phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe, "
                    f"astrometric_matched_transits, phot_variable_flag, phot_variable_best_class, random_index "
                    f"FROM gaiadr4.gaia_source "
                    f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{rad})) "
                    f"AND phot_g_mean_mag BETWEEN 15 AND 19 "
                    f"AND astrometric_matched_transits>={tcut} AND ruwe<{rcut} AND {clause}"
                )
                try:
                    df = tap_csv(q1, timeout=30)
                    if len(df) == 0:
                        print(f'CAT {fn}_{grp}: 0 rows', flush=True)
                        continue
                    id_list = ','.join(df.source_id.tolist())
                    q_sf = (
                        f"SELECT source_id FROM gaiadr4.all_source_flags "
                        f"WHERE source_id IN ({id_list}) AND has_epoch_photometry='true' AND has_epoch_astrometry='true'"
                    )
                    sf = tap_csv(q_sf, timeout=25)
                    df = df[df.source_id.isin(set(sf.source_id))].head(n).copy()
                    if len(df) == 0:
                        print(f'CAT {fn}_{grp}: 0 after flag filter', flush=True)
                        continue
                    df.to_csv(cp, index=False)
                    print(f'CAT {fn}_{grp}: ok {len(df)}/{n}', flush=True)
                except Exception as exc:
                    print(f'CAT {fn}_{grp}: FAIL {exc}', flush=True)
                time.sleep(0.4)

    frames = []
    for fn, *_ in FIELDS:
        for grp, *_ in GROUPS:
            cp = C / f'{fn}_{grp}.csv'
            if cp.exists():
                t = pd.read_csv(cp, dtype={'source_id': str})
                t['field'] = fn; t['group'] = grp
                t['previously_seen'] = t.source_id.isin(prior)
                frames.append(t)
    samp = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=['source_id', 'field', 'group', 'previously_seen'])
    samp = samp.drop_duplicates('source_id').reset_index(drop=True)
    samp.to_csv(D / 'sample.csv', index=False)
    ids = samp.loc[samp.previously_seen.eq(False), 'source_id'].tolist()
    print(f'SELECTED {len(ids)} / {sum(g[1] for g in GROUPS) * len(FIELDS)} (overlap={int(samp.previously_seen.sum())}, cells={len(frames)}/24)', flush=True)
    if args.skip_datalink or time.time() >= deadline:
        return

    sys.path.insert(0, str(DATA / '02_code'))
    import phase6_pilot as B
    import phase7_catalogue as Q
    from phase10_catalogue import denied
    Q.V = V; Q.D = D; Q.C = C
    B.D = D; B.R = D / 'raw'; B.B = D / 'batches'; B.C = C; B.V = V

    products = ['epoch_photometry', 'epoch_astrometry']
    bpath = V / 'real/batch_manifest.json'
    blogs = json.loads(bpath.read_text()) if bpath.exists() else []
    received = {(x['source_id'], r['product']) for r in blogs for x in r.get('received', [])}

    for bsz, workers in [(5, args.batch_workers), (3, 2), (2, 2)]:
        if time.time() >= deadline:
            break
        jobs = []
        for prod in products:
            rem = [i for i in ids if (i, prod) not in received]
            jobs += [(rem[i:i + bsz], prod) for i in range(0, len(rem), bsz)]
        if not jobs:
            break
        print(f'DATALINK pass batch_size={bsz}, workers={workers}, jobs={len(jobs)}', flush=True)
        def _run(j):
            if time.time() >= deadline:
                return None
            time.sleep(0.3)
            return B.batch(j)
        with cf.ThreadPoolExecutor(max_workers=workers) as pool:
            for fut in cf.as_completed([pool.submit(_run, j) for j in jobs]):
                res = fut.result()
                if res is not None:
                    blogs.append(res)
                    Q.save(bpath, blogs)
        received = {(x['source_id'], r['product']) for r in blogs for x in r.get('received', [])}
        n_pairs = sum((i, products[0]) in received and (i, products[1]) in received for i in ids)
        print(f'  pairs so far: {n_pairs}/{len(ids)}', flush=True)
        if blogs and all(denied(r) for r in blogs):
            break

    acq = pd.DataFrame([
        dict(source_id=r.source_id, field=r.field, group=r.group,
             previously_seen=bool(r.previously_seen),
             has_phot=(r.source_id, 'epoch_photometry') in received,
             has_ast=(r.source_id, 'epoch_astrometry') in received)
        for r in samp.itertuples()
    ])
    acq.to_csv(V / 'real/acquisition_audit.csv', index=False)
    n_pairs = sum((i, products[0]) in received and (i, products[1]) in received for i in ids)
    print(f'ACQUISITION_STATE {len(ids)} pairs={n_pairs}', flush=True)


if __name__ == '__main__':
    main()
