"""Phase 12 disjoint Gaia DR4 holdout catalogue & DataLink acquisition (F13-F18).

Fetches 6 strictly disjoint 2-degree cones spanning Galactic latitudes |b| ~ 1.4 to 57.6 deg,
including `gaiadr4.ap_xp` GSP-Phot/FLAME distance and radius posteriors for the Galactic
physical selection function. Does NOT modify any Phase 1-11 sample or manifest.
"""
import argparse
import concurrent.futures as cf
import hashlib
import io
import json
import sys
import time
from pathlib import Path
import pandas as pd

FIELDS = [
    ('F13',  45.0, +20.0),  # l=159.8, b=-33.5 (mid-lat anti-center)
    ('F14', 120.0,  +5.0),  # l=216.3, b=+17.5 (low-mid outer disk)
    ('F15', 145.0, +60.0),  # l=153.9, b=+43.9 (high-lat northern disk/halo)
    ('F16', 215.0, -15.0),  # l=332.6, b=+42.7 (high-mid inner sky)
    ('F17', 302.0, +30.0),  # l= 68.0, b= -1.4 (crowded Galactic plane)
    ('F18', 350.0, -55.0),  # l=327.5, b=-57.6 (high-lat southern halo)
]

GROUPS = [
    ('stable', 16, "gs.phot_variable_flag='NON_VARIABLE'"),
    ('unclassified', 12, "gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL"),
    ('classified', 8, "gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('MICROLENSING')"),
]

CELLS = [(f, k, ra, dec, n, where, 50_000_000) for f, ra, dec in FIELDS for k, n, where in GROUPS]


def build_query(cell, limit):
    f, k, ra, dec, n, clause, _ = cell
    tcut, rcut = (45, 1.4) if k == 'stable' else (30, 2.0)
    cond = (
        f"1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',{ra},{dec},2.0)) "
        f"AND gs.phot_g_mean_mag BETWEEN 15 AND 19 "
        f"AND gs.astrometric_matched_transits>={tcut} AND gs.ruwe<{rcut} "
        f"AND {clause} "
        f"AND sf.has_epoch_photometry='true' AND sf.has_epoch_astrometry='true'"
    )
    if limit:
        cond += f" AND gs.random_index < {limit}"
    return (
        f"SELECT TOP {n} gs.source_id, gs.ra, gs.dec, gs.parallax, gs.parallax_error, "
        f"gs.pmra, gs.pmdec, gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, "
        f"gs.ruwe, gs.astrometric_matched_transits, gs.phot_variable_flag, "
        f"gs.phot_variable_best_class, gs.random_index, "
        f"ap.distance_gspphot, ap.distance_gspphot_lower, ap.distance_gspphot_upper, "
        f"ap.radius_gspphot, ap.radius_gspphot_lower, ap.radius_gspphot_upper, "
        f"ap.radius_flame, ap.radius_flame_lower, ap.radius_flame_upper, "
        f"ap.ag_gspphot, ap.logg_gspphot "
        f"FROM gaiadr4.gaia_source AS gs "
        f"JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id "
        f"LEFT JOIN gaiadr4.ap_xp AS ap ON gs.source_id=ap.source_id "
        f"WHERE {cond} ORDER BY gs.random_index"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data-root', default='/home/antigravity/ellis_work/Ellis_Wormhole')
    ap.add_argument('--skip-datalink', action='store_true')
    ap.add_argument('--batch-workers', type=int, default=6)
    args = ap.parse_args()

    root = Path(args.data_root).resolve()
    sys.path.insert(0, str(root / '02_code'))
    import phase7_catalogue as Q
    import phase6_pilot as B
    from phase10_catalogue import denied

    V = root / '03_validation/phase12_holdout'
    D = root / '01_data/phase12'
    C = D / 'catalogue'
    (V / 'jobs').mkdir(parents=True, exist_ok=True)
    (V / 'real').mkdir(parents=True, exist_ok=True)
    C.mkdir(parents=True, exist_ok=True)
    (D / 'raw').mkdir(parents=True, exist_ok=True)
    (D / 'batches').mkdir(parents=True, exist_ok=True)

    Q.V = V; Q.D = D; Q.C = C; Q.query = build_query
    B.D = D; B.R = D / 'raw'; B.B = D / 'batches'; B.C = C; B.V = V

    prior = {'4511290951726598656'}
    for p in (root / '01_data').glob('*/sample.csv'):
        if p.parent != D:
            prior.update(pd.read_csv(p, dtype={'source_id': str}).source_id)

    def fetch_cell(cell):
        out = []
        for lim in [50_000_000, 500_000_000, None]:
            r = Q.one(cell, lim)
            out.append(dict(r))
            if r['status'] == 'submit_failed' and not denied(r):
                r = Q.one(cell, lim)
                out.append(dict(r))
            if r['status'] != 'short_prefix':
                break
        return out

    logs = []
    with cf.ThreadPoolExecutor(max_workers=4) as pool:
        for fut in cf.as_completed([pool.submit(fetch_cell, z) for z in CELLS]):
            res = fut.result()
            logs += res
            Q.save(V / 'catalogue_manifest.json', logs)
            print('CAT', res[-1]['field'], res[-1]['group'], res[-1]['status'], res[-1].get('n'), res[-1].get('error', ''), flush=True)

    frames = []
    for f, k, *_ in CELLS:
        p = C / f'{f}_{k}.csv'
        if p.exists():
            t = pd.read_csv(p, dtype={'source_id': str})
            t['field'] = f
            t['group'] = k
            t['previously_seen'] = t.source_id.isin(prior)
            frames.append(t)
    t = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=['source_id', 'field', 'group', 'previously_seen'])
    assert t.source_id.is_unique
    t.to_csv(D / 'sample.csv', index=False)
    ids = t.loc[t.previously_seen.eq(False), 'source_id'].tolist()
    print('SELECTED', len(ids), '/', sum(z[4] for z in CELLS), 'overlap:', int(t.previously_seen.sum()), flush=True)
    if args.skip_datalink:
        return

    products = ['epoch_photometry', 'epoch_astrometry']
    bpath = V / 'real/batch_manifest.json'
    blogs = json.loads(bpath.read_text()) if bpath.exists() else []
    received = {(x['source_id'], r['product']) for r in blogs for x in r.get('received', [])}

    def run_batches(jobs):
        with cf.ThreadPoolExecutor(max_workers=args.batch_workers) as pool:
            for fut in cf.as_completed([pool.submit(B.batch, j) for j in jobs]):
                blogs.append(fut.result())
                Q.save(bpath, blogs)

    # First pass in groups of 5 for any missing products
    first_jobs = []
    for prod in products:
        rem = [i for i in ids if (i, prod) not in received]
        first_jobs += [(rem[i:i + 5], prod) for i in range(0, len(rem), 5)]
    if first_jobs:
        run_batches(first_jobs)
    received = {(x['source_id'], r['product']) for r in blogs for x in r.get('received', [])}

    # Retry pass in groups of 3 if not policy-denied
    if blogs and not all(denied(r) for r in blogs):
        retry_jobs = []
        for prod in products:
            rem = [i for i in ids if (i, prod) not in received]
            retry_jobs += [(rem[i:i + 3], prod) for i in range(0, len(rem), 3)]
        if retry_jobs:
            run_batches(retry_jobs)

    Q.save(bpath, blogs)
    received = {(x['source_id'], r['product']) for r in blogs for x in r.get('received', [])}
    acq = pd.DataFrame([
        dict(
            source_id=r.source_id,
            field=r.field,
            group=r.group,
            previously_seen=bool(r.previously_seen),
            has_phot=(r.source_id, 'epoch_photometry') in received,
            has_ast=(r.source_id, 'epoch_astrometry') in received,
        )
        for r in t.itertuples()
    ])
    acq.to_csv(V / 'real/acquisition_audit.csv', index=False)
    n_pairs = sum((i, products[0]) in received and (i, products[1]) in received for i in ids)
    print('ACQUISITION_DONE', len(ids), 'pairs', n_pairs, flush=True)


if __name__ == '__main__':
    main()
