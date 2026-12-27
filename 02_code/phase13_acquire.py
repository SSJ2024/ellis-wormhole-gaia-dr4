"""Phase 13 disjoint Gaia DR4 catalogue + gentle DataLink acquisition.

Supports two strictly disjoint cohorts:
  - `holdout`: F19-F24 (6 x 2-deg cones, >= 17.3 deg from all F1-F18, pilot, dev, bulge, near_Iz).
    16 stable + 12 unclassified + 8 classified = 216 requested (used for blind P12b vs P13 validation).
  - `hunt`: F25-F32 (8 x 2-deg cones, heavily targeting Galactic plane/bulge-edge + control fields,
    all >= 15 deg from all F1-F24, pilot, dev, bulge, near_Iz).
    8 stable + 32 unclassified + 10 classified = 400 requested (used for scaled real Gaia DR4 hunt).

Uses `LEFT JOIN gaiadr4.ap_xp` and gentle DataLink batching (2-3 workers, batch sizes 5 -> 3 -> 2,
0.3s pause) with atomic manifest persistence and a soft wall-clock budget for clean resumption.
"""
import argparse
import concurrent.futures as cf
import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

HOLDOUT_FIELDS = [
    ('F19',  65.0, +45.0),  # l=156.9, b=-3.7
    ('F20', 175.0, -25.0),  # l=283.1, b=+35.1
    ('F21', 248.0, -20.0),  # l=357.5, b=+18.8
    ('F22', 290.0,  +2.0),  # l= 38.0, b=-5.4
    ('F23', 318.0, -35.0),  # l=  9.1, b=-42.9
    ('F24',  25.0, +60.0),  # l=129.0, b=-2.3
]
HOLDOUT_GROUPS = [
    ('stable', 16, "gs.phot_variable_flag='NON_VARIABLE'"),
    ('unclassified', 12, "gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL"),
    ('classified', 8, "gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('MICROLENSING')"),
]

HUNT_FIELDS = [
    ('F25', 270.0, -50.0),  # l=342.9, b=-12.8 (inner bulge edge S, min_sep=20.1)
    ('F26', 306.0, +12.0),  # l= 54.8, b=-14.3 (inner disk edge, min_sep=18.4)
    ('F27', 232.0, -30.0),  # l=339.0, b=+21.7 (inner bulge edge N, min_sep=15.1)
    ('F28', 298.0, -18.0),  # l= 22.9, b=-21.2 (inner disk S, min_sep=21.5)
    ('F29', 156.0, -38.0),  # l=273.4, b=+16.3 (Vela/disk, min_sep=17.1)
    ('F30', 105.0, +35.0),  # l=181.7, b=+16.8 (outer disk mid-lat, min_sep=20.0)
    ('F31',  55.0, -15.0),  # l=204.5, b=-49.1 (south halo control, min_sep=24.6)
    ('F32', 220.0, +20.0),  # l= 22.8, b=+64.2 (north halo control, min_sep=30.4)
]
HUNT_GROUPS = [
    ('stable', 8, "gs.phot_variable_flag='NON_VARIABLE'"),
    ('unclassified', 32, "gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL"),
    ('classified', 10, "gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('MICROLENSING')"),
]


def _sep_deg(ra1, d1, ra2, d2):
    r1, d1, r2, d2 = map(np.deg2rad, [ra1, d1, ra2, d2])
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return float(np.rad2deg(np.arccos(np.clip(c, -1.0, 1.0))))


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
    ap.add_argument('--cohort', choices=['holdout', 'hunt'], required=True)
    ap.add_argument('--data-root', default='/home/antigravity/ellis_work/Ellis_Wormhole')
    ap.add_argument('--skip-datalink', action='store_true')
    ap.add_argument('--skip-catalogue', action='store_true')
    ap.add_argument('--catalogue-only-missing', action='store_true')
    ap.add_argument('--batch-workers', type=int, default=3)
    ap.add_argument('--budget', type=float, default=380.0)
    args = ap.parse_args()
    deadline = time.time() + args.budget

    root = Path(args.data_root).resolve()
    sys.path.insert(0, str(root / '02_code'))
    import phase7_catalogue as Q
    import phase6_pilot as B
    from phase10_catalogue import denied

    if args.cohort == 'holdout':
        fields, groups = HOLDOUT_FIELDS, HOLDOUT_GROUPS
        D = root / '01_data/phase13_holdout'
        V = root / '03_validation/phase13_holdout'
    else:
        fields, groups = HUNT_FIELDS, HUNT_GROUPS
        D = root / '01_data/phase13_hunt'
        V = root / '03_validation/phase13_hunt'

    # Check angular separation against all earlier cones
    prior_cones = [
        ('F1',15,5),('F2',105,-25),('F3',160,25),('F4',230,-45),('F5',270,-15),('F6',325,45),
        ('F7',80.3,-19.8),('F8',285.1,25.3),('F9',15,-35),('F10',135,-45),('F11',190,35),('F12',330,-10),
        ('pilot',266.4,-29.0),('dev_ac',89.8,20.1),('bulge',267.5,-30.0),('near_Iz',281.6,17.2),
        ('F13',45,20),('F14',120,5),('F15',145,60),('F16',215,-15),('F17',302,30),('F18',350,-55),
    ]
    if args.cohort == 'hunt':
        prior_cones = prior_cones + HOLDOUT_FIELDS
    seen = list(prior_cones)
    for fn, fra, fdec in fields:
        ms = min(_sep_deg(fra, fdec, pr, pd_) for _, pr, pd_ in seen)
        assert ms >= 14.0, f'{fn} too close to prior cone ({ms:.2f} deg)!'
        seen.append((fn, fra, fdec))
    print(f'CONES DISJOINT OK ({args.cohort}: {len(fields)} cones, all >=14 deg)', flush=True)

    CELLS = [(f, k, ra, dec, n, where, 50_000_000) for f, ra, dec in fields for k, n, where in groups]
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

    mpath = V / 'catalogue_manifest.json'
    logs = json.loads(mpath.read_text()) if mpath.exists() else []
    done_cells = {(x['field'], x['group']) for x in logs if x.get('status') in ('ok', 'short_full', 'empty')}
    todo_cells = [] if args.skip_catalogue else [z for z in CELLS if not (args.catalogue_only_missing and (C / f'{z[0]}_{z[1]}.csv').exists())]
    if args.catalogue_only_missing and not args.skip_catalogue:
        todo_cells = [z for z in todo_cells if (z[0], z[1]) not in done_cells or not (C / f'{z[0]}_{z[1]}.csv').exists()]

    def fetch_cell(cell):
        out = []
        for lim in [50_000_000, 500_000_000, None]:
            if time.time() >= deadline:
                break
            r = Q.one(cell, lim)
            out.append(dict(r))
            if r['status'] in ('submit_failed', 'job_aborted', 'error') and not denied(r):
                time.sleep(1.5)
                r = Q.one(cell, lim)
                out.append(dict(r))
            if r['status'] != 'short_prefix':
                break
        return out

    if todo_cells:
        with cf.ThreadPoolExecutor(max_workers=3) as pool:
            for fut in cf.as_completed([pool.submit(fetch_cell, z) for z in todo_cells]):
                res = fut.result()
                if res:
                    logs += res
                    Q.save(mpath, logs)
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
    print(f'SELECTED {len(ids)} / {sum(z[4] for z in CELLS)} (overlap={int(t.previously_seen.sum())}, cells={len(frames)}/{len(CELLS)})', flush=True)
    if args.skip_datalink or time.time() >= deadline:
        return

    products = ['epoch_photometry', 'epoch_astrometry']
    bpath = V / 'real/batch_manifest.json'
    blogs = json.loads(bpath.read_text()) if bpath.exists() else []
    received = {(x['source_id'], r['product']) for r in blogs for x in r.get('received', [])}

    for bsz, workers in [(5, args.batch_workers), (3, min(2, args.batch_workers)), (2, 2)]:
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
        dict(
            source_id=r.source_id, field=r.field, group=r.group,
            previously_seen=bool(r.previously_seen),
            has_phot=(r.source_id, 'epoch_photometry') in received,
            has_ast=(r.source_id, 'epoch_astrometry') in received,
        )
        for r in t.itertuples()
    ])
    acq.to_csv(V / 'real/acquisition_audit.csv', index=False)
    n_pairs = sum((i, products[0]) in received and (i, products[1]) in received for i in ids)
    print(f'ACQUISITION_STATE {len(ids)} pairs={n_pairs}', flush=True)


if __name__ == '__main__':
    main()
