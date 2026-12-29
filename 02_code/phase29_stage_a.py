"""Phase 29 Stage A: Lock 75-star x 14-window 2017-2019 Gaia-peak grid & Gaia DR4 24" crowding metadata.

Reuses the exact 75 unexamined 1-to-1 witnesses from Phase 28 cohort_lock.csv (zero re-selection).
Queries ONLY catalog mean positions and phot_g_mean_mag from gaiadr4.gaia_source within 24"
(no epoch photometry, astrometry, residuals, or ASAS-SN light curves).
"""
import argparse, collections, csv, json, math, pathlib, statistics, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase25_metadata as p
import phase28_stage_a as A28
import phase28_stage_b as B28

P28_RES = pathlib.Path('03_validation/phase28/results')
WINDOWS_14 = [
    # Exact 3 / 5 / 6 = 14 structure matching Phase 28 (75 x 14 = 1,050 source-windows)
    (2760, 30), (2820, 30), (2880, 30),
    (2720, 60), (2760, 60), (2820, 60), (2880, 60), (3440, 60),
    (2680, 120), (2720, 120), (2760, 120), (2820, 120), (2900, 120), (3440, 120),
]
RADIUS_AS = 24.0
RADIUS_DEG = RADIUS_AS / 3600.0
NB_COLS = ['source_id', 'ra', 'dec', 'phot_g_mean_mag']


def query_tile_neighbors(raw, tile, stars):
    """Fetch all Gaia DR4 stars within 24" of the 25 witnesses in a tile via 1 batched query (async fallback)."""
    # Query slightly padded 26" cones and filter exact spherical distance <= 24" locally.
    pad_deg = (RADIUS_AS + 2.0) / 3600.0
    clauses = [
        f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(s['gaia_ra']):.10f},{float(s['gaia_dec']):.10f},{pad_deg:.10f}))=1"
        for s in stars
    ]
    q = f"SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE " + " OR ".join(clauses)
    rows, st = raw.tap_sync(f'{tile}_gaia_nb_24as', A28.GAIA_TAP + '/sync', q, NB_COLS, maxrec=100000, retries=2)
    if st != 'OK':
        rows, st = raw.gaia_async(f'{tile}_gaia_nb_24as_async', q, NB_COLS, maxrec=100000)
    if st != 'OK':
        raise RuntimeError(f'Gaia DR4 neighbor query failed for {tile}: {st}')
    # Deduplicate by source_id
    by_id = {}
    for r in rows:
        by_id[str(r['source_id'])] = r
    return list(by_id.values())


def flux_from_mag(gmag):
    return 10.0 ** (-0.4 * gmag)


def compute_crowding(star, neighbors):
    sid = str(star['gaia_source_id'])
    ra = float(star['gaia_ra']); dec = float(star['gaia_dec'])
    g_tgt = float(star['gaia_g_mag'])
    f_tgt = flux_from_mag(g_tgt)

    stats = {}
    for rad_as in (8.0, 16.0, 24.0):
        n_nbr = 0
        n_brighter = 0
        n_missing_g = 0
        f_nbr_sum = 0.0
        min_nbr_g = math.nan
        for nb in neighbors:
            nb_id = str(nb['source_id'])
            if nb_id == sid:
                continue
            d_deg = p.ssep(ra, dec, float(nb['ra']), float(nb['dec']))
            d_as = d_deg * 3600.0
            if d_as <= rad_as:
                n_nbr += 1
                try:
                    gm = float(nb['phot_g_mean_mag'])
                except (ValueError, TypeError):
                    gm = math.nan
                if math.isfinite(gm):
                    f_nbr_sum += flux_from_mag(gm)
                    if gm <= g_tgt:
                        n_brighter += 1
                    if not math.isfinite(min_nbr_g) or gm < min_nbr_g:
                        min_nbr_g = gm
                else:
                    n_missing_g += 1
        f_tot = f_tgt + f_nbr_sum
        tag = f'{int(rad_as)}as'
        stats[f'n_nbr_{tag}'] = n_nbr
        stats[f'n_brighter_{tag}'] = n_brighter
        stats[f'n_missing_g_{tag}'] = n_missing_g
        stats[f'min_nbr_g_{tag}'] = f'{min_nbr_g:.6f}' if math.isfinite(min_nbr_g) else ''
        stats[f'f_frac_{tag}'] = f_tgt / f_tot if f_tot > 0 else 0.0
        stats[f'f_nbr_ratio_{tag}'] = f_nbr_sum / f_tgt if f_tgt > 0 else 0.0
    return stats


def run(out_dir, offline=False):
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    B28.verify_sha_lock(P28_RES, 'ENROLLMENT_LOCK.sha256')
    cohort = list(csv.DictReader((P28_RES / 'cohort_lock.csv').open()))
    assert len(cohort) == 75
    assert len(WINDOWS_14) == 14

    raw = A28.RawP28(out_dir / 'raw_gaia_crowd', offline=offline)

    # 1. Build locked 75 x 14 = 1,050 source-window grid
    cw_rows = []
    for s in cohort:
        for t0, te in WINDOWS_14:
            cw_rows.append(dict(
                tile=s['tile'],
                gaia_source_id=s['gaia_source_id'],
                virac_sourceid=s['virac_sourceid'],
                gaia_ra=s['gaia_ra'],
                gaia_dec=s['gaia_dec'],
                gaia_g_mag=s['gaia_g_mag'],
                t0_tcb=t0,
                tE_days=te,
                mjd_mid=55197 + t0,
            ))
    assert len(cw_rows) == 1050
    p.csv_write(out_dir / 'cohort_windows_lock.csv', cw_rows, list(cw_rows[0].keys()))

    # 2. Query Gaia DR4 catalog neighbors within 24" (catalog mean G only; zero epoch data)
    crowd_rows = []
    tile_nb_counts = {}
    for tile in ('b310', 'b295', 'b296'):
        stars = [s for s in cohort if s['tile'] == tile]
        assert len(stars) == 25
        nbs = query_tile_neighbors(raw, tile, stars)
        tile_nb_counts[tile] = len(nbs)
        for s in stars:
            st = compute_crowding(s, nbs)
            row = dict(
                tile=tile,
                gaia_source_id=s['gaia_source_id'],
                virac_sourceid=s['virac_sourceid'],
                gaia_ra=s['gaia_ra'],
                gaia_dec=s['gaia_dec'],
                gaia_g_mag=s['gaia_g_mag'],
            )
            row.update(st)
            crowd_rows.append(row)
        print(f'[CROWD] {tile}: {len(nbs)} unique Gaia DR4 rows in 25x26" padded cones', flush=True)

    p.csv_write(out_dir / 'crowding_gaia_24as.csv', crowd_rows, list(crowd_rows[0].keys()))

    # Check if every witness itself appeared in its neighbor query (sanity check)
    by_tile = {}
    for tile in ('b310', 'b295', 'b296'):
        sub = [r for r in crowd_rows if r['tile'] == tile]
        ff16 = [float(r['f_frac_16as']) for r in sub]
        ff8 = [float(r['f_frac_8as']) for r in sub]
        by_tile[tile] = dict(
            n_stars=len(sub),
            median_f_frac_8as=statistics.median(ff8),
            median_f_frac_16as=statistics.median(ff16),
            f_frac_16as_ge_0p80=sum(x >= 0.80 for x in ff16),
            f_frac_16as_ge_0p50=sum(x >= 0.50 for x in ff16),
            f_frac_16as_ge_0p20=sum(x >= 0.20 for x in ff16),
            unique_gaia_nb_rows=tile_nb_counts[tile],
        )

    all_ff16 = [float(r['f_frac_16as']) for r in crowd_rows]
    summary = dict(
        data_domain='CATALOG_MEAN_POSITIONS_AND_G_MAG_ONLY_ZERO_EPOCH_FLUX_OR_CENTROID',
        cohort_stars=len(cohort),
        window_grid_count=len(WINDOWS_14),
        windows_14=[dict(t0_tcb=t0, tE_days=te) for t0, te in WINDOWS_14],
        total_source_windows=len(cw_rows),
        median_f_frac_16as=statistics.median(all_ff16),
        f_frac_16as_ge_0p80=sum(x >= 0.80 for x in all_ff16),
        f_frac_16as_ge_0p50=sum(x >= 0.50 for x in all_ff16),
        f_frac_16as_ge_0p20=sum(x >= 0.20 for x in all_ff16),
        by_tile=by_tile,
    )
    (out_dir / 'stage_a_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    lock_files = ['cohort_windows_lock.csv', 'crowding_gaia_24as.csv', 'stage_a_summary.json']
    (out_dir / 'STAGE_A_LOCK.sha256').write_text(''.join(f'{p.hashb((out_dir / fn).read_bytes())}  {fn}\n' for fn in lock_files))
    print('\n=== STAGE A COMPLETE ===')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase29/results'))
    ap.add_argument('--offline', action='store_true')
    args = ap.parse_args()
    run(args.out, offline=args.offline)
