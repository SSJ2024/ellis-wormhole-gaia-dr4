"""Phase 30 Stage A: Metadata-only enrollment of N=120 bright (12<=G<=15), strictly isolated
(f_frac_16as >= 0.80, n_brighter_16as == 0) intermediate-latitude (|b|=14 deg) Gaia DR4 stars
and fixed WINDOWS_14 lock (120 x 14 = 1,680 source-windows).

ZERO epoch photometry, astrometry, residuals, or ASAS-SN light curves are queried or read.
"""
import argparse, collections, csv, hashlib, json, math, pathlib, statistics, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase25_metadata as p
import phase25_cadence as c
import phase28_stage_a as A28
import phase29_stage_a as A29

NS = 'phase30-isolated-bright-v5-20261229'
FIELDS = {
    'G010p14': (259.405609, -13.071058, 10.0, 14.0),
    'G010m14': (285.609075, -26.537548, 10.0, -14.0),
    'G350p14': (246.832102, -28.546869, 350.0, 14.0),
    'G350m14': (275.953060, -44.306975, 350.0, -14.0),
}
CONE_RADIUS_DEG = 0.40
ENROLL_PER_FIELD = 30
BATCH_SIZE = 50
MAX_BATCHES = 4
G_MIN = 12.0
G_MAX = 15.0
ISO_MIN_F16 = 0.80
RADIUS_AS = 24.0
PARENT_COLS = ['source_id', 'ra', 'dec', 'l', 'b', 'ref_epoch', 'pmra', 'pmdec', 'phot_g_mean_mag', 'has_epoch_astrometry', 'has_epoch_photometry']
NB_COLS = ['source_id', 'ra', 'dec', 'phot_g_mean_mag']
WINDOWS_14 = A29.WINDOWS_14  # Exact 3 / 5 / 6 = 14 structure matching Phase 28 & 29


def order_hash(field, sid):
    return hashlib.sha256(f'{NS}:{field}:{sid}'.encode()).hexdigest()


def load_all_historical_gaia():
    g_p28, _, excl_counts = A28.load_exclusions()
    p28_cohort = {r['gaia_source_id'] for r in csv.DictReader(open('03_validation/phase28/results/cohort_lock.csv'))}
    g_all = g_p28 | p28_cohort
    excl_counts['gaia_p28_p29_cohort'] = len(p28_cohort)
    excl_counts['gaia_union_p30'] = len(g_all)
    return g_all, excl_counts


def gaia_query_fast(raw, key, query, fields, maxrec=100000, prefer_async=True):
    if prefer_async:
        rows, st = raw.gaia_async(key + '_uws', query, fields, maxrec=maxrec, max_polls=60)
        return rows, ('OK_UWS' if st == 'OK' else st)
    return raw.gaia_query(key, query, fields, maxrec=maxrec)


def run(out_dir, offline=False, prefer_async=True):
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    raw = A28.RawP28(out_dir / 'raw_gaia_meta', offline=offline)

    g_excl, excl_counts = load_all_historical_gaia()
    p.csv_write(out_dir / 'historical_exclusions_gaia.csv', [{'source_id': s} for s in sorted(g_excl, key=int)], ['source_id'])

    enrolled_rows = []
    crowd_rows = []
    field_stats = {}

    for field, (cra, cdec, l0, b0) in FIELDS.items():
        print(f'\n=== STAGE A FIELD {field} (l={l0}, b={b0:+}, ra={cra}, dec={cdec}, r={CONE_RADIUS_DEG}) ===', flush=True)
        w_g = (
            f"g.phot_g_mean_mag BETWEEN {G_MIN} AND {G_MAX} "
            f"AND 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{cra},{cdec},{CONE_RADIUS_DEG}))"
        )
        qg = (
            f"SELECT TOP 10000 g.source_id,g.ra,g.dec,g.l,g.b,g.ref_epoch,g.pmra,g.pmdec,g.phot_g_mean_mag,"
            f"f.has_epoch_astrometry,f.has_epoch_photometry "
            f"FROM gaiadr4.gaia_source AS g "
            f"LEFT OUTER JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id "
            f"WHERE {w_g} ORDER BY g.source_id"
        )
        cq = f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source AS g WHERE {w_g}"
        g_rows, gs = gaia_query_fast(raw, f'{field}_gaia_parent', qg, PARENT_COLS, maxrec=10000, prefer_async=prefer_async)
        g_cnt, gcs = gaia_query_fast(raw, f'{field}_gaia_count', cq, ['n'], maxrec=100, prefer_async=prefer_async)
        assert gs.startswith('OK') and gcs.startswith('OK'), f'{field} parent/count failed: {gs}, {gcs}'
        gn_expected = int(g_cnt[0]['n'])
        assert len(g_rows) == gn_expected and len(g_rows) < 10000, f'{field} count mismatch {len(g_rows)} vs {gn_expected}'
        assert len({r['source_id'] for r in g_rows}) == len(g_rows)

        # Deterministic SHA256 ordering and metadata eligibility cuts
        eligible = []
        excl_reasons = collections.Counter()
        for g in g_rows:
            g['_hash'] = order_hash(field, g['source_id'])
        g_sorted = sorted(g_rows, key=lambda r: r['_hash'])
        for rank, g in enumerate(g_sorted, 1):
            sid = g['source_id']
            ha_raw = g['has_epoch_astrometry'].strip()
            hp_raw = g['has_epoch_photometry'].strip()
            ha = None if ha_raw == '' else p.boolean(ha_raw)
            hp = None if hp_raw == '' else p.boolean(hp_raw)
            pmra, pmdec = c.fl(g['pmra']), c.fl(g['pmdec'])
            pm_ok = c.valid(pmra, pmdec) and math.hypot(pmra, pmdec) <= 50.0
            if sid in g_excl:
                excl_reasons['EXCLUDED_HISTORICAL_GAIA'] += 1
            elif ha is None or hp is None:
                excl_reasons['EXCLUDED_UNKNOWN_EPOCH_FLAGS'] += 1
            elif not (ha and hp):
                excl_reasons['EXCLUDED_EPOCH_FLAGS_FALSE'] += 1
            elif not pm_ok:
                excl_reasons['EXCLUDED_PM_MISSING_OR_GT50'] += 1
            else:
                eligible.append((rank, g))

        # Check 24" Gaia DR4 crowding in deterministic batches until 30 strictly isolated stars enrolled
        pad_deg = (RADIUS_AS + 2.0) / 3600.0
        field_enrolled = []
        field_crowded_checked = 0
        field_failed_iso = 0
        batch_idx = 0
        while len(field_enrolled) < ENROLL_PER_FIELD and batch_idx < MAX_BATCHES:
            batch = eligible[batch_idx * BATCH_SIZE:(batch_idx + 1) * BATCH_SIZE]
            if not batch:
                break
            clauses = [
                f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(g['ra']):.10f},{float(g['dec']):.10f},{pad_deg:.10f}))=1"
                for _, g in batch
            ]
            qn = "SELECT source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE " + " OR ".join(clauses)
            nb_rows, ns = gaia_query_fast(raw, f'{field}_nb_b{batch_idx}', qn, NB_COLS, maxrec=100000, prefer_async=prefer_async)
            assert ns.startswith('OK'), f'{field} neighbor batch {batch_idx} failed: {ns}'
            # Deduplicate neighbors
            nbs = list({str(r['source_id']): r for r in nb_rows}.values())
            for rank, g in batch:
                star_fmt = dict(
                    gaia_source_id=g['source_id'], gaia_ra=g['ra'], gaia_dec=g['dec'], gaia_g_mag=g['phot_g_mean_mag']
                )
                st = A29.compute_crowding(star_fmt, nbs)
                field_crowded_checked += 1
                f16 = float(st['f_frac_16as'])
                nb16 = int(st['n_brighter_16as'])
                isolated_ok = (f16 >= ISO_MIN_F16) and (nb16 == 0)
                if isolated_ok and len(field_enrolled) < ENROLL_PER_FIELD:
                    rec = dict(
                        field=field,
                        sha256_order_rank=rank,
                        sha256_key=g['_hash'],
                        gaia_source_id=g['source_id'],
                        gaia_ra=g['ra'],
                        gaia_dec=g['dec'],
                        gaia_l=g['l'],
                        gaia_b=g['b'],
                        gaia_ref_epoch=g['ref_epoch'],
                        gaia_pmra=g['pmra'],
                        gaia_pmdec=g['pmdec'],
                        gaia_g_mag=g['phot_g_mean_mag'],
                        has_epoch_astrometry=g['has_epoch_astrometry'],
                        has_epoch_photometry=g['has_epoch_photometry'],
                        **st,
                    )
                    field_enrolled.append(rec)
                    enrolled_rows.append(rec)
                    crowd_rows.append(dict(field=field, gaia_source_id=g['source_id'], gaia_ra=g['ra'], gaia_dec=g['dec'], gaia_g_mag=g['phot_g_mean_mag'], **st))
                elif not isolated_ok:
                    field_failed_iso += 1
            batch_idx += 1

        assert len(field_enrolled) == ENROLL_PER_FIELD, f'{field} only enrolled {len(field_enrolled)}/{ENROLL_PER_FIELD}'
        ff16 = [float(r['f_frac_16as']) for r in field_enrolled]
        gmags = [float(r['gaia_g_mag']) for r in field_enrolled]
        field_stats[field] = dict(
            cone_center_icrs=[cra, cdec],
            cone_center_gal=[l0, b0],
            cone_radius_deg=CONE_RADIUS_DEG,
            parent_count=gn_expected,
            eligible_after_meta=len(eligible),
            excl_reasons=dict(excl_reasons),
            batches_queried=batch_idx,
            checked_for_crowding=field_crowded_checked,
            failed_isolation=field_failed_iso,
            enrolled=len(field_enrolled),
            median_g_mag=round(statistics.median(gmags), 4),
            g_range=[round(min(gmags), 4), round(max(gmags), 4)],
            median_f_frac_16as=round(statistics.median(ff16), 5),
            min_f_frac_16as=round(min(ff16), 5),
        )
        print(f'[ENROLL] {field}: parent={gn_expected} eligible={len(eligible)} checked={field_crowded_checked} '
              f'failed_iso={field_failed_iso} enrolled={len(field_enrolled)} med_G={field_stats[field]["median_g_mag"]} '
              f'med_f16={field_stats[field]["median_f_frac_16as"]}', flush=True)

    assert len(enrolled_rows) == 4 * ENROLL_PER_FIELD == 120
    assert len({r['gaia_source_id'] for r in enrolled_rows}) == 120
    p.csv_write(out_dir / 'cohort_lock.csv', enrolled_rows, list(enrolled_rows[0].keys()))
    p.csv_write(out_dir / 'crowding_gaia_24as.csv', crowd_rows, list(crowd_rows[0].keys()))

    cw_rows = []
    for s in enrolled_rows:
        for t0, te in WINDOWS_14:
            cw_rows.append(dict(
                field=s['field'],
                gaia_source_id=s['gaia_source_id'],
                gaia_ra=s['gaia_ra'],
                gaia_dec=s['gaia_dec'],
                gaia_g_mag=s['gaia_g_mag'],
                f_frac_16as=s['f_frac_16as'],
                t0_tcb=t0,
                tE_days=te,
                mjd_mid=55197 + t0,
            ))
    assert len(cw_rows) == 1680
    p.csv_write(out_dir / 'cohort_windows_lock.csv', cw_rows, list(cw_rows[0].keys()))

    all_ff16 = [float(r['f_frac_16as']) for r in enrolled_rows]
    all_g = [float(r['gaia_g_mag']) for r in enrolled_rows]
    summary = dict(
        data_domain='CATALOG_METADATA_ONLY_ZERO_EPOCH_FLUX_OR_CENTROID',
        namespace=NS,
        g_range_cut=[G_MIN, G_MAX],
        iso_f16_min_cut=ISO_MIN_F16,
        require_n_brighter_16as_eq_0=True,
        exclusions=excl_counts,
        cohort_stars=len(enrolled_rows),
        window_grid_count=len(WINDOWS_14),
        windows_14=[dict(t0_tcb=t0, tE_days=te) for t0, te in WINDOWS_14],
        total_source_windows=len(cw_rows),
        median_g_mag=round(statistics.median(all_g), 4),
        median_f_frac_16as=round(statistics.median(all_ff16), 5),
        min_f_frac_16as=round(min(all_ff16), 5),
        by_field=field_stats,
    )
    (out_dir / 'stage_a_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    lock_files = [
        'historical_exclusions_gaia.csv',
        'cohort_lock.csv',
        'crowding_gaia_24as.csv',
        'cohort_windows_lock.csv',
        'stage_a_summary.json',
    ]
    (out_dir / 'STAGE_A_LOCK.sha256').write_text(''.join(f'{p.hashb((out_dir / fn).read_bytes())}  {fn}\n' for fn in lock_files))
    print('\n=== PHASE 30 STAGE A COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase30/results'))
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--try-sync-first', action='store_true')
    args = ap.parse_args()
    run(args.out, offline=args.offline, prefer_async=not args.try_sync_first)
