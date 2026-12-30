"""Phase 31 Stage B: Signal-blind full-mission (2015-2019) WINDOWS_99 cadence audit on cached Phase 30 receipts.

ZERO new network requests. ZERO flux/mag/limit/centroid values read:
  - Reuses verified 03_validation/phase30/results/ tables (`cohort_lock.csv`, `gaia_transits.csv`,
    `asassn_times.csv`) after checking Phase 30 STAGE_A_LOCK.sha256 & STAGE_B_LOCK.sha256.
  - Regular grid WINDOWS_99: t0_tcb in {1900, 1950, ..., 3500} (33 epochs, 50 d step) x tE in {30, 60, 120}.
  - Unchanged cadence rules: ASAS-SN V3 single-band unmixed 12/3/3/10 (V and g evaluated SEPARATELY;
    if BOTH pass on a window, BOTH (source_id, band, t0, tE) window-band pairs are emitted!)
    + Gaia DR4 v5 6/2/2/10 (al_scan_diverse >= 30 deg, al_median_sigma_mas <= 1.0).
"""
import argparse, collections, csv, json, pathlib, statistics, sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase25_metadata as p
import phase25_cadence as c
import phase28_stage_b as B28

FIELDS = ('G010p14', 'G010m14', 'G350p14', 'G350m14')
T0_GRID = list(range(1900, 3501, 50))
TE_GRID = (30, 60, 120)
WINDOWS_99 = [(t0, te) for te in TE_GRID for t0 in T0_GRID]
assert len(T0_GRID) == 33 and len(WINDOWS_99) == 99

SAFE_ASASSN_COLS = ('field', 'gaia_source_id', 'asassn_star_id', 'band', 'mjd', 'mag_err', 'flux_err')
SAFE_GAIA_COLS = ('source_id', 'transit_id', 'al_tcb_day', 'scan_axial_deg', 'al_sigma_mas', 'n_ccd', 'g_tcb_day')
for _bad in ('mag', 'flux', 'limit', 'centroid_pos_al', 'g_flux'):
    assert _bad not in SAFE_ASASSN_COLS and _bad not in SAFE_GAIA_COLS


def run(p30_dir, out_dir):
    p30_dir = pathlib.Path(p30_dir)
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Verify upstream Phase 30 locks (zero modification to Phase 30!)
    B28.verify_sha_lock(p30_dir, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(p30_dir, 'STAGE_B_LOCK.sha256')

    cohort = list(csv.DictReader((p30_dir / 'cohort_lock.csv').open()))
    assert len(cohort) == 120, f'Expected 120 Phase 30 stars, got {len(cohort)}'
    p30_srcs = {r['gaia_source_id']: r for r in csv.DictReader((p30_dir / 'asassn_sources.csv').open())}
    p30_qual_rows = list(csv.DictReader((p30_dir / 'joint_qualified_windows.csv').open()))
    p30_unsealed_sids = {r['gaia_source_id'] for r in p30_qual_rows}
    p30_unsealed_pairs = {(r['gaia_source_id'], r['best_band']) for r in p30_qual_rows}
    assert len(p30_unsealed_sids) == 33 and len(p30_unsealed_pairs) == 33

    # Load strictly signal-blind Gaia DR4 v5 transits
    gt_by_sid = collections.defaultdict(list)
    with (p30_dir / 'gaia_transits.csv').open() as f:
        rd = csv.DictReader(f)
        for col in SAFE_GAIA_COLS:
            assert col in rd.fieldnames, f'Missing Gaia column {col}'
        for r in rd:
            gt_by_sid[r['source_id']].append(dict(
                al_tcb_day=float(r['al_tcb_day']),
                scan_axial_deg=float(r['scan_axial_deg']),
                al_sigma_mas=float(r['al_sigma_mas']),
                g_tcb_day=float(r['g_tcb_day']),
            ))

    # Load strictly signal-blind ASAS-SN V3 timestamps & mag_err ONLY
    v_ep_by_sid = collections.defaultdict(list)
    g_ep_by_sid = collections.defaultdict(list)
    with (p30_dir / 'asassn_times.csv').open() as f:
        rd = csv.DictReader(f)
        for col in SAFE_ASASSN_COLS:
            assert col in rd.fieldnames, f'Missing ASAS-SN column {col}'
        for r in rd:
            sid = r['gaia_source_id']
            mjd = float(r['mjd'])
            me = float(r['mag_err'])
            tcb = mjd - 55197.0
            if r['band'] == 'V':
                v_ep_by_sid[sid].append((mjd, tcb, me))
            elif r['band'] == 'g':
                g_ep_by_sid[sid].append((mjd, tcb, me))

    # Emit exact locked WINDOWS_99 cohort table
    win_lock_rows = [
        dict(gaia_source_id=m['gaia_source_id'], field=m['field'], t0_tcb=t0, tE_days=te)
        for m in cohort for t0, te in WINDOWS_99
    ]

    srcs = []
    jw_all = []
    j_qual_win = []
    j_qual_wb = []
    pair_rows = []
    seen_pairs = {}

    for meta in cohort:
        sid = meta['gaia_source_id']
        field = meta['field']
        f16 = float(meta['f_frac_16as'])
        assert f16 >= 0.80, f'Unexpected non-isolated star {sid}: f16={f16}'
        s30 = p30_srcs[sid]
        asid = s30['asassn_star_id']
        g_ok = s30['gaia_status'] == 'OK'
        lc_ok = s30['lc_status'] == 'OK'
        gt = gt_by_sid[sid]
        v_eps = v_ep_by_sid[sid]
        g_eps = g_ep_by_sid[sid]
        v_times = [e[0] for e in v_eps]
        g_times = [e[0] for e in g_eps]

        gaia_rich_w = opt_v_w = opt_g_w = opt_any_w = j_v_w = j_g_w = j_both_w = j_pri_w = 0
        for t0, te in WINDOWS_99:
            gw = c.g_window(gt, t0, te) if g_ok else dict(
                al_inside='', al_before='', al_after='', al_outside='',
                al_scan_diverse='', al_median_sigma_mas='', g_inside='', gaia_rich='UNKNOWN',
            )
            if gw['gaia_rich'] is True:
                gaia_rich_w += 1
            if lc_ok:
                wv = c.independent_window(v_times, t0, te)
                wg = c.independent_window(g_times, t0, te)
                v_rich = bool(wv['independent_rich'])
                g_rich = bool(wg['independent_rich'])
                any_rich = bool(v_rich or g_rich)
                v_me = [e[2] for e in v_eps if abs(e[1] - t0) <= te]
                g_me = [e[2] for e in g_eps if abs(e[1] - t0) <= te]
                v_med_me = f'{statistics.median(v_me):.5f}' if v_me else ''
                g_med_me = f'{statistics.median(g_me):.5f}' if g_me else ''
            else:
                wv = dict(inside_nights='', before_nights='', after_nights='', outside_nights='')
                wg = dict(inside_nights='', before_nights='', after_nights='', outside_nights='')
                v_rich = g_rich = any_rich = 'UNKNOWN'
                v_med_me = g_med_me = ''

            if g_ok and lc_ok:
                j_v = bool(v_rich and gw['gaia_rich'])
                j_g = bool(g_rich and gw['gaia_rich'])
                j_pri = bool(any_rich and gw['gaia_rich'])
            else:
                j_v = j_g = j_pri = 'UNKNOWN'

            if v_rich is True: opt_v_w += 1
            if g_rich is True: opt_g_w += 1
            if any_rich is True: opt_any_w += 1
            if j_v is True: j_v_w += 1
            if j_g is True: j_g_w += 1
            if j_v is True and j_g is True: j_both_w += 1
            if j_pri is True: j_pri_w += 1

            row_w = dict(
                field=field, gaia_source_id=sid, asassn_star_id=asid,
                gaia_g_mag=meta['gaia_g_mag'], f_frac_16as=meta['f_frac_16as'],
                t0_tcb=t0, tE_days=te,
                gaia_status=s30['gaia_status'], lc_status=s30['lc_status'],
                v_inside=wv['inside_nights'], v_rich=v_rich, v_med_mag_err=v_med_me,
                g_inside=wg['inside_nights'], g_rich=g_rich, g_med_mag_err=g_med_me,
                any_single_band_rich=any_rich,
                al_inside=gw['al_inside'], al_before=gw['al_before'], al_after=gw['al_after'], al_outside=gw['al_outside'],
                al_scan_diverse=gw['al_scan_diverse'], al_median_sigma_mas=gw['al_median_sigma_mas'],
                g_gaia_inside=gw['g_inside'], gaia_rich=gw['gaia_rich'],
                joint_rich_v=j_v, joint_rich_g=j_g, joint_rich_primary=j_pri,
                p30_previously_unsealed=sid in p30_unsealed_sids,
            )
            jw_all.append(row_w)
            if j_pri is True:
                j_qual_win.append(row_w)
            for band, flag, n_in, m_err in (('V', j_v, wv['inside_nights'], v_med_me), ('g', j_g, wg['inside_nights'], g_med_me)):
                if flag is True:
                    j_qual_wb.append(dict(
                        field=field, gaia_source_id=sid, asassn_star_id=asid,
                        gaia_g_mag=meta['gaia_g_mag'], f_frac_16as=meta['f_frac_16as'],
                        band=band, t0_tcb=t0, tE_days=te,
                        opt_inside=n_in, opt_med_mag_err=m_err,
                        al_inside=gw['al_inside'], al_before=gw['al_before'],
                        al_after=gw['al_after'], al_outside=gw['al_outside'],
                        al_median_sigma_mas=gw['al_median_sigma_mas'],
                        g_gaia_inside=gw['g_inside'],
                        p30_star_previously_unsealed=sid in p30_unsealed_sids,
                        p30_pair_previously_scored=(sid, band) in p30_unsealed_pairs,
                    ))
                    key = (sid, band)
                    if key not in seen_pairs:
                        seen_pairs[key] = dict(
                            field=field, gaia_source_id=sid, asassn_star_id=asid,
                            gaia_g_mag=meta['gaia_g_mag'], f_frac_16as=meta['f_frac_16as'],
                            band=band, n_qualified_windows=0,
                            t0_min=t0, t0_max=t0, has_tE120=False,
                            p30_star_previously_unsealed=sid in p30_unsealed_sids,
                            p30_pair_previously_scored=(sid, band) in p30_unsealed_pairs,
                        )
                    pr = seen_pairs[key]
                    pr['n_qualified_windows'] += 1
                    pr['t0_min'] = min(pr['t0_min'], t0)
                    pr['t0_max'] = max(pr['t0_max'], t0)
                    if te == 120:
                        pr['has_tE120'] = True

        srcs.append(dict(
            field=field, gaia_source_id=sid, asassn_star_id=asid,
            gaia_g_mag=meta['gaia_g_mag'], f_frac_16as=meta['f_frac_16as'],
            gaia_status=s30['gaia_status'], lc_status=s30['lc_status'],
            gaia_paired_v5=s30['gaia_paired_v5'],
            distinct_v_nights=s30['distinct_v_nights'],
            distinct_g_nights=s30['distinct_g_nights'],
            gaia_rich_windows=gaia_rich_w,
            opt_rich_v_windows=opt_v_w, opt_rich_g_windows=opt_g_w, opt_rich_any_band=opt_any_w,
            joint_rich_v_windows=j_v_w, joint_rich_g_windows=j_g_w,
            joint_rich_both_band_windows=j_both_w,
            joint_rich_primary_windows=j_pri_w,
            p30_previously_unsealed=sid in p30_unsealed_sids,
            p31_qualified=j_pri_w > 0,
            p31_newly_unlocked=(j_pri_w > 0) and (sid not in p30_unsealed_sids),
        ))

    pair_rows = sorted(seen_pairs.values(), key=lambda r: (r['field'], r['gaia_source_id'], r['band']))
    j_qual_wb.sort(key=lambda r: (r['field'], r['gaia_source_id'], r['band'], int(r['t0_tcb']), int(r['tE_days'])))

    p.csv_write(out_dir / 'windows_99_lock.csv', win_lock_rows, ['gaia_source_id', 'field', 't0_tcb', 'tE_days'])
    p.csv_write(out_dir / 'source_coverage.csv', srcs, list(srcs[0].keys()))
    p.csv_write(out_dir / 'joint_windows.csv', jw_all, list(jw_all[0].keys()))
    p.csv_write(out_dir / 'joint_qualified_windows.csv', j_qual_win, list(jw_all[0].keys()))
    p.csv_write(out_dir / 'joint_qualified_window_bands.csv', j_qual_wb, list(j_qual_wb[0].keys()))
    p.csv_write(out_dir / 'qualified_star_bands.csv', pair_rows, list(pair_rows[0].keys()))

    by_field = {}
    for field in FIELDS:
        sr = [r for r in srcs if r['field'] == field]
        wb = [r for r in j_qual_wb if r['field'] == field]
        by_field[field] = dict(
            enrolled=len(sr),
            p30_unsealed=sum(r['p30_previously_unsealed'] for r in sr),
            p31_qualified_total=sum(r['p31_qualified'] for r in sr),
            p31_newly_unlocked=sum(r['p31_newly_unlocked'] for r in sr),
            p31_still_sealed=sum(not r['p31_qualified'] for r in sr),
            win_bands_v=sum(r['band'] == 'V' for r in wb),
            win_bands_g=sum(r['band'] == 'g' for r in wb),
            win_bands_total=len(wb),
            star_bands_v=sum(1 for r in pair_rows if r['field'] == field and r['band'] == 'V'),
            star_bands_g=sum(1 for r in pair_rows if r['field'] == field and r['band'] == 'g'),
        )

    by_te = {}
    for te in TE_GRID:
        wr = [r for r in j_qual_win if int(r['tE_days']) == te]
        wb = [r for r in j_qual_wb if int(r['tE_days']) == te]
        by_te[str(te)] = dict(
            unique_joint_windows=len(wr),
            win_bands_v=sum(r['band'] == 'V' for r in wb),
            win_bands_g=sum(r['band'] == 'g' for r in wb),
            win_bands_total=len(wb),
        )

    by_t0 = {}
    for t0 in T0_GRID:
        wr = [r for r in j_qual_win if int(r['t0_tcb']) == t0]
        if wr:
            by_t0[str(t0)] = dict(
                unique_joint_windows=len(wr),
                tE120=sum(int(r['tE_days']) == 120 for r in wr),
                tE60=sum(int(r['tE_days']) == 60 for r in wr),
                tE30=sum(int(r['tE_days']) == 30 for r in wr),
                stars_tE120=len({r['gaia_source_id'] for r in wr if int(r['tE_days']) == 120}),
            )

    qual_sids = {r['gaia_source_id'] for r in srcs if r['p31_qualified']}
    assert p30_unsealed_sids.issubset(qual_sids), 'Expected all 33 P30 stars to remain qualified in WINDOWS_99!'
    assert p30_unsealed_pairs.issubset(set(seen_pairs.keys())), 'Expected all 33 P30 (sid, band) pairs in WINDOWS_99!'
    still_sealed = [dict(field=r['field'], gaia_source_id=r['gaia_source_id']) for r in srcs if not r['p31_qualified']]

    summary = dict(
        data_domain='REAL_SKY_SIGNAL_BLIND_CACHED_P30_GAIA_DR4_V5_AND_ASASSN_V3_NO_FLUX_MAG_OR_CENTROID_READ',
        network_requests=0,
        source_archive='archives/v0.30.0/ (verified Phase 30 STAGE_A_LOCK & STAGE_B_LOCK)',
        cohort_stars=len(srcs),
        window_grid_name='WINDOWS_99',
        t0_range=[T0_GRID[0], T0_GRID[-1]],
        t0_step_days=50,
        tE_values_days=list(TE_GRID),
        window_grid_count=len(WINDOWS_99),
        total_source_windows=len(jw_all),
        asassn_single_band_rich_windows=sum(w['any_single_band_rich'] is True for w in jw_all),
        gaia_rich_windows=sum(w['gaia_rich'] is True for w in jw_all),
        joint_rich_unique_windows=len(j_qual_win),
        joint_rich_window_bands_total=len(j_qual_wb),
        joint_rich_window_bands_v=sum(r['band'] == 'V' for r in j_qual_wb),
        joint_rich_window_bands_g=sum(r['band'] == 'g' for r in j_qual_wb),
        joint_rich_both_band_windows=sum(r['joint_rich_both_band_windows'] for r in srcs),
        p30_previously_unsealed_stars=len(p30_unsealed_sids),
        p31_newly_unlocked_stars=sum(r['p31_newly_unlocked'] for r in srcs),
        p31_total_unique_qualified_stars=len(qual_sids),
        p31_still_sealed_stars=len(still_sealed),
        total_unique_star_band_curves=len(pair_rows),
        p30_previously_scored_star_band_curves=len(p30_unsealed_pairs),
        p31_new_star_band_curves=sum(not r['p30_pair_previously_scored'] for r in pair_rows),
        still_sealed_star_ids=still_sealed,
        by_field=by_field,
        by_tE=by_te,
        by_t0_nonzero=by_t0,
    )
    (out_dir / 'stage_b_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

    lock_files = [
        'windows_99_lock.csv', 'source_coverage.csv', 'joint_windows.csv',
        'joint_qualified_windows.csv', 'joint_qualified_window_bands.csv',
        'qualified_star_bands.csv', 'stage_b_summary.json',
    ]
    (out_dir / 'STAGE_B_LOCK.sha256').write_text(''.join(f'{p.hashb((out_dir / fn).read_bytes())}  {fn}\n' for fn in lock_files))
    print('=== PHASE 31 STAGE B (WINDOWS_99, ZERO-DOWNLOAD) COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--p30', type=pathlib.Path, default=pathlib.Path('03_validation/phase30/results'))
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase31/results'))
    args = ap.parse_args()
    run(args.p30, args.out)
