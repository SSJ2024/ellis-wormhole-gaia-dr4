"""Phase 28 Stage B: VIRAC2 Ks cadence verification ONLY.
Notice 'mag' (and ra/de/x/y) are EXCLUDED from the SQL SELECT so photometric values are never fetched.
"""
import argparse, collections, csv, hashlib, json, math, pathlib, statistics
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as p
import phase25_cadence as c
from phase28_stage_a import RawP28, ESO_TAP, NOM_PATH

LC_INFO_COLS = ['sourceid', 'catid', 'mjdobs', 'emag', 'filter', 'phot_flag', 'ambiguous_match', 'seeing', 'ext', 'chi', 'objtype', 'cnf_ctr']

def verify_sha_lock(dirpath, lock_name):
    dirpath = pathlib.Path(dirpath)
    lines = (dirpath / lock_name).read_text().splitlines()
    for line in lines:
        digest, fname = line.split(maxsplit=1)
        actual = p.hashb((dirpath / fname.strip()).read_bytes())
        if actual != digest:
            raise ValueError(f'{lock_name} mismatch on {fname}: {actual} != {digest}')

def run(out, offline=False, workers=4):
    out = pathlib.Path(out)
    verify_sha_lock(out, 'ENROLLMENT_LOCK.sha256')
    raw = RawP28(out / 'raw_ir', offline=offline)

    enrolled = list(csv.DictReader((out / 'cohort_lock.csv').open()))
    nom_by_tile = collections.defaultdict(list)
    for w in csv.DictReader(NOM_PATH.open()):
        nom_by_tile[w['tile']].append((int(w['t0_tcb']), int(w['tE_days'])))
    assert sum(len(v) for v in nom_by_tile.values()) == 42

    # Load P27 exact catids per tile
    tile_catids = collections.defaultdict(set)
    for r in csv.DictReader((out / 'tile_obs_metadata.csv').open()):
        tile_catids[r['tile']].add(r['catid'])

    def work(rec):
        tile = rec['tile']; sid = rec['gaia_source_id']; vid = rec['virac_sourceid']
        q = f"SELECT TOP 5000 {','.join(LC_INFO_COLS)} FROM safcat.VVVX_VIRAC_V2_LC WHERE sourceid={vid} ORDER BY mjdobs,catid"
        rows, st = raw.tap_sync(f'{tile}_{vid}_ir_lc', ESO_TAP, q, LC_INFO_COLS, maxrec=5000, retries=3)
        s = dict(
            tile=tile, gaia_source_id=sid, virac_sourceid=vid, gaia_g_mag=rec['gaia_g_mag'],
            virac_ks_n_epochs_catalog=rec['virac_ks_n_epochs'],
            status='OK', raw_rows=len(rows), ks_rows=0, clean_ks_all=0, clean_ks_same_tile=0,
            distinct_nights_all=0, distinct_nights_same_tile=0, distinct_detectors=0,
            median_emag_ks='', ir_rich_windows_same_tile=0, ir_rich_windows_all_ks=0,
            n_flagged_phot=0, n_ambiguous_match=0, n_bad_emag=0,
        )
        win_rows = []
        time_rows = []
        if st != 'OK' or len(rows) >= 5000 or any(r['sourceid'] != vid for r in rows):
            s['status'] = f'ACCESS_OR_CAP_UNCERTAIN:{st}' if len(rows) < 5000 else 'CAPPED_5000_UNCERTAIN'
            for t0, te in nom_by_tile[tile]:
                win_rows.append(dict(
                    tile=tile, gaia_source_id=sid, virac_sourceid=vid, t0_tcb=t0, tE_days=te,
                    status=s['status'],
                    inside_same_tile='', before_same_tile='', after_same_tile='', outside_same_tile='', ir_rich_same_tile='UNKNOWN',
                    inside_all='', before_all='', after_all='', outside_all='', ir_rich_all_ks='UNKNOWN',
                ))
            return s, win_rows, time_rows

        t_cat = tile_catids[tile]
        times_all = []
        times_same = []
        emags_same = []
        exts = set()
        for r in rows:
            if r['filter'].strip() != 'Ks':
                continue
            s['ks_rows'] += 1
            mjd = c.fl(r['mjdobs']); emag = c.fl(r['emag'])
            pf = c.fl(r['phot_flag']); am = c.fl(r['ambiguous_match'])
            if pf != 0:
                s['n_flagged_phot'] += 1; continue
            if am != 0:
                s['n_ambiguous_match'] += 1; continue
            if not (c.valid(mjd) and c.pos(emag)):
                s['n_bad_emag'] += 1; continue
            in_tile = r['catid'] in t_cat
            times_all.append(mjd)
            if in_tile:
                times_same.append(mjd)
                emags_same.append(emag)
                exts.add(r['ext'].strip())
            time_rows.append(dict(
                tile=tile, gaia_source_id=sid, virac_sourceid=vid, catid=r['catid'],
                in_nominated_tile=in_tile, mjdobs=r['mjdobs'], emag=r['emag'],
                seeing=r['seeing'], ext=r['ext'], chi=r['chi'], objtype=r['objtype'], cnf_ctr=r['cnf_ctr'],
            ))

        s['clean_ks_all'] = len(times_all)
        s['clean_ks_same_tile'] = len(times_same)
        s['distinct_nights_all'] = c.n_days(times_all)
        s['distinct_nights_same_tile'] = c.n_days(times_same)
        s['distinct_detectors'] = len(exts)
        if emags_same:
            s['median_emag_ks'] = f'{statistics.median(emags_same):.5f}'

        for t0, te in nom_by_tile[tile]:
            ws = c.independent_window(times_same, t0, te)
            wa = c.independent_window(times_all, t0, te)
            if ws['independent_rich']:
                s['ir_rich_windows_same_tile'] += 1
            if wa['independent_rich']:
                s['ir_rich_windows_all_ks'] += 1
            win_rows.append(dict(
                tile=tile, gaia_source_id=sid, virac_sourceid=vid, t0_tcb=t0, tE_days=te,
                status='OK',
                inside_same_tile=ws['inside_nights'], before_same_tile=ws['before_nights'],
                after_same_tile=ws['after_nights'], outside_same_tile=ws['outside_nights'],
                ir_rich_same_tile=ws['independent_rich'],
                inside_all=wa['inside_nights'], before_all=wa['before_nights'],
                after_all=wa['after_nights'], outside_all=wa['outside_nights'],
                ir_rich_all_ks=wa['independent_rich'],
            ))
        print(f'[IR] {tile} {sid} vid={vid}: clean_same={s["clean_ks_same_tile"]} ({s["distinct_nights_same_tile"]}n) clean_all={s["clean_ks_all"]} ({s["distinct_nights_all"]}n) rich_same={s["ir_rich_windows_same_tile"]}/14 rich_all={s["ir_rich_windows_all_ks"]}/14', flush=True)
        return s, win_rows, time_rows

    with ThreadPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(work, enrolled))

    src_rows = [x[0] for x in results]
    win_rows = [w for x in results for w in x[1]]
    time_rows = [t for x in results for t in x[2]]
    qual_rows = [w for w in win_rows if w['ir_rich_same_tile'] is True]

    p.csv_write(out / 'ir_sources.csv', src_rows, list(src_rows[0].keys()))
    p.csv_write(out / 'ir_windows.csv', win_rows, list(win_rows[0].keys()))
    p.csv_write(out / 'ir_times.csv', time_rows, ['tile', 'gaia_source_id', 'virac_sourceid', 'catid', 'in_nominated_tile', 'mjdobs', 'emag', 'seeing', 'ext', 'chi', 'objtype', 'cnf_ctr'])
    p.csv_write(out / 'ir_qualified_lock.csv', qual_rows, list(win_rows[0].keys()))

    by_tile = {}
    for tile in ('b310', 'b295', 'b296'):
        sr = [r for r in src_rows if r['tile'] == tile]
        wr = [r for r in win_rows if r['tile'] == tile]
        by_tile[tile] = dict(
            enrolled=len(sr),
            ok=sum(r['status'] == 'OK' for r in sr),
            unknown=sum(r['status'] != 'OK' for r in sr),
            sources_ir_rich_same_tile=sum(r['ir_rich_windows_same_tile'] > 0 for r in sr),
            sources_ir_rich_all_ks=sum(r['ir_rich_windows_all_ks'] > 0 for r in sr),
            windows_ir_rich_same_tile=sum(w['ir_rich_same_tile'] is True for w in wr),
            windows_ir_rich_all_ks=sum(w['ir_rich_all_ks'] is True for w in wr),
            max_inside_same_tile=max((w['inside_same_tile'] for w in wr if isinstance(w['inside_same_tile'], int)), default=0),
            max_inside_all=max((w['inside_all'] for w in wr if isinstance(w['inside_all'], int)), default=0),
        )

    summary = dict(
        data_domain='REAL_SKY_IR_TIMING_FLAGS_ERRORS_ONLY_NO_MAG_DOWNLOADED',
        enrolled_sources=len(src_rows),
        ok_sources=sum(r['status'] == 'OK' for r in src_rows),
        unknown_sources=sum(r['status'] != 'OK' for r in src_rows),
        evaluated_source_windows=len(win_rows),
        ir_qualified_sources_same_tile=sum(r['ir_rich_windows_same_tile'] > 0 for r in src_rows),
        ir_qualified_windows_same_tile=len(qual_rows),
        ir_qualified_sources_all_ks=sum(r['ir_rich_windows_all_ks'] > 0 for r in src_rows),
        ir_qualified_windows_all_ks=sum(w['ir_rich_all_ks'] is True for w in win_rows),
        by_tile=by_tile,
        by_tE={str(te): dict(
            windows=sum(w['tE_days'] == te for w in win_rows),
            ir_rich_same_tile=sum(w['tE_days'] == te and w['ir_rich_same_tile'] is True for w in win_rows),
            ir_rich_all_ks=sum(w['tE_days'] == te and w['ir_rich_all_ks'] is True for w in win_rows),
        ) for te in (30, 60, 120)},
    )
    (out / 'stage_b_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    lock_files = ['ir_sources.csv', 'ir_windows.csv', 'ir_times.csv', 'ir_qualified_lock.csv', 'stage_b_summary.json']
    (out / 'IR_LOCK.sha256').write_text(''.join(f'{p.hashb((out / fn).read_bytes())}  {fn}\n' for fn in lock_files))
    print('\n=== STAGE B COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase28/results'))
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    run(args.out, args.offline, args.workers)
