"""Phase 28 Stage C: Gaia DR4 AL+G cadence verification for IR-qualified sources.
Raw DataLink CSV bytes are archived intact in raw_gaia/, while this script reads ONLY the
approved information-only columns (phase25_cadence.AA / PP) — never fluxes or centroids.
"""
import argparse, collections, csv, json, pathlib, time
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as p
import phase25_cadence as c
from phase28_stage_a import RawP28
from phase28_stage_b import verify_sha_lock

def fetch_gaia_dl(raw, key, sid, typ, fields, retries=4):
    u = c.gaia_url(sid, typ)
    for attempt in range(retries):
        k = key if attempt == 0 else f'{key}_r{attempt}'
        b, r = raw.get(k, u, timeout=90)
        if r.get('http') == 200 and not r.get('error'):
            try:
                return p.csv_rows(b, fields), 'OK'
            except Exception as e:
                if raw.offline:
                    return [], f'SCHEMA_ERROR:{e}'
        if not raw.offline and attempt + 1 < retries:
            time.sleep(3 * (attempt + 1))
    return [], f'HTTP_{r.get("http")}_{r.get("error","")}'

def run(out, offline=False, workers=3, max_sources=None):
    out = pathlib.Path(out)
    verify_sha_lock(out, 'IR_LOCK.sha256')
    raw = RawP28(out / 'raw_gaia', offline=offline)

    ir_sources = list(csv.DictReader((out / 'ir_sources.csv').open()))
    ir_windows = list(csv.DictReader((out / 'ir_windows.csv').open()))
    qual_wins = list(csv.DictReader((out / 'ir_qualified_lock.csv').open()))

    qual_sids = sorted({w['gaia_source_id'] for w in qual_wins}, key=int)
    # Deterministic lookup by source_id
    src_meta = {r['gaia_source_id']: r for r in ir_sources}
    wins_by_sid = collections.defaultdict(list)
    for w in ir_windows:
        wins_by_sid[w['gaia_source_id']].append(w)

    if max_sources is not None:
        qual_sids = qual_sids[:max_sources]

    def work(sid):
        sm = src_meta[sid]; tile = sm['tile']; vid = sm['virac_sourceid']
        a_rows, sa = fetch_gaia_dl(raw, f'{tile}_{sid}_gaia_al', sid, 'EPOCH_ASTROMETRY', c.AA)
        g_rows, sg = fetch_gaia_dl(raw, f'{tile}_{sid}_gaia_g', sid, 'EPOCH_PHOTOMETRY', c.PP)
        s = dict(
            tile=tile, gaia_source_id=sid, virac_sourceid=vid, gaia_g_mag=sm['gaia_g_mag'],
            ir_rich_windows_same_tile=int(sm['ir_rich_windows_same_tile']),
            ir_rich_windows_all_ks=int(sm['ir_rich_windows_all_ks']),
            gaia_al_status=sa, gaia_g_status=sg, gaia_status='OK',
            raw_al_rows=len(a_rows), raw_g_rows=len(g_rows),
            al_clean_transits=0, g_clean_transits=0, paired_transits=0,
            gaia_rich_windows_in_nom=0, joint_rich_windows_same_tile=0, joint_rich_windows_all_ks=0,
            n_windows_eval=len(wins_by_sid[sid]),
        )
        transits = []
        j_wins = []
        try:
            if sa != 'OK' or sg != 'OK':
                raise ValueError(f'al={sa} g={sg}')
            transits, na, ng = c.gaia_transits(a_rows, g_rows, sid)
            s.update(al_clean_transits=na, g_clean_transits=ng, paired_transits=len(transits))
        except Exception as e:
            s['gaia_status'] = f'ACCESS_OR_SCHEMA_INCOMPLETE:{e}'

        for w in wins_by_sid[sid]:
            t0 = int(w['t0_tcb']); te = int(w['tE_days'])
            ir_st = w['ir_rich_same_tile'] == 'True'
            ir_ak = w['ir_rich_all_ks'] == 'True'
            row = dict(
                tile=tile, gaia_source_id=sid, virac_sourceid=vid, t0_tcb=t0, tE_days=te,
                inside_same_tile=w['inside_same_tile'], before_same_tile=w['before_same_tile'],
                after_same_tile=w['after_same_tile'], outside_same_tile=w['outside_same_tile'],
                ir_rich_same_tile=ir_st, ir_rich_all_ks=ir_ak,
                gaia_status=s['gaia_status'],
            )
            if s['gaia_status'] == 'OK':
                gw = c.g_window(transits, t0, te)
                row.update(gw)
                if gw['gaia_rich']:
                    s['gaia_rich_windows_in_nom'] += 1
                j_st = bool(ir_st and gw['gaia_rich'])
                j_ak = bool(ir_ak and gw['gaia_rich'])
                row['joint_rich_same_tile'] = j_st
                row['joint_rich_all_ks'] = j_ak
                if j_st:
                    s['joint_rich_windows_same_tile'] += 1
                if j_ak:
                    s['joint_rich_windows_all_ks'] += 1
            else:
                row.update(gaia_rich='UNKNOWN', joint_rich_same_tile='UNKNOWN', joint_rich_all_ks='UNKNOWN')
            j_wins.append(row)
        print(f'[GAIA] {tile} {sid}: status={s["gaia_status"]} paired={s["paired_transits"]} g_rich={s["gaia_rich_windows_in_nom"]} joint_same={s["joint_rich_windows_same_tile"]} joint_all={s["joint_rich_windows_all_ks"]}', flush=True)
        return s, transits, j_wins

    with ThreadPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(work, qual_sids))

    g_src = [x[0] for x in results]
    g_tr = [t for x in results for t in x[1]]
    j_wins = [w for x in results for w in x[2]]

    src_cols = list(g_src[0].keys()) if g_src else ['gaia_source_id']
    tr_cols = list(g_tr[0].keys()) if g_tr else ['source_id']
    jw_cols = list(dict.fromkeys(k for r in j_wins for k in r)) if j_wins else ['gaia_source_id']

    p.csv_write(out / 'gaia_sources.csv', g_src, src_cols)
    p.csv_write(out / 'gaia_transits.csv', g_tr, tr_cols)
    p.csv_write(out / 'joint_windows.csv', j_wins, jw_cols)

    joint_qual = [w for w in j_wins if w['joint_rich_same_tile'] is True]
    p.csv_write(out / 'joint_qualified_windows.csv', joint_qual, jw_cols)

    by_tile = {}
    for tile in ('b310', 'b295', 'b296'):
        sr = [r for r in g_src if r['tile'] == tile]
        wr = [r for r in j_wins if r['tile'] == tile]
        by_tile[tile] = dict(
            ir_qualified_sources_tested=len(sr),
            gaia_ok=sum(r['gaia_status'] == 'OK' for r in sr),
            gaia_unknown=sum(r['gaia_status'] != 'OK' for r in sr),
            sources_with_gaia_rich=sum(r['gaia_rich_windows_in_nom'] > 0 for r in sr),
            sources_with_joint_rich_same_tile=sum(r['joint_rich_windows_same_tile'] > 0 for r in sr),
            sources_with_joint_rich_all_ks=sum(r['joint_rich_windows_all_ks'] > 0 for r in sr),
            windows_gaia_rich=sum(w['gaia_rich'] is True for w in wr),
            windows_joint_rich_same_tile=sum(w['joint_rich_same_tile'] is True for w in wr),
            windows_joint_rich_all_ks=sum(w['joint_rich_all_ks'] is True for w in wr),
        )

    summary = dict(
        data_domain='REAL_SKY_TIMING_ERRORS_SCAN_FLAGS_ONLY_NO_FLUX_OR_CENTROID_READ',
        ir_qualified_sources_tested=len(g_src),
        gaia_ok_sources=sum(r['gaia_status'] == 'OK' for r in g_src),
        gaia_unknown_sources=sum(r['gaia_status'] != 'OK' for r in g_src),
        total_source_windows=len(j_wins),
        gaia_rich_sources=sum(r['gaia_rich_windows_in_nom'] > 0 for r in g_src),
        gaia_rich_windows=sum(w['gaia_rich'] is True for w in j_wins),
        joint_rich_sources_same_tile=sum(r['joint_rich_windows_same_tile'] > 0 for r in g_src),
        joint_rich_windows_same_tile=len(joint_qual),
        joint_rich_sources_all_ks=sum(r['joint_rich_windows_all_ks'] > 0 for r in g_src),
        joint_rich_windows_all_ks=sum(w['joint_rich_all_ks'] is True for w in j_wins),
        by_tile=by_tile,
        by_tE={str(te): dict(
            windows=sum(w['tE_days'] == te for w in j_wins),
            ir_rich_same_tile=sum(w['tE_days'] == te and w['ir_rich_same_tile'] is True for w in j_wins),
            gaia_rich=sum(w['tE_days'] == te and w['gaia_rich'] is True for w in j_wins),
            joint_rich_same_tile=sum(w['tE_days'] == te and w['joint_rich_same_tile'] is True for w in j_wins),
        ) for te in (30, 60, 120)},
    )
    (out / 'stage_c_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    lock_files = ['gaia_sources.csv', 'gaia_transits.csv', 'joint_windows.csv', 'joint_qualified_windows.csv', 'stage_c_summary.json']
    (out / 'JOINT_COVERAGE_LOCK.sha256').write_text(''.join(f'{p.hashb((out / fn).read_bytes())}  {fn}\n' for fn in lock_files))
    print('\n=== STAGE C COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase28/results'))
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--workers', type=int, default=3)
    ap.add_argument('--max-sources', type=int)
    args = ap.parse_args()
    run(args.out, args.offline, args.workers, args.max_sources)
