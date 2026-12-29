"""Phase 30 Stage B: Signal-blind Gaia DR4 (v5 CCD guard) + ASAS-SN Sky Patrol V3 joint coverage.

STRICT SIGNAL SEALING:
  - Raw Gaia DR4 CSVs archived under raw_gaia/ with SHA-256 receipts; parser reads ONLY
    AA_SAFE / PP_SAFE columns (centroid_pos_al and g_flux are NEVER parsed).
  - Raw ASAS-SN V3 CSVs archived under raw_asassn/ with SHA-256 receipts; parser reads ONLY
    B29.ASASSN_INFO_COLS (mag, flux, and limit are NEVER parsed).
  - Unchanged cadence rules: ASAS-SN single-band 12/3/3/10 + Gaia DR4 6/2/2/10.
  - Uses polite pacing (workers=1 on ASAS-SN V3) to stay well within the 500/day anonymous quota.
"""
import argparse, collections, csv, datetime, gzip, io, json, math, pathlib, statistics, sys, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase25_metadata as p
import phase25_cadence as c
import phase28_stage_a as A28
import phase28_stage_b as B28
import phase29_stage_b as B29
import phase30_detector as D30

ASASSN_BASE = B29.ASASSN_BASE
ASASSN_SERVE_ID = B29.ASASSN_SERVE_ID
ASASSN_RELEASE_ID = B29.ASASSN_RELEASE_ID
ASASSN_Q5_MASK = B29.ASASSN_Q5_MASK

AA_SAFE = ['source_id', 'transit_id', 'obs_time_tcb', 'obs_time_bary_corr', 'scan_pos_angle',
           'centroid_pos_error_al', 'ccd_proc_flags', 'used_by_agis_al', 'transit_proc_flags',
           'multipeak', 'blended', 'agis_source_excess_noise']
PP_SAFE = ['source_id', 'transit_id', 'g_obs_time', 'g_flux_error', 'g_n_obs']
assert 'centroid_pos_al' not in AA_SAFE and 'g_flux' not in PP_SAFE and 'g_flux_mag' not in PP_SAFE


def csv_rows_allowlist(csv_bytes, allow_cols):
    text = csv_bytes.decode('utf-8-sig', 'replace')
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith('#')]
    if not lines:
        return [], 'EMPTY_CSV'
    header = lines[0].split(',')
    missing = [col for col in allow_cols if col not in header]
    if missing:
        return [], f'MISSING_COLS:{",".join(missing)}'
    idx = {col: header.index(col) for col in allow_cols}
    out = []
    for vals in csv.reader(lines[1:]):
        if len(vals) < len(header):
            continue
        out.append({col: vals[i] for col, i in idx.items()})
    return out, 'OK'


def fetch_gaia_epoch(raw_g, field, sid, typ, allow_cols):
    url = c.gaia_url(sid, typ)
    tag = 'gaia_al' if typ == 'EPOCH_ASTROMETRY' else 'gaia_g'
    key = f'{field}_{sid}_{tag}'
    for attempt in range(4):
        k = key if attempt == 0 else f'{key}_r{attempt}'
        b, r = raw_g.get(k, url, timeout=90)
        if r.get('http') == 200 and not r.get('error'):
            rows, st = csv_rows_allowlist(b, allow_cols)
            if st == 'OK':
                return rows, 'OK'
            if raw_g.offline:
                return [], st
        if raw_g.offline:
            if not (raw_g.path / f'{key}_r{attempt + 1}.response').exists():
                break
        elif attempt < 3:
            time.sleep(2.5 * (attempt + 1))
    return [], f'HTTP_{r.get("http")}_{r.get("error","")}'


def resolve_match_polite(raw_a, sid):
    url = f'{ASASSN_BASE}/v3/stars/gaia/dr3/{sid}'
    b, r = raw_a.get(f'{sid}_match', url, timeout=60, retries=3)
    retry_idx = 1
    while r.get('http') in (429, 503) and retry_idx <= 3:
        rk = f'{sid}_match_r{retry_idx}'
        if raw_a.offline:
            if not (raw_a.path / f'{rk}.response').exists():
                break
        else:
            time.sleep(8.0 * retry_idx)
        b, r = raw_a.get(rk, url, timeout=60, retries=2)
        retry_idx += 1
    if r.get('http') == 404:
        return None, 'NO_MATCH_404', ''
    if r.get('http') != 200 or r.get('error'):
        return None, f'ACCESS_ERROR_HTTP_{r.get("http")}', ''
    try:
        j = json.loads(b.decode('utf-8'))
    except Exception as e:
        return None, f'JSON_ERROR:{e}', ''
    serve_id = str(j.get('serve_id', ''))
    matches = j.get('matches') or []
    exact = []
    for m in matches:
        dr4 = (m.get('gaia') or {}).get('dr4') or {}
        if str(dr4.get('source_id', '')) == str(sid) and m.get('quality') == 'unique' and dr4.get('quality') == 'unique':
            sep_mas = float(dr4.get('sep_mas', 1e9))
            if math.isfinite(sep_mas) and sep_mas <= 1000.0:
                exact.append((sep_mas, m))
    if len(exact) == 1:
        return exact[0][1], 'UNIQUE_DR4_MATCH', serve_id
    if not matches:
        return None, 'NO_MATCH_EMPTY', serve_id
    return None, f'AMBIGUOUS_OR_MISMATCH_N{len(matches)}_EX{len(exact)}', serve_id


def fetch_asassn_lc_polite(raw_a, field, sid, star_id):
    lc_url = f'{ASASSN_BASE}/v3/r/{ASASSN_SERVE_ID}/stars/{star_id}/lc?format=csv'
    key = f'{field}_{sid}_asassn_lc'
    b, r = raw_a.get(key, lc_url, timeout=90, retries=3)
    retry_idx = 1
    while r.get('http') in (429, 503) and retry_idx <= 3:
        rk = f'{key}_r{retry_idx}'
        if raw_a.offline:
            if not (raw_a.path / f'{rk}.response').exists():
                break
        else:
            time.sleep(8.0 * retry_idx)
        b, r = raw_a.get(rk, lc_url, timeout=90, retries=2)
        retry_idx += 1
    return b, r


def run(out_dir, offline=False, gaia_workers=3, asassn_pace_s=0.35):
    out_dir = pathlib.Path(out_dir)
    B28.verify_sha_lock(out_dir, 'STAGE_A_LOCK.sha256')
    cohort = list(csv.DictReader((out_dir / 'cohort_lock.csv').open()))
    cw_rows = list(csv.DictReader((out_dir / 'cohort_windows_lock.csv').open()))
    assert len(cohort) == 120 and len(cw_rows) == 1680

    wins_by_sid = collections.defaultdict(list)
    for w in cw_rows:
        wins_by_sid[w['gaia_source_id']].append((int(w['t0_tcb']), int(w['tE_days'])))

    raw_g = A28.RawP28(out_dir / 'raw_gaia', offline=offline)
    raw_a = B29.RawP29Asassn(out_dir / 'raw_asassn', offline=offline)

    # 1. Fetch Gaia DR4 epoch products (flat AL+G pool) + concurrently prefetch ASAS-SN V3 receipts on a separate polite thread
    def gaia_fetch_one(args):
        meta, typ, cols = args
        if not offline:
            time.sleep(0.05)
        return meta['gaia_source_id'], typ, fetch_gaia_epoch(raw_g, meta['field'], meta['gaia_source_id'], typ, cols)

    def asassn_prefetch_all():
        if offline:
            return
        for meta in cohort:
            sid = meta['gaia_source_id']
            field = meta['field']
            time.sleep(asassn_pace_s)
            match, mst, _ = resolve_match_polite(raw_a, sid)
            if match is not None:
                star_id = str(match['star_id'])
                time.sleep(asassn_pace_s)
                fetch_asassn_lc_polite(raw_a, field, sid, star_id)

    gaia_tasks = []
    for meta in cohort:
        gaia_tasks.append((meta, 'EPOCH_ASTROMETRY', AA_SAFE))
        gaia_tasks.append((meta, 'EPOCH_PHOTOMETRY', PP_SAFE))

    from threading import Thread
    t_asassn = Thread(target=asassn_prefetch_all, daemon=False)
    if not offline:
        t_asassn.start()

    fetched = {}
    with ThreadPoolExecutor(max_workers=gaia_workers) as ex:
        for sid, typ, res in ex.map(gaia_fetch_one, gaia_tasks):
            fetched[(sid, typ)] = res
            if len(fetched) % 20 == 0 or len(fetched) == len(gaia_tasks):
                print(f'[GAIA-DL] {len(fetched)}/{len(gaia_tasks)} files ready', flush=True)

    if not offline:
        t_asassn.join()

    gaia_map = {}
    for meta in cohort:
        sid = meta['gaia_source_id']
        field = meta['field']
        a_rows, sa = fetched[(sid, 'EPOCH_ASTROMETRY')]
        g_rows, sg = fetched[(sid, 'EPOCH_PHOTOMETRY')]
        tr_v5, tr_v4 = [], []
        n_al_v5 = n_gp = n_drop = 0
        g_status = 'OK'
        if sa != 'OK' or sg != 'OK':
            g_status = f'ACCESS_ERR_AL_{sa}_G_{sg}'
        else:
            try:
                tr_v5, n_al_v5, n_gp, n_drop = D30.gaia_transits_v5(a_rows, g_rows, sid)
                tr_v4, _, _ = c.gaia_transits(a_rows, g_rows, sid)
            except Exception as e:
                g_status = f'PARSE_ERR:{e}'
        print(f'[GAIA] {field} {sid}: status={g_status} v5={len(tr_v5)} v4={len(tr_v4)} drop_v5={n_drop}', flush=True)
        gaia_map[sid] = (sid, g_status, len(a_rows), len(g_rows), n_al_v5, n_gp, n_drop, len(tr_v4), tr_v5)

    # 2. Fetch ASAS-SN V3 match & LC politely (single-threaded pacing to avoid burst 429s)
    srcs = []
    t_all = []
    aw_all = []
    jw_all = []
    gaia_tr_rows = []
    diag_all_t0 = list(range(1800, 3561, 100))
    diag_joint = {t0: 0 for t0 in diag_all_t0}
    diag_gaia = {t0: 0 for t0 in diag_all_t0}
    diag_opt = {t0: 0 for t0 in diag_all_t0}

    for meta in cohort:
        sid = meta['gaia_source_id']
        field = meta['field']
        f_frac_16 = float(meta['f_frac_16as'])
        _, g_status, n_raw_al, n_raw_g, n_al_v5, n_gp, n_drop_v5, n_tr_v4, gt = gaia_map[sid]
        gaia_tr_rows.extend(gt)

        if not offline:
            time.sleep(asassn_pace_s)
        match, mst, serve_id = resolve_match_polite(raw_a, sid)

        src = dict(
            field=field,
            gaia_source_id=sid,
            gaia_g_mag=meta['gaia_g_mag'],
            f_frac_8as=meta['f_frac_8as'],
            f_frac_16as=meta['f_frac_16as'],
            f_frac_24as=meta['f_frac_24as'],
            n_nbr_16as=meta['n_nbr_16as'],
            gaia_status=g_status,
            gaia_raw_al=n_raw_al,
            gaia_raw_g=n_raw_g,
            gaia_paired_v5=len(gt),
            gaia_paired_v4_diag=n_tr_v4,
            gaia_dropped_v5_flag_or_single=n_drop_v5,
            match_status=mst,
            asassn_serve_id=serve_id,
            asassn_star_id='',
            asassn_name='',
            asassn_catalog_mag='',
            asassn_dr4_sep_mas='',
            lc_status='NOT_FETCHED',
            raw_rows=0,
            detected_rows=0,
            q5_masked_rows=0,
            clean_v_rows=0,
            clean_g_rows=0,
            distinct_v_nights=0,
            distinct_g_nights=0,
            gaia_rich_windows=0,
            opt_rich_v_windows=0,
            opt_rich_g_windows=0,
            opt_rich_any_band=0,
            joint_rich_v_windows=0,
            joint_rich_g_windows=0,
            joint_rich_primary_windows=0,
            med_mag_err_v_2017='',
            med_mag_err_g_2019='',
        )
        clean = []
        if match is not None:
            star_id = str(match['star_id'])
            dr4 = match['gaia']['dr4']
            src.update(
                asassn_star_id=star_id,
                asassn_name=str(match.get('name', '')),
                asassn_catalog_mag=str(match.get('mag', '')),
                asassn_dr4_sep_mas=str(dr4.get('sep_mas', '')),
            )
            if not offline:
                time.sleep(asassn_pace_s)
            b, r = fetch_asassn_lc_polite(raw_a, field, sid, star_id)
            if r.get('http') == 200 and not r.get('error'):
                rows, _, pst = B29.parse_asassn_info_only(b)
                src['lc_status'] = pst
                if pst == 'OK':
                    src['raw_rows'] = len(rows)
                    clean, n_det, n_mask = B29.clean_asassn_epochs(rows)
                    src['detected_rows'] = n_det
                    src['q5_masked_rows'] = n_mask
            else:
                src['lc_status'] = f'HTTP_{r.get("http")}_{r.get("error","")}'

        v_epochs = [e for e in clean if e['band'] == 'V']
        g_epochs = [e for e in clean if e['band'] == 'g']
        v_times = [e['mjd'] for e in v_epochs]
        g_times = [e['mjd'] for e in g_epochs]
        src['clean_v_rows'] = len(v_epochs)
        src['clean_g_rows'] = len(g_epochs)
        src['distinct_v_nights'] = c.n_days(v_times)
        src['distinct_g_nights'] = c.n_days(g_times)
        v17 = [e['mag_err'] for e in v_epochs if 2640 <= e['tcb'] <= 2880]
        g19 = [e['mag_err'] for e in g_epochs if 3320 <= e['tcb'] <= 3560]
        if v17:
            src['med_mag_err_v_2017'] = f'{statistics.median(v17):.5f}'
        if g19:
            src['med_mag_err_g_2019'] = f'{statistics.median(g19):.5f}'

        for e in clean:
            if e['band'] in ('V', 'g'):
                t_all.append(dict(
                    field=field,
                    gaia_source_id=sid,
                    asassn_star_id=src['asassn_star_id'],
                    band=e['band'],
                    curve=e['curve'],
                    aperture=e['aperture'],
                    mjd=f'{e["mjd"]:.6f}',
                    mag_err=f'{e["mag_err"]:.5f}',
                    flux_err=f'{e["flux_err"]:.6g}',
                ))

        lc_ok = src['lc_status'] == 'OK'
        g_ok = g_status == 'OK'
        # Diagnostic full-DR4 timing curve (tE=120)
        for t0d in diag_all_t0:
            gr_d = c.g_window(gt, t0d, 120)['gaia_rich'] if g_ok else False
            or_d = (c.independent_window(v_times, t0d, 120)['independent_rich'] or c.independent_window(g_times, t0d, 120)['independent_rich']) if lc_ok else False
            if gr_d: diag_gaia[t0d] += 1
            if or_d: diag_opt[t0d] += 1
            if gr_d and or_d: diag_joint[t0d] += 1

        for t0, te in wins_by_sid[sid]:
            gw = c.g_window(gt, t0, te) if g_ok else dict(al_inside='', al_before='', al_after='', al_outside='', al_scan_diverse='', al_median_sigma_mas='', g_inside='', gaia_rich='UNKNOWN')
            if gw['gaia_rich'] is True:
                src['gaia_rich_windows'] += 1
            if lc_ok:
                wv = c.independent_window(v_times, t0, te)
                wg = c.independent_window(g_times, t0, te)
                v_rich = bool(wv['independent_rich'])
                g_rich = bool(wg['independent_rich'])
                any_rich = bool(v_rich or g_rich)
                v_me = [e['mag_err'] for e in v_epochs if abs(e['tcb'] - t0) <= te]
                g_me = [e['mag_err'] for e in g_epochs if abs(e['tcb'] - t0) <= te]
                aw = dict(
                    field=field, gaia_source_id=sid, asassn_star_id=src['asassn_star_id'],
                    t0_tcb=t0, tE_days=te, lc_status=src['lc_status'],
                    v_inside=wv['inside_nights'], v_before=wv['before_nights'], v_after=wv['after_nights'], v_outside=wv['outside_nights'],
                    v_rich=v_rich, v_med_mag_err=f'{statistics.median(v_me):.5f}' if v_me else '',
                    g_inside=wg['inside_nights'], g_before=wg['before_nights'], g_after=wg['after_nights'], g_outside=wg['outside_nights'],
                    g_rich=g_rich, g_med_mag_err=f'{statistics.median(g_me):.5f}' if g_me else '',
                    any_single_band_rich=any_rich,
                )
            else:
                v_rich = g_rich = any_rich = 'UNKNOWN'
                aw = dict(
                    field=field, gaia_source_id=sid, asassn_star_id=src['asassn_star_id'],
                    t0_tcb=t0, tE_days=te, lc_status=src['lc_status'],
                    v_inside='', v_before='', v_after='', v_outside='', v_rich='UNKNOWN', v_med_mag_err='',
                    g_inside='', g_before='', g_after='', g_outside='', g_rich='UNKNOWN', g_med_mag_err='',
                    any_single_band_rich='UNKNOWN',
                )
            if g_ok and lc_ok:
                j_v = bool(v_rich and gw['gaia_rich'])
                j_g = bool(g_rich and gw['gaia_rich'])
                j_pri = bool(any_rich and gw['gaia_rich'])
            else:
                j_v = j_g = j_pri = 'UNKNOWN'
            if v_rich is True: src['opt_rich_v_windows'] += 1
            if g_rich is True: src['opt_rich_g_windows'] += 1
            if any_rich is True: src['opt_rich_any_band'] += 1
            if j_v is True: src['joint_rich_v_windows'] += 1
            if j_g is True: src['joint_rich_g_windows'] += 1
            if j_pri is True: src['joint_rich_primary_windows'] += 1
            aw_all.append(aw)
            jw_all.append(dict(
                field=field, gaia_source_id=sid, asassn_star_id=src['asassn_star_id'],
                gaia_g_mag=meta['gaia_g_mag'], f_frac_16as=meta['f_frac_16as'],
                t0_tcb=t0, tE_days=te,
                gaia_status=g_status, lc_status=src['lc_status'],
                v_inside=aw['v_inside'], v_rich=aw['v_rich'], v_med_mag_err=aw['v_med_mag_err'],
                g_inside=aw['g_inside'], g_rich=aw['g_rich'], g_med_mag_err=aw['g_med_mag_err'],
                any_single_band_rich=aw['any_single_band_rich'],
                al_inside=gw['al_inside'], al_before=gw['al_before'], al_after=gw['al_after'], al_outside=gw['al_outside'],
                al_scan_diverse=gw['al_scan_diverse'], al_median_sigma_mas=gw['al_median_sigma_mas'],
                g_gaia_inside=gw['g_inside'], gaia_rich=gw['gaia_rich'],
                joint_rich_v=j_v, joint_rich_g=j_g,
                joint_rich_primary=j_pri,
                best_band='V' if j_v is True else ('g' if j_g is True else ''),
            ))
        srcs.append(src)
        print(
            f'[ASASSN] {field} {sid}: G={float(meta["gaia_g_mag"]):.2f} f16={f_frac_16:.3f} '
            f'match={mst} lc={src["lc_status"]} V_n={src["distinct_v_nights"]} g_n={src["distinct_g_nights"]} '
            f'g_rich={src["gaia_rich_windows"]} joint_V={src["joint_rich_v_windows"]} joint_g={src["joint_rich_g_windows"]}',
            flush=True,
        )

    j_qual = [r for r in jw_all if r['joint_rich_primary'] is True]
    p.csv_write(out_dir / 'gaia_transits.csv', gaia_tr_rows, list(gaia_tr_rows[0].keys()) if gaia_tr_rows else ['source_id'])
    p.csv_write(out_dir / 'asassn_sources.csv', srcs, list(srcs[0].keys()))
    p.csv_write(out_dir / 'asassn_times.csv', t_all, list(t_all[0].keys()) if t_all else ['gaia_source_id'])
    p.csv_write(out_dir / 'asassn_windows.csv', aw_all, list(aw_all[0].keys()))
    p.csv_write(out_dir / 'joint_windows.csv', jw_all, list(jw_all[0].keys()))
    p.csv_write(out_dir / 'joint_qualified_windows.csv', j_qual, list(jw_all[0].keys()))

    by_field = {}
    for field in ('G010p14', 'G010m14', 'G350p14', 'G350m14'):
        sr = [r for r in srcs if r['field'] == field]
        wr = [r for r in jw_all if r['field'] == field]
        by_field[field] = dict(
            enrolled=len(sr),
            gaia_ok=sum(r['gaia_status'] == 'OK' for r in sr),
            matched_unique=sum(r['match_status'] == 'UNIQUE_DR4_MATCH' for r in sr),
            lc_ok=sum(r['lc_status'] == 'OK' for r in sr),
            sources_joint_rich_primary=sum(r['joint_rich_primary_windows'] > 0 for r in sr),
            windows_total=len(wr),
            windows_asassn_rich=sum(w['any_single_band_rich'] is True for w in wr),
            windows_gaia_rich=sum(w['gaia_rich'] is True for w in wr),
            windows_joint_rich_v=sum(w['joint_rich_v'] is True for w in wr),
            windows_joint_rich_g=sum(w['joint_rich_g'] is True for w in wr),
            windows_joint_rich_primary=sum(w['joint_rich_primary'] is True for w in wr),
        )

    by_window = {}
    for w in jw_all:
        k = f'{w["t0_tcb"]}_{w["tE_days"]}'
        d = by_window.setdefault(k, dict(total=0, v_rich=0, g_rich=0, gaia_rich=0, joint_primary=0))
        d['total'] += 1
        if w['v_rich'] is True: d['v_rich'] += 1
        if w['g_rich'] is True: d['g_rich'] += 1
        if w['gaia_rich'] is True: d['gaia_rich'] += 1
        if w['joint_rich_primary'] is True: d['joint_primary'] += 1

    summary = dict(
        data_domain='REAL_SKY_SIGNAL_BLIND_GAIA_DR4_V5_AND_ASASSN_V3_NO_FLUX_MAG_OR_CENTROID_READ',
        asassn_release_id=ASASSN_RELEASE_ID,
        asassn_serve_id=ASASSN_SERVE_ID,
        q5_mask_hex=hex(ASASSN_Q5_MASK),
        cohort_stars=len(srcs),
        gaia_ok_sources=sum(r['gaia_status'] == 'OK' for r in srcs),
        matched_unique_dr4=sum(r['match_status'] == 'UNIQUE_DR4_MATCH' for r in srcs),
        lc_ok_sources=sum(r['lc_status'] == 'OK' for r in srcs),
        lc_unknown_sources=sum(r['lc_status'] != 'OK' for r in srcs),
        total_gaia_transits_v5=sum(r['gaia_paired_v5'] for r in srcs),
        total_gaia_transits_v4_diag=sum(r['gaia_paired_v4_diag'] for r in srcs),
        total_gaia_dropped_v5_flag_or_single=sum(r['gaia_dropped_v5_flag_or_single'] for r in srcs),
        total_source_windows=len(jw_all),
        asassn_single_band_rich_windows=sum(w['any_single_band_rich'] is True for w in jw_all),
        gaia_rich_windows=sum(w['gaia_rich'] is True for w in jw_all),
        joint_rich_sources_primary=sum(r['joint_rich_primary_windows'] > 0 for r in srcs),
        joint_rich_windows_primary=len(j_qual),
        joint_rich_windows_v=sum(w['joint_rich_v'] is True for w in jw_all),
        joint_rich_windows_g=sum(w['joint_rich_g'] is True for w in jw_all),
        by_field=by_field,
        by_window=dict(sorted(by_window.items())),
        diagnostic_all_dr4_tE120=dict(gaia_rich=diag_gaia, opt_rich=diag_opt, joint_rich=diag_joint),
    )
    (out_dir / 'stage_b_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    lock_files = [
        'gaia_transits.csv', 'asassn_sources.csv', 'asassn_times.csv',
        'asassn_windows.csv', 'joint_windows.csv', 'joint_qualified_windows.csv', 'stage_b_summary.json',
    ]
    (out_dir / 'STAGE_B_LOCK.sha256').write_text(''.join(f'{p.hashb((out_dir / fn).read_bytes())}  {fn}\n' for fn in lock_files))
    print('\n=== PHASE 30 STAGE B COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase30/results'))
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--gaia-workers', type=int, default=3)
    ap.add_argument('--asassn-pace', type=float, default=0.35)
    args = ap.parse_args()
    run(args.out, offline=args.offline, gaia_workers=args.gaia_workers, asassn_pace_s=args.asassn_pace)
