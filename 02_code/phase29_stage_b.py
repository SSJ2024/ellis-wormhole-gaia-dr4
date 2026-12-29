"""Phase 29 Stage B: Signal-blind ASAS-SN Sky Patrol V3 + Gaia DR4 joint cadence verification.

Reuses the locked 75-star x 14-window = 1,050 source-window grid from Stage A (STAGE_A_LOCK.sha256)
and verified Phase 28 Gaia DR4 epoch transits (JOINT_COVERAGE_LOCK.sha256).

STRICT SIGNAL SEALING:
Raw ASAS-SN CSV bytes are archived verbatim with SHA256 receipts under raw_asassn/, while the parser
reads ONLY ASASSN_INFO_COLS (never 'mag', 'flux', or 'limit').
"""
import argparse, collections, csv, datetime, gzip, io, json, math, pathlib, statistics, sys, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase25_metadata as p
import phase25_cadence as c
import phase28_stage_b as B28

P28_RES = pathlib.Path('03_validation/phase28/results')
ASASSN_BASE = 'https://asassn-v3.ifa.hawaii.edu'
ASASSN_SERVE_ID = '59a069d24cd114b7'
ASASSN_RELEASE_ID = '85548276addd484b'
ASASSN_Q5_MASK = 0x617  # Default Q5 stellar mask: BAD_PIXEL|SAT|IMG_NOT_GOOD|NEG_PIXEL|POOR_WCS|POOR_ZP_FIT
ASASSN_INFO_COLS = ['bjd', 'mag_err', 'flux_err', 'quality', 'detected', 'camera', 'image_num', 'curve', 'field', 'band', 'aperture']
assert not ({'mag', 'flux', 'limit'} & set(ASASSN_INFO_COLS))


class RawP29Asassn:
    """Receipt-logged fetcher with gzip transport decompression and offline replay."""
    def __init__(self, path, offline=False, cap_bytes=64_000_000):
        self.path = pathlib.Path(path)
        self.path.mkdir(parents=True, exist_ok=True)
        self.offline = offline
        self.cap_bytes = cap_bytes

    def get(self, key, url, timeout=60, retries=3):
        rp = self.path / f'{key}.response'
        mp = self.path / f'{key}.json'
        if rp.exists() and mp.exists():
            b = rp.read_bytes()
            r = json.loads(mp.read_text())
            assert r['url'] == url and p.hashb(b) == r['sha256'], key
            return b, r
        if self.offline:
            raise FileNotFoundError(key)
        last_b, last_r = b'', {}
        for attempt in range(retries):
            r = {'url': url, 'attempt': attempt, 'utc': datetime.datetime.now(datetime.timezone.utc).isoformat()}
            try:
                req = urllib.request.Request(
                    url,
                    headers={
                        'User-Agent': 'EllisWormhole-Phase29/1.0 (public archive reproducibility)',
                        'Accept-Encoding': 'gzip',
                    },
                )
                with urllib.request.urlopen(req, timeout=timeout) as f:
                    raw_b = f.read(self.cap_bytes + 1)
                    enc = f.headers.get('Content-Encoding', '')
                    b = gzip.decompress(raw_b) if enc.lower() == 'gzip' else raw_b
                    r.update(
                        http=f.status,
                        final_url=f.geturl(),
                        content_type=f.headers.get('Content-Type'),
                        content_encoding=enc,
                        wire_bytes=len(raw_b),
                        serve_id=f.headers.get('X-SP3-Serve-Id', ''),
                    )
                    if len(raw_b) > self.cap_bytes:
                        r['error'] = 'response cap exceeded'
            except urllib.error.HTTPError as e:
                b = e.read(500_000)
                r.update(http=e.code, error=str(e), final_url=e.geturl())
            except Exception as e:
                b = b''
                r.update(http=None, error=repr(e))
            r.update(sha256=p.hashb(b), bytes=len(b))
            last_b, last_r = b, r
            if r.get('http') in (200, 404) and not r.get('error'):
                break
            if attempt + 1 < retries:
                time.sleep(2.5 * (attempt + 1))
        rp.write_bytes(last_b)
        mp.write_text(json.dumps(last_r, indent=2) + '\n')
        return last_b, last_r


def parse_asassn_info_only(csv_bytes):
    """Parse ASAS-SN SP3-CSV using STRICT ASASSN_INFO_COLS allowlist (never reads mag, flux, or limit)."""
    text = csv_bytes.decode('utf-8', 'replace')
    comments = []
    body_lines = []
    for line in text.splitlines():
        if not line:
            continue
        if line.startswith('#'):
            comments.append(line)
        else:
            body_lines.append(line)
    if not body_lines:
        return [], comments, 'EMPTY_CSV'
    header = body_lines[0].split(',')
    missing = [col for col in ASASSN_INFO_COLS if col not in header]
    if missing:
        return [], comments, f'MISSING_COLS:{",".join(missing)}'
    idx = {col: header.index(col) for col in ASASSN_INFO_COLS}
    rows = []
    reader = csv.reader(body_lines[1:])
    for vals in reader:
        if len(vals) < len(header):
            continue
        rows.append({col: vals[i] for col, i in idx.items()})
    return rows, comments, 'OK'


def clean_asassn_epochs(rows):
    """Apply frozen Phase 29 Q5 mask (0x617), detected==True, finite bjd, 0 < mag_err < 1.0, flux_err > 0."""
    clean = []
    n_det = 0
    n_masked = 0
    for r in rows:
        det = str(r['detected']).strip().lower() in ('true', '1', 't')
        if det:
            n_det += 1
        try:
            q = int(r['quality'], 0) if r['quality'] != '' else 0
            bjd = float(r['bjd'])
            me = float(r['mag_err'])
            fe = float(r['flux_err'])
        except (ValueError, TypeError):
            continue
        if (q & ASASSN_Q5_MASK) != 0:
            n_masked += 1
            continue
        if not det or not math.isfinite(bjd) or not math.isfinite(me) or not math.isfinite(fe):
            continue
        if not (0.0 < me < 1.0 and fe > 0.0):
            continue
        mjd = bjd - 2400000.5
        clean.append(dict(
            mjd=mjd,
            tcb=mjd - 55197.0,
            mag_err=me,
            flux_err=fe,
            band=r['band'].strip(),
            curve=r['curve'].strip(),
            camera=r['camera'].strip(),
            aperture=r['aperture'].strip(),
            field=r['field'].strip(),
        ))
    return clean, n_det, n_masked


def resolve_match(raw, sid):
    url = f'{ASASSN_BASE}/v3/stars/gaia/dr3/{sid}'
    b, r = raw.get(f'{sid}_match', url)
    # If cached initial attempt hit HTTP 429 rate-limiting, politely retry under deterministic suffix keys
    retry_idx = 1
    while r.get('http') == 429 and retry_idx <= 3:
        if not raw.offline:
            time.sleep(6.0 * retry_idx)
        rk = f'{sid}_match_r{retry_idx}'
        if raw.offline and not (raw.path / f'{rk}.response').exists():
            break
        b, r = raw.get(rk, url, timeout=60, retries=2)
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


def run(out_dir, offline=False, workers=2):
    out_dir = pathlib.Path(out_dir)
    B28.verify_sha_lock(out_dir, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(P28_RES, 'JOINT_COVERAGE_LOCK.sha256')

    crowd = list(csv.DictReader((out_dir / 'crowding_gaia_24as.csv').open()))
    cw_rows = list(csv.DictReader((out_dir / 'cohort_windows_lock.csv').open()))
    assert len(crowd) == 75 and len(cw_rows) == 1050

    # Load verified Phase 28 Gaia DR4 paired transits
    gaia_tr = collections.defaultdict(list)
    with (P28_RES / 'gaia_transits.csv').open() as f:
        for row in csv.DictReader(f):
            gaia_tr[row['source_id']].append(dict(
                al_tcb_day=float(row['al_tcb_day']),
                g_tcb_day=float(row['g_tcb_day']),
                scan_axial_deg=float(row['scan_axial_deg']),
                al_sigma_mas=float(row['al_sigma_mas']),
            ))

    wins_by_sid = collections.defaultdict(list)
    for w in cw_rows:
        wins_by_sid[w['gaia_source_id']].append((int(w['t0_tcb']), int(w['tE_days'])))

    raw = RawP29Asassn(out_dir / 'raw_asassn', offline=offline)

    def work(meta):
        sid = meta['gaia_source_id']
        tile = meta['tile']
        f_frac_16 = float(meta['f_frac_16as'])
        if not offline:
            time.sleep(0.15)
        match, mst, serve_id = resolve_match(raw, sid)
        src = dict(
            tile=tile,
            gaia_source_id=sid,
            virac_sourceid=meta['virac_sourceid'],
            gaia_g_mag=meta['gaia_g_mag'],
            f_frac_8as=meta['f_frac_8as'],
            f_frac_16as=meta['f_frac_16as'],
            f_frac_24as=meta['f_frac_24as'],
            n_nbr_16as=meta['n_nbr_16as'],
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
            ir_opt_rich_v_windows=0,
            ir_opt_rich_g_windows=0,
            ir_opt_rich_any_band=0,
            joint_rich_v_windows=0,
            joint_rich_g_windows=0,
            joint_rich_primary_windows=0,
            joint_rich_combined_vg_diag=0,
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
            lc_url = f'{ASASSN_BASE}/v3/r/{ASASSN_SERVE_ID}/stars/{star_id}/lc?format=csv'
            b, r = raw.get(f'{tile}_{sid}_asassn_lc', lc_url, timeout=90)
            if r.get('http') == 200 and not r.get('error'):
                rows, _, pst = parse_asassn_info_only(b)
                src['lc_status'] = pst
                if pst == 'OK':
                    src['raw_rows'] = len(rows)
                    clean, n_det, n_mask = clean_asassn_epochs(rows)
                    src['detected_rows'] = n_det
                    src['q5_masked_rows'] = n_mask
            else:
                src['lc_status'] = f'HTTP_{r.get("http")}_{r.get("error","")}'

        v_epochs = [e for e in clean if e['band'] == 'V']
        g_epochs = [e for e in clean if e['band'] == 'g']
        v_times = [e['mjd'] for e in v_epochs]
        g_times = [e['mjd'] for e in g_epochs]
        vg_times = [e['mjd'] for e in clean if e['band'] in ('V', 'g')]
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

        # Save timing+error summary rows only (no mag/flux!)
        t_rows = [
            dict(
                tile=tile,
                gaia_source_id=sid,
                asassn_star_id=src['asassn_star_id'],
                band=e['band'],
                curve=e['curve'],
                aperture=e['aperture'],
                mjd=f'{e["mjd"]:.6f}',
                mag_err=f'{e["mag_err"]:.5f}',
                flux_err=f'{e["flux_err"]:.6g}',
            )
            for e in clean
            if e['band'] in ('V', 'g')
        ]

        aw_rows = []
        jw_rows = []
        gt = gaia_tr[sid]
        lc_ok = src['lc_status'] == 'OK'
        for t0, te in wins_by_sid[sid]:
            gw = c.g_window(gt, t0, te)
            if gw['gaia_rich']:
                src['gaia_rich_windows'] += 1
            if lc_ok:
                wv = c.independent_window(v_times, t0, te)
                wg = c.independent_window(g_times, t0, te)
                wvg = c.independent_window(vg_times, t0, te)
                v_rich = bool(wv['independent_rich'])
                g_rich = bool(wg['independent_rich'])
                any_rich = bool(v_rich or g_rich)
                vg_comb_rich = bool(wvg['independent_rich'])
                j_v = bool(v_rich and gw['gaia_rich'])
                j_g = bool(g_rich and gw['gaia_rich'])
                j_pri = bool(any_rich and gw['gaia_rich'])
                j_comb = bool(vg_comb_rich and gw['gaia_rich'])
                if v_rich: src['ir_opt_rich_v_windows'] += 1
                if g_rich: src['ir_opt_rich_g_windows'] += 1
                if any_rich: src['ir_opt_rich_any_band'] += 1
                if j_v: src['joint_rich_v_windows'] += 1
                if j_g: src['joint_rich_g_windows'] += 1
                if j_pri: src['joint_rich_primary_windows'] += 1
                if j_comb: src['joint_rich_combined_vg_diag'] += 1
                v_me = [e['mag_err'] for e in v_epochs if abs(e['tcb'] - t0) <= te]
                g_me = [e['mag_err'] for e in g_epochs if abs(e['tcb'] - t0) <= te]
                aw = dict(
                    tile=tile, gaia_source_id=sid, asassn_star_id=src['asassn_star_id'],
                    t0_tcb=t0, tE_days=te, lc_status=src['lc_status'],
                    v_inside=wv['inside_nights'], v_before=wv['before_nights'], v_after=wv['after_nights'], v_outside=wv['outside_nights'],
                    v_rich=v_rich, v_med_mag_err=f'{statistics.median(v_me):.5f}' if v_me else '',
                    g_inside=wg['inside_nights'], g_before=wg['before_nights'], g_after=wg['after_nights'], g_outside=wg['outside_nights'],
                    g_rich=g_rich, g_med_mag_err=f'{statistics.median(g_me):.5f}' if g_me else '',
                    vg_comb_inside=wvg['inside_nights'], vg_comb_rich=vg_comb_rich,
                    any_single_band_rich=any_rich,
                )
            else:
                aw = dict(
                    tile=tile, gaia_source_id=sid, asassn_star_id=src['asassn_star_id'],
                    t0_tcb=t0, tE_days=te, lc_status=src['lc_status'],
                    v_inside='', v_before='', v_after='', v_outside='', v_rich='UNKNOWN', v_med_mag_err='',
                    g_inside='', g_before='', g_after='', g_outside='', g_rich='UNKNOWN', g_med_mag_err='',
                    vg_comb_inside='', vg_comb_rich='UNKNOWN', any_single_band_rich='UNKNOWN',
                )
                j_v = j_g = j_pri = j_comb = 'UNKNOWN'
            aw_rows.append(aw)
            jw = dict(
                tile=tile, gaia_source_id=sid, asassn_star_id=src['asassn_star_id'],
                gaia_g_mag=meta['gaia_g_mag'], f_frac_16as=meta['f_frac_16as'],
                t0_tcb=t0, tE_days=te,
                lc_status=src['lc_status'],
                v_inside=aw['v_inside'], v_rich=aw['v_rich'], v_med_mag_err=aw['v_med_mag_err'],
                g_inside=aw['g_inside'], g_rich=aw['g_rich'], g_med_mag_err=aw['g_med_mag_err'],
                any_single_band_rich=aw['any_single_band_rich'],
                al_inside=gw['al_inside'], al_before=gw['al_before'], al_after=gw['al_after'], al_outside=gw['al_outside'],
                al_scan_diverse=gw['al_scan_diverse'], al_median_sigma_mas=gw['al_median_sigma_mas'],
                g_gaia_inside=gw['g_inside'], gaia_rich=gw['gaia_rich'],
                joint_rich_v=j_v, joint_rich_g=j_g,
                joint_rich_primary=j_pri,
                joint_rich_combined_vg_diag=j_comb,
                best_band='V' if j_v is True else ('g' if j_g is True else ''),
            )
            jw_rows.append(jw)
        print(
            f'[ASASSN] {tile} {sid}: match={mst} lc={src["lc_status"]} '
            f'V_n={src["distinct_v_nights"]} g_n={src["distinct_g_nights"]} '
            f'f16={f_frac_16:.3f} g_rich={src["gaia_rich_windows"]} '
            f'joint_V={src["joint_rich_v_windows"]} joint_g={src["joint_rich_g_windows"]} joint_pri={src["joint_rich_primary_windows"]}',
            flush=True,
        )
        return src, t_rows, aw_rows, jw_rows

    with ThreadPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(work, crowd))

    srcs = [x[0] for x in results]
    t_all = [r for x in results for r in x[1]]
    aw_all = [r for x in results for r in x[2]]
    jw_all = [r for x in results for r in x[3]]
    j_qual = [r for r in jw_all if r['joint_rich_primary'] is True]

    p.csv_write(out_dir / 'asassn_sources.csv', srcs, list(srcs[0].keys()))
    p.csv_write(out_dir / 'asassn_times.csv', t_all, list(t_all[0].keys()) if t_all else ['gaia_source_id'])
    p.csv_write(out_dir / 'asassn_windows.csv', aw_all, list(aw_all[0].keys()))
    p.csv_write(out_dir / 'joint_windows.csv', jw_all, list(jw_all[0].keys()))
    p.csv_write(out_dir / 'joint_qualified_windows.csv', j_qual, list(jw_all[0].keys()))

    by_tile = {}
    for tile in ('b310', 'b295', 'b296'):
        sr = [r for r in srcs if r['tile'] == tile]
        wr = [r for r in jw_all if r['tile'] == tile]
        by_tile[tile] = dict(
            enrolled=len(sr),
            matched_unique=sum(r['match_status'] == 'UNIQUE_DR4_MATCH' for r in sr),
            lc_ok=sum(r['lc_status'] == 'OK' for r in sr),
            sources_joint_rich_primary=sum(r['joint_rich_primary_windows'] > 0 for r in sr),
            windows_total=len(wr),
            windows_asassn_single_band_rich=sum(w['any_single_band_rich'] is True for w in wr),
            windows_gaia_rich=sum(w['gaia_rich'] is True for w in wr),
            windows_joint_rich_v=sum(w['joint_rich_v'] is True for w in wr),
            windows_joint_rich_g=sum(w['joint_rich_g'] is True for w in wr),
            windows_joint_rich_primary=sum(w['joint_rich_primary'] is True for w in wr),
            windows_joint_rich_f16_ge_0p50=sum(w['joint_rich_primary'] is True and float(w['f_frac_16as']) >= 0.50 for w in wr),
            windows_joint_rich_f16_ge_0p80=sum(w['joint_rich_primary'] is True and float(w['f_frac_16as']) >= 0.80 for w in wr),
        )

    by_t0_te = {}
    for w in jw_all:
        k = f'{w["t0_tcb"]}_{w["tE_days"]}'
        d = by_t0_te.setdefault(k, dict(total=0, v_rich=0, g_rich=0, gaia_rich=0, joint_primary=0, joint_f16_ge_0p50=0))
        d['total'] += 1
        if w['v_rich'] is True: d['v_rich'] += 1
        if w['g_rich'] is True: d['g_rich'] += 1
        if w['gaia_rich'] is True: d['gaia_rich'] += 1
        if w['joint_rich_primary'] is True:
            d['joint_primary'] += 1
            if float(w['f_frac_16as']) >= 0.50:
                d['joint_f16_ge_0p50'] += 1

    summary = dict(
        data_domain='REAL_SKY_ASASSN_V3_TIMING_ERRORS_FLAGS_ONLY_NO_MAG_OR_FLUX_READ',
        asassn_release_id=ASASSN_RELEASE_ID,
        asassn_serve_id=ASASSN_SERVE_ID,
        q5_mask_hex=hex(ASASSN_Q5_MASK),
        cohort_stars=len(srcs),
        matched_unique_dr4=sum(r['match_status'] == 'UNIQUE_DR4_MATCH' for r in srcs),
        lc_ok_sources=sum(r['lc_status'] == 'OK' for r in srcs),
        lc_unknown_sources=sum(r['lc_status'] != 'OK' for r in srcs),
        total_source_windows=len(jw_all),
        asassn_single_band_rich_windows=sum(w['any_single_band_rich'] is True for w in jw_all),
        gaia_rich_windows=sum(w['gaia_rich'] is True for w in jw_all),
        joint_rich_sources_primary=sum(r['joint_rich_primary_windows'] > 0 for r in srcs),
        joint_rich_windows_primary=len(j_qual),
        joint_rich_windows_v=sum(w['joint_rich_v'] is True for w in jw_all),
        joint_rich_windows_g=sum(w['joint_rich_g'] is True for w in jw_all),
        joint_rich_windows_combined_vg_diag=sum(w['joint_rich_combined_vg_diag'] is True for w in jw_all),
        crowding_strata_joint_rich_windows=dict(
            all=len(j_qual),
            f_frac_16as_ge_0p20=sum(float(w['f_frac_16as']) >= 0.20 for w in j_qual),
            f_frac_16as_ge_0p50=sum(float(w['f_frac_16as']) >= 0.50 for w in j_qual),
            f_frac_16as_ge_0p80=sum(float(w['f_frac_16as']) >= 0.80 for w in j_qual),
        ),
        crowding_strata_joint_rich_sources=dict(
            all=len({w['gaia_source_id'] for w in j_qual}),
            f_frac_16as_ge_0p20=len({w['gaia_source_id'] for w in j_qual if float(w['f_frac_16as']) >= 0.20}),
            f_frac_16as_ge_0p50=len({w['gaia_source_id'] for w in j_qual if float(w['f_frac_16as']) >= 0.50}),
            f_frac_16as_ge_0p80=len({w['gaia_source_id'] for w in j_qual if float(w['f_frac_16as']) >= 0.80}),
        ),
        by_tile=by_tile,
        by_window=dict(sorted(by_t0_te.items())),
    )
    (out_dir / 'stage_b_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    lock_files = ['asassn_sources.csv', 'asassn_times.csv', 'asassn_windows.csv', 'joint_windows.csv', 'joint_qualified_windows.csv', 'stage_b_summary.json']
    (out_dir / 'STAGE_B_LOCK.sha256').write_text(''.join(f'{p.hashb((out_dir / fn).read_bytes())}  {fn}\n' for fn in lock_files))
    print('\n=== STAGE B COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase29/results'))
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--workers', type=int, default=2)
    args = ap.parse_args()
    run(args.out, offline=args.offline, workers=args.workers)
