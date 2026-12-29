"""Phase 28 Stage A: tile footprint reconciliation, historical exclusions, and disjoint metadata-only enrollment.
No light-curve magnitudes, Gaia epoch fluxes, centroids, or residuals are downloaded or inspected.
"""
import argparse, collections, csv, datetime, hashlib, io, json, math, pathlib, statistics, time, urllib.error, urllib.parse, urllib.request, zipfile
import phase25_metadata as p
import phase25_cadence as c
from phase26_archive_first import prop, dist, virac_tap, parse_count

NS = 'phase28-astra-tiles-20261229'
TILES = {
    'b310': (272.19, -24.09),
    'b295': (272.47, -25.88),
    'b296': (273.25, -24.60),
}
RADIUS_DEG = 0.05
VIRAC_PAD_DEG = 0.05 + 2.0 / 3600.0
ENROLL_PER_TILE = 25
OBS_COLS = ['catid', 'filename', 'tile', 'ob', 'filter', 'ra', 'de', 'l', 'b', 'exptime', 'mjdobs', 'airmass', 'seeing']
GAIA_PARENT_COLS = ['source_id', 'ra', 'dec', 'ref_epoch', 'pmra', 'pmdec', 'phot_g_mean_mag', 'has_epoch_astrometry', 'has_epoch_photometry']
GAIA_NB_COLS = ['source_id', 'ra', 'dec', 'ref_epoch', 'pmra', 'pmdec', 'phot_g_mean_mag']
VIRAC_SRC_COLS = ['sourceid', 'ra', 'de', 'ref_epoch', 'duplicate', 'pmra', 'pmde', 'pmra_error', 'pmde_error', 'phot_ks_n_epochs']
GAIA_TAP = 'https://gea.esac.esa.int/tap-server/tap'
ESO_TAP = 'https://archive.eso.org/tap_cat/sync'
NOM_PATH = pathlib.Path('03_validation/phase27/results/nominated_windows.csv')

class RawP28:
    """Deterministic byte-receipt fetcher supporting larger responses, polite retries, and offline replay."""
    def __init__(self, path, offline=False, cap_bytes=64_000_000):
        self.path = pathlib.Path(path)
        self.path.mkdir(parents=True, exist_ok=True)
        self.offline = offline
        self.cap_bytes = cap_bytes

    def get(self, key, url, data=None, timeout=90, accept='text/csv, */*'):
        rp = self.path / f'{key}.response'
        mp = self.path / f'{key}.json'
        if rp.exists() and mp.exists():
            b = rp.read_bytes()
            r = json.loads(mp.read_text())
            assert r['url'] == url and r['request_data'] == data and p.hashb(b) == r['sha256'], key
            return b, r
        if self.offline:
            raise FileNotFoundError(key)
        r = {'url': url, 'request_data': data, 'utc': datetime.datetime.now(datetime.timezone.utc).isoformat()}
        try:
            req = urllib.request.Request(
                url,
                data=data.encode('utf-8') if data else None,
                headers={'User-Agent': 'EllisWormhole-Phase28/1.0 (public archive reproducibility)', 'Accept': accept},
            )
            with urllib.request.urlopen(req, timeout=timeout) as f:
                b = f.read(self.cap_bytes + 1)
                r.update(http=f.status, final_url=f.geturl(), content_type=f.headers.get('Content-Type'))
                if len(b) > self.cap_bytes:
                    r['error'] = 'response cap exceeded'
        except urllib.error.HTTPError as e:
            b = e.read(1_000_000)
            r.update(http=e.code, error=str(e), final_url=e.geturl())
        except Exception as e:
            b = b''
            r.update(http=None, error=repr(e))
        r.update(sha256=p.hashb(b), bytes=len(b))
        rp.write_bytes(b)
        mp.write_text(json.dumps(r, indent=2) + '\n')
        print(f'[RAW] {key}: http={r.get("http")} bytes={len(b)} err={r.get("error","")}', flush=True)
        return b, r

    def tap_sync(self, key, tap_base, query, fields, maxrec=100000, retries=3):
        u = tap_base.rstrip('/') + '?' + urllib.parse.urlencode(
            dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=maxrec, QUERY=query)
        )
        for attempt in range(retries):
            k = key if attempt == 0 else f'{key}_r{attempt}'
            b, r = self.get(k, u, timeout=120)
            if r.get('http') == 200 and not r.get('error'):
                try:
                    return p.csv_rows(b, fields), 'OK'
                except Exception as e:
                    if self.offline:
                        return [], f'SCHEMA_ERROR: {e}'
            if not self.offline and attempt + 1 < retries:
                time.sleep(3 * (attempt + 1))
        return [], f'HTTP_{r.get("http")}_{r.get("error","")}'

    def gaia_async(self, key, query, fields, maxrec=100000, max_polls=36):
        data = urllib.parse.urlencode(dict(PHASE='RUN', REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=maxrec, QUERY=query))
        for attempt in range(3):
            ck = f'{key}_create' if attempt == 0 else f'{key}_create_r{attempt}'
            b, r = self.get(ck, GAIA_TAP + '/async', data=data, timeout=90, accept='text/plain, text/xml, */*')
            job = r.get('final_url', '')
            if r.get('http') == 200 and job.startswith(GAIA_TAP + '/async/'):
                break
            if not self.offline and attempt < 2:
                time.sleep(5 * (attempt + 1))
        else:
            return [], f'ASYNC_CREATE_FAILED_{r.get("http")}'
        for i in range(max_polls):
            b, r = self.get(f'{key}_phase{i:02d}', job.rstrip('/') + '/phase', timeout=60, accept='text/plain, */*')
            phase = b.decode('utf-8', 'replace').strip()
            if phase == 'COMPLETED':
                rb, rr = self.get(f'{key}_result', job.rstrip('/') + '/results/result', timeout=120)
                if rr.get('http') == 200 and not rr.get('error'):
                    try:
                        return p.csv_rows(rb, fields), 'OK'
                    except Exception as e:
                        return [], f'ASYNC_SCHEMA_ERROR: {e}'
                return [], f'ASYNC_RESULT_HTTP_{rr.get("http")}'
            if phase in ('ERROR', 'ABORTED'):
                return [], f'ASYNC_{phase}'
            if not self.offline:
                time.sleep(5)
        return [], 'ASYNC_TIMEOUT'

    def gaia_query(self, key, query, fields, maxrec=100000):
        rows, st = self.tap_sync(key + '_sync', GAIA_TAP + '/sync', query, fields, maxrec=maxrec, retries=2)
        if st == 'OK':
            return rows, 'OK_SYNC'
        rows, st = self.gaia_async(key + '_uws', query, fields, maxrec=maxrec)
        return rows, ('OK_UWS' if st == 'OK' else st)

def load_exclusions():
    g_p25_h = {r['source_id'] for r in csv.DictReader(open('03_validation/phase25/results/historical_ids.csv'))}
    g_p25_e = {r['source_id'] for r in csv.DictReader(open('03_validation/phase25/results/enrolled.csv'))}
    p26_rows = list(csv.DictReader(open('03_validation/phase26/results/virac_parent_selection.csv')))
    g_p26 = {r['gaia_source_id'] for r in p26_rows if r['gaia_source_id'].strip()}
    v_p26 = {r['sourceid'] for r in p26_rows if r['sourceid'].strip()}
    v_p24 = set()
    for path in sorted(pathlib.Path('03_validation/phase24/results').glob('*.csv')):
        with path.open() as f:
            rd = csv.DictReader(f)
            if rd.fieldnames:
                for col in ('virac_sourceid', 'ids_1as', 'ids_2as'):
                    if col in rd.fieldnames:
                        for row in rd:
                            for tok in row[col].split(';'):
                                if tok.strip().isdigit():
                                    v_p24.add(tok.strip())
    g_all = g_p25_h | g_p25_e | g_p26
    v_all = v_p26 | v_p24
    return g_all, v_all, dict(
        gaia_p25_historical=len(g_p25_h),
        gaia_p25_enrolled=len(g_p25_e),
        gaia_p26_provisional=len(g_p26),
        gaia_union=len(g_all),
        virac_p26=len(v_p26),
        virac_p24=len(v_p24),
        virac_union=len(v_all),
    )

def load_p27_obs():
    p27_obs = {}
    for zp in sorted(pathlib.Path('03_validation/phase27/results').glob('raw_part*.zip')):
        with zipfile.ZipFile(zp) as z:
            for n in z.namelist():
                if 'timestamps_' in n and not n.endswith('.json'):
                    data = z.read(n).decode('utf-8', 'ignore')
                    if data.startswith('tile,catid,mjdobs'):
                        for r in csv.DictReader(io.StringIO(data)):
                            if r['tile'] in TILES:
                                p27_obs[(r['tile'], r['catid'])] = float(r['mjdobs'])
    return p27_obs

def run_obs_footprint(raw, out, nom_windows):
    q = "SELECT " + ','.join(OBS_COLS) + " FROM safcat.VVVX_VIRAC_V2_OBS WHERE tile IN ('b310','b295','b296') AND filter='Ks' ORDER BY tile,catid"
    rows, st = raw.tap_sync('virac_obs_tiles', ESO_TAP, q, OBS_COLS, maxrec=50000)
    assert st == 'OK', f'VIRAC obs query failed: {st}'
    p27 = load_p27_obs()
    live = {(r['tile'], r['catid']): float(r['mjdobs']) for r in rows}
    assert set(live.keys()) == set(p27.keys()), f'Mismatch vs P27: live={len(live)} p27={len(p27)}'
    max_dt = max(abs(live[k] - p27[k]) for k in live)
    assert max_dt < 1e-12, f'MJD mismatch vs P27: {max_dt}'
    p.csv_write(out / 'tile_obs_metadata.csv', rows, OBS_COLS)

    paw_rows = []
    tile_summ = {}
    for t, (cra, cdec) in TILES.items():
        rr = [r for r in rows if r['tile'] == t]
        pts = collections.defaultdict(list)
        for r in rr:
            pts[(round(float(r['ra']), 2), round(float(r['de']), 2))].append(r)
        nw = [w for w in nom_windows if w['tile'] == t]
        for k, v in sorted(pts.items(), key=lambda kv: -len(kv[1])):
            mjds = [float(x['mjdobs']) for x in v]
            sees = [c.fl(x['seeing']) for x in v if math.isfinite(c.fl(x['seeing']))]
            nights = {math.floor(m) for m in mjds}
            # Count distinct nights inside representative nominated windows
            w_30 = {math.floor(m) for m in mjds if 57208 <= m <= 57266}   # t0=2040, tE=30
            w_60 = {math.floor(m) for m in mjds if 57158 <= m <= 57276}   # t0=2020, tE=60
            w_120 = {math.floor(m) for m in mjds if 57098 <= m <= 57336}  # t0=2020, tE=120
            paw_rows.append(dict(
                tile=t, ra_round=k[0], dec_round=k[1], n_obs=len(v), distinct_nights=len(nights),
                mjd_min=f'{min(mjds):.5f}', mjd_max=f'{max(mjds):.5f}',
                median_seeing_arcsec=f'{statistics.median(sees):.4f}' if sees else '',
                nights_t0_2040_tE30=len(w_30), nights_t0_2020_tE60=len(w_60), nights_t0_2020_tE120=len(w_120),
                is_primary_pawprint=len(v) >= 100,
            ))
        ras = [float(x['ra']) for x in rr]; des = [float(x['de']) for x in rr]
        ls = [float(x['l']) for x in rr]; bs = [float(x['b']) for x in rr]
        sees = [c.fl(x['seeing']) for x in rr if math.isfinite(c.fl(x['seeing']))]
        tile_summ[t] = dict(
            obs_count=len(rr), p27_reconciled=True, max_mjd_diff=max_dt,
            distinct_nights=len({math.floor(float(x['mjdobs'])) for x in rr}),
            primary_pawprints=sum(1 for kv in pts.values() if len(kv) >= 100),
            cone_center_icrs=[cra, cdec], cone_radius_deg=RADIUS_DEG,
            paw_ra_range=[min(ras), max(ras)], paw_dec_range=[min(des), max(des)],
            paw_l_range=[min(ls), max(ls)], paw_b_range=[min(bs), max(bs)],
            median_seeing_arcsec=round(statistics.median(sees), 4) if sees else None,
            nominated_windows=len(nw),
        )
    p.csv_write(out / 'pawprint_geometry.csv', paw_rows, list(paw_rows[0].keys()))
    return tile_summ

def order_hash(tile, sid):
    return hashlib.sha256(f'{NS}:{tile}:{sid}'.encode()).hexdigest()

def run(out, offline=False):
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    raw = RawP28(out / 'raw', offline=offline)
    nom_windows = list(csv.DictReader(NOM_PATH.open()))
    assert len(nom_windows) == 42

    g_excl, v_excl, excl_counts = load_exclusions()
    p.csv_write(out / 'historical_exclusions_gaia.csv', [{'source_id': s} for s in sorted(g_excl, key=int)], ['source_id'])
    p.csv_write(out / 'historical_exclusions_virac.csv', [{'sourceid': s} for s in sorted(v_excl, key=int)], ['sourceid'])

    obs_summary = run_obs_footprint(raw, out, nom_windows)

    ledger_rows = []
    enrolled_rows = []
    reserve_rows = []
    tile_stats = {}

    for tile, (cra, cdec) in TILES.items():
        print(f'\n=== STAGE A TILE {tile} ({cra}, {cdec}) r={RADIUS_DEG} ===', flush=True)
        w_g = f"g.phot_g_mean_mag BETWEEN 12 AND 18 AND 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{cra},{cdec},{RADIUS_DEG}))"
        qg = f"SELECT TOP 10000 g.source_id,g.ra,g.dec,g.ref_epoch,g.pmra,g.pmdec,g.phot_g_mean_mag,f.has_epoch_astrometry,f.has_epoch_photometry FROM gaiadr4.gaia_source AS g LEFT OUTER JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE {w_g} ORDER BY g.source_id"
        cq = f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source AS g WHERE {w_g}"
        g_rows, gs = raw.gaia_query(f'{tile}_gaia_parent', qg, GAIA_PARENT_COLS, maxrec=10000)
        g_cnt, gcs = raw.gaia_query(f'{tile}_gaia_count', cq, ['n'], maxrec=100)
        assert gs.startswith('OK') and gcs.startswith('OK'), f'{tile} Gaia parent/count failed: {gs}, {gcs}'
        gn_expected = parse_count(g_cnt[0]['n'])
        assert len(g_rows) == gn_expected and len(g_rows) < 10000, f'{tile} Gaia count mismatch: {len(g_rows)} vs {gn_expected}'
        assert len({r['source_id'] for r in g_rows}) == len(g_rows)

        # Fetch all VIRAC2 sources in padded cone (duplicate=0, ks>=100, pm<=50)
        # ALSO fetch ALL VIRAC2 sources (no duplicate/ks/pm filter) in padded cone ONLY? Wait: check count of ALL VIRAC2 vs filtered!
        # Let's fetch filtered first for matching, AND for ambiguity check query per-candidate or full unfiltered neighborhood!
        w_v = f"duplicate=0 AND phot_ks_n_epochs>=100 AND pmra IS NOT NULL AND pmde IS NOT NULL AND pmra*pmra+pmde*pmde<=2500 AND 1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',{cra},{cdec},{VIRAC_PAD_DEG:.8f}))"
        qv = f"SELECT TOP 100000 {','.join(VIRAC_SRC_COLS)} FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE {w_v} ORDER BY sourceid"
        cv = f"SELECT COUNT(*) AS n FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE {w_v}"
        v_rows, vs = raw.tap_sync(f'{tile}_virac_parent', ESO_TAP, qv, VIRAC_SRC_COLS, maxrec=100000)
        v_cnt, vcs = raw.tap_sync(f'{tile}_virac_count', ESO_TAP, cv, ['n'], maxrec=100)
        assert vs == 'OK' and vcs == 'OK', f'{tile} VIRAC parent/count failed: {vs}, {vcs}'
        vn_expected = parse_count(v_cnt[0]['n'])
        assert len(v_rows) == vn_expected and len(v_rows) < 100000, f'{tile} VIRAC count mismatch: {len(v_rows)} vs {vn_expected}'

        # Build spatial grid index for fast 2.5 arcsec VIRAC2 lookup (cos dec scaled)
        cosd = math.cos(math.radians(cdec))
        cell = 5.0 / 3600.0
        vgrid = collections.defaultdict(list)
        for v in v_rows:
            ix = int(math.floor((float(v['ra']) - cra) * cosd / cell))
            iy = int(math.floor((float(v['de']) - cdec) / cell))
            vgrid[(ix, iy)].append(v)

        # Evaluate every Gaia parent star deterministically in SHA256 order
        for g in g_rows:
            g['_hash'] = order_hash(tile, g['source_id'])
        g_sorted = sorted(g_rows, key=lambda r: r['_hash'])

        counts_reason = collections.Counter()
        provisionals = []
        used_vids = set()

        for rank, g in enumerate(g_sorted, 1):
            sid = g['source_id']
            ha_raw = g['has_epoch_astrometry'].strip()
            hp_raw = g['has_epoch_photometry'].strip()
            ha = None if ha_raw == '' else p.boolean(ha_raw)
            hp = None if hp_raw == '' else p.boolean(hp_raw)
            pmra, pmdec = c.fl(g['pmra']), c.fl(g['pmdec'])
            pm_ok = c.valid(pmra, pmdec) and math.hypot(pmra, pmdec) <= 50.0
            reason = ''
            vid = ''
            sep_as = ''
            v_ks_ep = ''
            v_ref = ''
            v_ra = ''; v_de = ''; v_pmra = ''; v_pmde = ''
            if sid in g_excl:
                reason = 'EXCLUDED_HISTORICAL_GAIA'
            elif ha is None or hp is None:
                reason = 'EXCLUDED_UNKNOWN_EPOCH_FLAGS'
            elif not (ha and hp):
                reason = 'EXCLUDED_EPOCH_FLAGS_FALSE'
            elif not pm_ok:
                reason = 'EXCLUDED_GAIA_PM_MISSING_OR_GT50'
            else:
                # Propagate Gaia position to VIRAC ref_epoch=2014.0 (all VIRAC2 uses 2014.0; also check exact v['ref_epoch'])
                xy_g = prop(g['ra'], g['dec'], g['pmra'], g['pmdec'], g['ref_epoch'], 2014.0)
                if xy_g is None:
                    reason = 'EXCLUDED_GAIA_PROP_FAILED'
                else:
                    ix0 = int(math.floor((xy_g[0] - cra) * cosd / cell))
                    iy0 = int(math.floor((xy_g[1] - cdec) / cell))
                    near = []
                    for dx in (-1, 0, 1):
                        for dy in (-1, 0, 1):
                            for v in vgrid.get((ix0 + dx, iy0 + dy), ()):
                                xy_exact = prop(g['ra'], g['dec'], g['pmra'], g['pmdec'], g['ref_epoch'], v['ref_epoch'])
                                if xy_exact is None:
                                    continue
                                d_as = dist(xy_exact, (float(v['ra']), float(v['de'])))
                                if d_as <= 2.0:
                                    near.append((d_as, v))
                    near.sort(key=lambda x: (x[0], int(x[1]['sourceid'])))
                    if not near:
                        reason = 'EXCLUDED_NO_VIRAC_FILTERED_MATCH_2AS'
                    elif len(near) > 1 or near[0][0] > 1.0:
                        reason = 'EXCLUDED_VIRAC_AMBIGUOUS_OR_GT1AS'
                    else:
                        d_as, v = near[0]
                        if v['sourceid'] in v_excl:
                            reason = 'EXCLUDED_HISTORICAL_VIRAC'
                        elif v['sourceid'] in used_vids:
                            reason = 'EXCLUDED_DUPLICATE_VIRAC_MAPPING'
                        else:
                            used_vids.add(v['sourceid'])
                            reason = 'PROVISIONAL_PASS'
                            vid = v['sourceid']
                            sep_as = f'{d_as:.5f}'
                            v_ks_ep = v['phot_ks_n_epochs']
                            v_ref = v['ref_epoch']
                            v_ra = v['ra']; v_de = v['de']; v_pmra = v['pmra']; v_pmde = v['pmde']
            rec = dict(
                tile=tile, sha256_order_rank=rank, sha256_key=g['_hash'],
                gaia_source_id=sid, gaia_ra=g['ra'], gaia_dec=g['dec'], gaia_ref_epoch=g['ref_epoch'],
                gaia_pmra=g['pmra'], gaia_pmdec=g['pmdec'], gaia_g_mag=g['phot_g_mean_mag'],
                has_epoch_astrometry=ha_raw if ha_raw else 'UNKNOWN',
                has_epoch_photometry=hp_raw if hp_raw else 'UNKNOWN',
                virac_sourceid=vid, virac_ra=v_ra, virac_de=v_de, virac_ref_epoch=v_ref,
                virac_pmra=v_pmra, virac_pmde=v_pmde, virac_ks_n_epochs=v_ks_ep,
                sep_arcsec=sep_as, stage_a_precheck=reason, reverse_neighbor_status='NOT_TESTED',
                role='NOT_SELECTED',
            )
            if reason == 'PROVISIONAL_PASS':
                provisionals.append((rec, g, v))
            else:
                counts_reason[reason] += 1
            ledger_rows.append(rec)

        # Reverse ALL-G Gaia neighbor check (no G cut!) AND unfiltered ALL-VIRAC neighbor check (including duplicates/low-epoch)
        # Walk provisionals in deterministic SHA256 order until ENROLL_PER_TILE enrolled!
        enrolled_tile = 0
        # Pre-check batches of up to 35 provisionals at a time to stay polite on TAP endpoints
        idx = 0
        batch_no = 0
        while enrolled_tile < ENROLL_PER_TILE and idx < len(provisionals):
            need = ENROLL_PER_TILE - enrolled_tile
            # Take a slightly larger batch to absorb any reverse-neighbor rejections without extra round trips
            take = min(max(need + 15, 25), len(provisionals) - idx, 40)
            batch = provisionals[idx:idx + take]
            idx += take
            batch_no += 1

            # 1) Batched ALL-G Gaia neighbor query (2.0 arcsec around each VIRAC position propagated to Gaia ref_epoch)
            clauses_g = []
            expected_g = {}
            for rec, g, v in batch:
                xy = prop(v['ra'], v['de'], v['pmra'], v['pmde'], v['ref_epoch'], g['ref_epoch'])
                expected_g[rec['gaia_source_id']] = xy
                if xy is not None:
                    clauses_g.append(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{xy[0]:.10f},{xy[1]:.10f},{2.0/3600:.12f}))")
            qg_nb = f"SELECT TOP 2000 {','.join(GAIA_NB_COLS)} FROM gaiadr4.gaia_source WHERE " + ' OR '.join(clauses_g) + ' ORDER BY source_id'
            gnb_rows, gnb_st = raw.gaia_query(f'{tile}_gaia_allG_nb_b{batch_no:02d}', qg_nb, GAIA_NB_COLS, maxrec=2000)

            # 2) Batched ALL-VIRAC neighbor query (unfiltered, 2.0 arcsec around each Gaia position propagated to VIRAC ref_epoch)
            clauses_v = []
            expected_v = {}
            for rec, g, v in batch:
                xy = prop(g['ra'], g['dec'], g['pmra'], g['pmdec'], g['ref_epoch'], v['ref_epoch'])
                expected_v[rec['gaia_source_id']] = xy
                if xy is not None:
                    clauses_v.append(f"1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',{xy[0]:.10f},{xy[1]:.10f},{2.0/3600:.12f}))")
            qv_nb = f"SELECT TOP 2000 sourceid,ra,de,duplicate,phot_ks_n_epochs FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE " + ' OR '.join(clauses_v) + ' ORDER BY sourceid'
            vnb_rows, vnb_st = raw.tap_sync(f'{tile}_virac_all_nb_b{batch_no:02d}', ESO_TAP, qv_nb, ['sourceid', 'ra', 'de', 'duplicate', 'phot_ks_n_epochs'], maxrec=2000)

            for rec, g, v in batch:
                if enrolled_tile >= ENROLL_PER_TILE:
                    rec['reverse_neighbor_status'] = 'UNTOUCHED_RESERVE'
                    rec['role'] = 'UNTOUCHED_METADATA_RESERVE'
                    reserve_rows.append(rec)
                    counts_reason['UNTOUCHED_METADATA_RESERVE'] += 1
                    continue
                sid = rec['gaia_source_id']; vid = rec['virac_sourceid']
                if not gnb_st.startswith('OK') or len(gnb_rows) >= 2000:
                    rec['reverse_neighbor_status'] = f'GAIA_NB_ACCESS_UNCERTAIN:{gnb_st}'
                    rec['role'] = 'EXCLUDED_ACCESS_UNCERTAIN'
                    counts_reason['EXCLUDED_GAIA_NB_ACCESS_UNCERTAIN'] += 1
                    continue
                if vnb_st != 'OK' or len(vnb_rows) >= 2000:
                    rec['reverse_neighbor_status'] = f'VIRAC_NB_ACCESS_UNCERTAIN:{vnb_st}'
                    rec['role'] = 'EXCLUDED_ACCESS_UNCERTAIN'
                    counts_reason['EXCLUDED_VIRAC_NB_ACCESS_UNCERTAIN'] += 1
                    continue
                xy_g = expected_g[sid]; xy_v = expected_v[sid]
                if xy_g is None or xy_v is None:
                    rec['reverse_neighbor_status'] = 'MOTION_PROP_FAILED'
                    rec['role'] = 'EXCLUDED_AMBIGUOUS'
                    counts_reason['EXCLUDED_MOTION_PROP_FAILED'] += 1
                    continue
                near_g = [x for x in gnb_rows if dist((float(x['ra']), float(x['dec'])), xy_g) <= 2.0]
                near_v = [x for x in vnb_rows if dist((float(x['ra']), float(x['de'])), xy_v) <= 2.0]
                if len(near_g) != 1 or near_g[0]['source_id'] != sid or dist((float(near_g[0]['ra']), float(near_g[0]['dec'])), xy_g) > 1.0:
                    rec['reverse_neighbor_status'] = f'GAIA_ALLG_NEIGHBOR_FAIL(n={len(near_g)})'
                    rec['role'] = 'EXCLUDED_GAIA_NEIGHBOR'
                    counts_reason['EXCLUDED_GAIA_ALLG_NEIGHBOR'] += 1
                elif len(near_v) != 1 or near_v[0]['sourceid'] != vid or dist((float(near_v[0]['ra']), float(near_v[0]['de'])), xy_v) > 1.0:
                    rec['reverse_neighbor_status'] = f'VIRAC_ALL_NEIGHBOR_FAIL(n={len(near_v)})'
                    rec['role'] = 'EXCLUDED_VIRAC_NEIGHBOR'
                    counts_reason['EXCLUDED_VIRAC_ALL_NEIGHBOR'] += 1
                else:
                    rec['reverse_neighbor_status'] = 'UNIQUE_1TO1_ALLG_ALLVIRAC'
                    rec['role'] = 'ENROLLED_WITNESS'
                    enrolled_rows.append(rec)
                    enrolled_tile += 1
                    counts_reason['ENROLLED_WITNESS'] += 1

        # Remaining provisionals go to untouched reserve
        for rec, g, v in provisionals[idx:]:
            rec['reverse_neighbor_status'] = 'UNTOUCHED_RESERVE'
            rec['role'] = 'UNTOUCHED_METADATA_RESERVE'
            reserve_rows.append(rec)
            counts_reason['UNTOUCHED_METADATA_RESERVE'] += 1

        tile_stats[tile] = dict(
            gaia_parent_count=gn_expected,
            virac_filtered_parent_count=vn_expected,
            provisional_1to1_filtered=len(provisionals),
            enrolled_witnesses=enrolled_tile,
            reason_counts=dict(sorted(counts_reason.items())),
        )
        print(json.dumps({tile: tile_stats[tile]}, indent=2), flush=True)

    lcols = list(ledger_rows[0].keys())
    p.csv_write(out / 'selection_ledger.csv', ledger_rows, lcols)
    p.csv_write(out / 'cohort_lock.csv', enrolled_rows, lcols)
    p.csv_write(out / 'reserve_metadata.csv', reserve_rows, lcols)

    summary = dict(
        data_domain='REAL_SKY_METADATA_ONLY_NO_LC_NO_GAIA_EPOCHS',
        namespace=NS,
        cone_radius_deg=RADIUS_DEG,
        enroll_target_per_tile=ENROLL_PER_TILE,
        total_enrolled=len(enrolled_rows),
        total_reserve=len(reserve_rows),
        total_gaia_parent=len(ledger_rows),
        historical_exclusions=excl_counts,
        obs_footprint_reconciliation=obs_summary,
        tile_selection_stats=tile_stats,
    )
    (out / 'stage_a_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

    # Write ENROLLMENT_LOCK.sha256 covering lock outputs
    lock_files = ['cohort_lock.csv', 'selection_ledger.csv', 'reserve_metadata.csv', 'tile_obs_metadata.csv', 'pawprint_geometry.csv', 'historical_exclusions_gaia.csv', 'historical_exclusions_virac.csv', 'stage_a_summary.json']
    lines = [f'{p.hashb((out / fn).read_bytes())}  {fn}\n' for fn in lock_files]
    (out / 'ENROLLMENT_LOCK.sha256').write_text(''.join(lines))
    print('\n=== STAGE A COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase28/results'))
    ap.add_argument('--offline', action='store_true')
    args = ap.parse_args()
    run(args.out, args.offline)
