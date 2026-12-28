"""Phase 18 OGLE-IV + Gaia DR4 target selection, crossmatching, and raw acquisition.

Stages:
  1. `build-targets`: builds the pre-registered OGLE-IV target table from official
     public metadata (GD table_B1 + table_B2, EWS 2014-2019 lenses.par with
     Tmax in DR4 window [2456898.5, 2458868.5], tau >= 5.0 d, I_bl <= 18.0, plus
     SHA-256-selected OCVS/gd/ecl (60) and OCVS/gd/lpv (60) real non-lensing
     variable controls with 18 <= l <= 342 deg). Stores raw metadata receipts.
  2. `crossmatch`: runs indexed chunked async ESA UWS TAP queries against
     `gaiadr4.gaia_source` + `gaiadr4.all_source_flags` (NOT restricted to
     `vari_microlensing`, avoiding Paczynski-classifier selection bias), records
     `in_gaia_vari_microlensing` as metadata only, propagates Gaia positions from
     J2017.5 to J2000.0 using proper motion, applies the <= 1.0 arcsec match &
     ambiguity/duplicate rules, checks separation from all prior Phase 1-17 cones,
     and assigns strict sky-disjoint `VAL_SKY` vs `DISCOVERY` cohorts.
  3. `fetch`: downloads raw OGLE-IV I-band light curves and ESA Gaia DR4 DataLink
     epoch photometry + astrometry CSVs with SHA-256 receipts, then ingests both
     into derived tables.

Zero light-curve fitting or Ellis/point scoring happens in this module.
"""
import argparse
import concurrent.futures as cf
import csv
import gzip
import hashlib
import http.cookiejar
import io
import json
import re
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import uuid
from pathlib import Path
import numpy as np
import pandas as pd

import dev_prepare as P
import phase12_galactic_sim as G12
import phase18_ephem as E

ROOT = Path(__file__).resolve().parents[1]
TAP_ASYNC = 'https://gea.esac.esa.int/tap-server/tap/async'
DATALINK = 'https://gea.esac.esa.int/data-server/data?'
DR4_T_MIN_HJD = 2456898.5
DR4_T_MAX_HJD = 2458868.5
EWS_I_BL_MAX = 18.0
EWS_TAU_MIN = 5.0
MATCH_RADIUS_ARCSEC = 1.0
SEARCH_CONE_ARCSEC = 2.0
AMBIG_DMAG = 2.0
OCVS_NAMESPACE = 'phase18-ocvs-controls-20261228-v1'
OCVS_N_ECL = 60
OCVS_N_LPV = 60
VAL_GLON_LO = 18.0
VAL_GLON_HI = 342.0


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def save_json(path, obj):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj, indent=2) + '\n')
    tmp.replace(path)


def collect_prior_cones():
    cones = []
    for p in sorted((ROOT / '02_code').glob('phase*_*.py')):
        txt = p.read_text(errors='ignore')
        for m in re.finditer(r"\('([FQR]\d+)'\s*,\s*([-+]?\d+\.?\d*)\s*,\s*([-+]?\d+\.?\d*)\)", txt):
            cones.append((m.group(1), float(m.group(2)), float(m.group(3))))
    return sorted(set(cones))


def min_sep_prior_cones_deg(ra, dec, cones):
    if not cones:
        return np.full(len(ra), np.nan)
    ra_c = np.array([c[1] for c in cones])
    dec_c = np.array([c[2] for c in cones])
    out = np.empty(len(ra), dtype=float)
    for i, (r, d) in enumerate(zip(ra, dec)):
        out[i] = float(np.min(E.ang_sep_arcsec(r, d, ra_c, dec_c)) / 3600.0)
    return out


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kw):
        return None


def run_tap_async(query, timeout=180, retries=2):
    """Execute one ESA Gaia DR4 async UWS TAP query returning (status, raw_bytes, meta)."""
    last_err = ''
    for attempt in range(retries + 1):
        o = urllib.request.build_opener(
            NoRedirect(),
            urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()),
        )
        t0 = time.time()
        try:
            data = urllib.parse.urlencode({
                'PHASE': 'RUN', 'LANG': 'ADQL', 'REQUEST': 'doQuery',
                'FORMAT': 'csv', 'QUERY': query,
            }).encode()
            try:
                resp = o.open(urllib.request.Request(TAP_ASYNC, data=data, headers={'User-Agent': 'ellis-wormhole-phase18/1.0'}), timeout=40)
            except urllib.error.HTTPError as e:
                resp = e
            with resp:
                if resp.code not in (302, 303):
                    last_err = f'HTTP {resp.code}'
                    time.sleep(3 * (attempt + 1))
                    continue
                job_url = urllib.parse.urljoin(TAP_ASYNC + '/', resp.headers['Location'])
            while time.time() - t0 < timeout:
                with o.open(job_url + '/phase', timeout=25) as z:
                    ph = z.read().decode().strip()
                if ph == 'COMPLETED':
                    with o.open(job_url + '/results/result', timeout=60) as z:
                        raw = z.read()
                    if raw.startswith(b'\x1f\x8b'):
                        raw = gzip.decompress(raw)
                    return 'ok', raw, dict(status='ok', job_url=job_url, elapsed_s=round(time.time() - t0, 2), attempt=attempt + 1, sha256=sha_bytes(raw), bytes=len(raw))
                if ph in ('ERROR', 'ABORTED'):
                    try:
                        with o.open(job_url + '/error', timeout=15) as z:
                            last_err = z.read().decode(errors='ignore')[:400]
                    except Exception:
                        last_err = ph
                    break
                time.sleep(2.5)
            else:
                last_err = 'timeout'
        except Exception as exc:
            last_err = repr(exc)
        time.sleep(3 * (attempt + 1))
    return 'failed', b'', dict(status='failed', error=last_err)


def parse_ocvs_ident(path, cat_name, url_prefix):
    rows = []
    for ln in Path(path).read_text(errors='ignore').splitlines():
        p = ln.split()
        if len(p) < 4:
            continue
        try:
            name = p[0]
            sub = p[1]
            ra = E.sexa_to_deg_ra(p[2])
            dec = E.sexa_to_deg_dec(p[3])
            l, b = G12.gal_lb(ra, dec)
            if not (VAL_GLON_LO <= l <= VAL_GLON_HI):
                continue
            h = hashlib.sha256(f'{OCVS_NAMESPACE}:{cat_name}:{name}'.encode()).hexdigest()
            rows.append(dict(
                catalogue=cat_name,
                event=name,
                slug=name,
                year=0,
                subfield=p[4] if len(p) >= 5 and p[4].startswith('GD') else cat_name,
                field=cat_name,
                star_no=sub,
                ra=ra,
                dec=dec,
                glon=l,
                glat=b,
                t0_hjd=np.nan,
                tau=np.nan,
                umin=np.nan,
                amax=np.nan,
                dmag=np.nan,
                fbl=np.nan,
                i_bl=np.nan,
                i0=np.nan,
                note=sub,
                phot_url=f'{url_prefix}{name}.dat',
                _sort_hash=h,
            ))
        except Exception:
            continue
    return pd.DataFrame(rows)


def stage_build_targets(work_dir, probe_dir):
    W = Path(work_dir).resolve()
    PDIR = Path(probe_dir).resolve()
    D = W / '01_data/phase18'
    M = D / 'metadata'
    M.mkdir(parents=True, exist_ok=True)
    A = W / '03_validation/phase18/acquisition'
    A.mkdir(parents=True, exist_ok=True)

    # Copy raw metadata files into work_dir with SHA-256 receipts
    meta_files = [
        'ews_2014_lenses.par', 'ews_2015_lenses.par', 'ews_2016_lenses.par',
        'ews_2017_lenses.par', 'ews_2018_lenses.par', 'ews_2019_lenses.par',
        'gd_table_B1.txt', 'gd_table_B2.txt', 'errcorr-OIV-BLG-I.dat',
        'gd_data.tar.gz', 'gd_data_c.tar.gz', 'gaia_vari_microlensing_meta.csv',
    ]
    receipts = []
    for fn in meta_files:
        src = PDIR / fn
        dst = M / fn
        if src.exists() and not dst.exists():
            dst.write_bytes(src.read_bytes())
        if dst.exists():
            receipts.append(dict(file=str(dst.relative_to(W)), bytes=dst.stat().st_size, sha256=sha_file(dst)))
    save_json(A / 'metadata_receipts.json', receipts)

    # 1. OGLE-IV GD B1 + B2 (complete, no I_bl cut)
    gd1 = E.parse_gd_table_b1(M / 'gd_table_B1.txt')
    gd2 = E.parse_gd_table_b2(M / 'gd_table_B2.txt')
    gd = pd.concat([gd1, gd2], ignore_index=True)

    # 2. OGLE-IV EWS 2014-2019 (cleanly flux-limited, in Gaia DR4 window, tau >= 5 d)
    ews_all = pd.concat([E.parse_ews_lenses(M / f'ews_{y}_lenses.par', y) for y in range(2014, 2020)], ignore_index=True)
    lb = np.array([G12.gal_lb(r, d) for r, d in zip(ews_all.ra, ews_all.dec)])
    ews_all['glon'] = lb[:, 0]
    ews_all['glat'] = lb[:, 1]
    ews_sel = ews_all[
        (ews_all.t0_hjd >= DR4_T_MIN_HJD)
        & (ews_all.t0_hjd <= DR4_T_MAX_HJD)
        & (ews_all.tau >= EWS_TAU_MIN)
        & (ews_all.i_bl <= EWS_I_BL_MAX)
    ].copy()

    # 3. Deterministic SHA-256-selected OCVS/gd non-lensing variable controls
    ecl = parse_ocvs_ident(
        PDIR / 'ocvs_gd_ecl_ident.dat', 'OCVS_GD_ECL',
        'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/phot_ogle4/I/',
    ).sort_values('_sort_hash').head(OCVS_N_ECL).drop(columns=['_sort_hash'])
    lpv = parse_ocvs_ident(
        PDIR / 'ocvs_gd_lpv_ident.dat', 'OCVS_GD_LPV',
        'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/gd/lpv/phot_ogle4/I/',
    ).sort_values('_sort_hash').head(OCVS_N_LPV).drop(columns=['_sort_hash'])

    targets = pd.concat([gd, ews_sel, ecl, lpv], ignore_index=True)
    cones = collect_prior_cones()
    targets['min_sep_prior_cone_deg'] = min_sep_prior_cones_deg(targets.ra.to_numpy(), targets.dec.to_numpy(), cones)
    targets['target_idx'] = np.arange(len(targets), dtype=int)
    targets.to_csv(D / 'ogle_targets.csv', index=False)

    summary = dict(
        ews_raw_2014_2019=int(len(ews_all)),
        ews_selected=int(len(ews_sel)),
        gd_b1=int(len(gd1)),
        gd_b2=int(len(gd2)),
        ocvs_gd_ecl=int(len(ecl)),
        ocvs_gd_lpv=int(len(lpv)),
        total_targets=int(len(targets)),
        prior_cones_checked=int(len(cones)),
        targets_sha256=sha_file(D / 'ogle_targets.csv'),
    )
    save_json(A / 'targets_summary.json', summary)
    print('BUILD TARGETS:', json.dumps(summary), flush=True)


def stage_crossmatch(work_dir, chunk_size=30, workers=3):
    W = Path(work_dir).resolve()
    D = W / '01_data/phase18'
    A = W / '03_validation/phase18/acquisition'
    XDIR = A / 'tap_chunks'
    XDIR.mkdir(parents=True, exist_ok=True)

    targets = pd.read_csv(D / 'ogle_targets.csv', dtype={'event': str, 'star_no': str, 'subfield': str})
    chunks = [(i, targets.iloc[i:i + chunk_size]) for i in range(0, len(targets), chunk_size)]

    def fetch_chunk(item):
        i, sub = item
        tag = f'chunk_{i:05d}_{len(sub):02d}'
        cpath = XDIR / f'{tag}.csv'
        jpath = XDIR / f'{tag}.json'
        if cpath.exists() and jpath.exists():
            meta = json.loads(jpath.read_text())
            if meta.get('status') == 'ok':
                return meta
        cond = ' OR '.join(
            f"1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',{r:.6f},{d:.6f},{SEARCH_CONE_ARCSEC}/3600.0))"
            for r, d in zip(sub.ra, sub.dec)
        )
        q = (
            'SELECT gs.source_id, gs.ra, gs.dec, gs.pmra, gs.pmdec, gs.parallax, gs.parallax_error, '
            'gs.ruwe, gs.ipd_gof_harmonic_amplitude, gs.ipd_frac_multi_peak, gs.blended, '
            'gs.unreliable_astrometry, gs.unreliable_g_photometry, sf.non_single_star, '
            'gs.astrometric_excess_noise, gs.astrometric_matched_transits, '
            'gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, '
            'gs.bp_rp, gs.phot_variable_flag, gs.phot_variable_best_class, '
            'sf.has_epoch_photometry, sf.has_epoch_astrometry '
            'FROM gaiadr4.gaia_source AS gs '
            'JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id '
            f'WHERE ({cond})'
        )
        st, raw, meta = run_tap_async(q, timeout=180, retries=2)
        meta.update(tag=tag, start_idx=int(i), n_targets=int(len(sub)))
        if st == 'ok':
            cpath.write_bytes(raw)
            meta['csv_file'] = str(cpath.relative_to(W))
            meta['rows'] = int(max(0, len(raw.decode('utf-8-sig', errors='ignore').splitlines()) - 1))
        save_json(jpath, meta)
        print('TAP', tag, meta['status'], meta.get('rows', 0), f"{meta.get('elapsed_s', 0)}s", flush=True)
        return meta

    with cf.ThreadPoolExecutor(max_workers=workers) as ex:
        metas = list(ex.map(fetch_chunk, chunks))
    save_json(A / 'crossmatch_tap_manifest.json', metas)
    failed = [m for m in metas if m.get('status') != 'ok']
    if failed:
        print(f'WARNING: {len(failed)}/{len(chunks)} TAP chunks failed; re-run crossmatch to retry.', flush=True)

    # Combine all Gaia DR4 candidates from completed chunks
    g_frames = []
    for m in metas:
        if m.get('status') == 'ok':
            df = pd.read_csv(W / m['csv_file'], dtype={'source_id': str})
            if len(df):
                g_frames.append(df)
    gaia_all = pd.concat(g_frames, ignore_index=True).drop_duplicates(subset=['source_id']).reset_index(drop=True)
    gaia_all.to_csv(D / 'gaia_cone_candidates.csv', index=False)

    # Load vari_microlensing ID set (metadata diagnostic ONLY, never selection)
    vm_ids = set(pd.read_csv(D / 'metadata/gaia_vari_microlensing_meta.csv', dtype={'source_id': str}).source_id)

    # Perform local exact PM-propagated matching (J2017.5 -> J2000.0)
    ra_g2000, dec_g2000 = E.propagate_gaia_to_epoch(
        gaia_all.ra.to_numpy(), gaia_all.dec.to_numpy(),
        gaia_all.pmra.to_numpy(), gaia_all.pmdec.to_numpy(),
        target_yr=2000.0, ref_yr=2017.5,
    )
    gaia_all['ra_j2000'] = ra_g2000
    gaia_all['dec_j2000'] = dec_g2000
    gaia_all['in_gaia_vari_microlensing'] = gaia_all.source_id.isin(vm_ids)

    from scipy.spatial import cKDTree
    def unit(ra, dec):
        r, d = np.deg2rad(ra), np.deg2rad(dec)
        return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])

    tree_2000 = cKDTree(unit(ra_g2000, dec_g2000))
    tree_2017 = cKDTree(unit(gaia_all.ra.to_numpy(), gaia_all.dec.to_numpy()))

    rows = []
    search_rad = 2.0 * np.sin(np.deg2rad(SEARCH_CONE_ARCSEC / 3600.0) / 2.0)
    for rec in targets.to_dict('records'):
        u = unit(np.array([rec['ra']]), np.array([rec['dec']]))[0]
        idx = sorted(set(tree_2000.query_ball_point(u, search_rad)) | set(tree_2017.query_ball_point(u, search_rad)))
        if not idx:
            rows.append({**rec, 'match_status': 'no_gaia_within_2arcsec'})
            continue
        sub = gaia_all.iloc[idx].copy()
        sub['sep_j2000'] = E.ang_sep_arcsec(rec['ra'], rec['dec'], sub.ra_j2000.to_numpy(), sub.dec_j2000.to_numpy())
        sub['sep_j2017'] = E.ang_sep_arcsec(rec['ra'], rec['dec'], sub.ra.to_numpy(), sub.dec.to_numpy())
        has_pm = np.isfinite(sub.pmra.to_numpy()) & np.isfinite(sub.pmdec.to_numpy())
        sub['sep_match'] = np.where(has_pm, sub.sep_j2000, np.minimum(sub.sep_j2000, sub.sep_j2017))
        in1 = sub[sub.sep_match <= MATCH_RADIUS_ARCSEC].sort_values('sep_match')
        if in1.empty:
            best = sub.sort_values('sep_match').iloc[0]
            rows.append({
                **rec, 'match_status': 'outside_1arcsec',
                'nearest_source_id': best.source_id, 'sep_match_arcsec': float(best.sep_match),
                'n_neighbors_2arcsec': int(len(sub)),
            })
            continue
        p = in1.iloc[0]
        g1 = float(p.phot_g_mean_mag) if np.isfinite(p.phot_g_mean_mag) else 99.0
        # Ambiguity: another Gaia source within 1.0" with G_2 <= G_1 + 2.0 mag
        comp1 = in1.iloc[1:]
        bright_comp = comp1[comp1.phot_g_mean_mag.fillna(99.0) <= g1 + AMBIG_DMAG]
        ambiguous = len(bright_comp) > 0
        other2 = sub[sub.source_id != p.source_id]
        br_dmag2 = float(other2.phot_g_mean_mag.min() - g1) if len(other2) and other2.phot_g_mean_mag.notna().any() else np.nan
        both_ep = str(p.has_epoch_photometry).lower() == 'true' and str(p.has_epoch_astrometry).lower() == 'true'
        mt = float(p.astrometric_matched_transits) if np.isfinite(p.astrometric_matched_transits) else 0.0
        status = 'ambiguous_blend_1arcsec' if ambiguous else ('matched_both_mt25' if (both_ep and mt >= 25) else ('matched_missing_epochs' if not both_ep else 'matched_lt25_transits'))
        rows.append({
            **rec,
            'match_status': status,
            'source_id': p.source_id,
            'gaia_ra': float(p.ra),
            'gaia_dec': float(p.dec),
            'gaia_pmra': float(p.pmra) if np.isfinite(p.pmra) else np.nan,
            'gaia_pmdec': float(p.pmdec) if np.isfinite(p.pmdec) else np.nan,
            'gaia_parallax': float(p.parallax) if np.isfinite(p.parallax) else np.nan,
            'gaia_parallax_error': float(p.parallax_error) if np.isfinite(p.parallax_error) else np.nan,
            'gaia_ruwe': float(p.ruwe) if np.isfinite(p.ruwe) else np.nan,
            'gaia_ipd_gof_harm_amp': float(p.ipd_gof_harmonic_amplitude) if np.isfinite(p.ipd_gof_harmonic_amplitude) else np.nan,
            'gaia_ipd_frac_multi_peak': float(p.ipd_frac_multi_peak) if np.isfinite(p.ipd_frac_multi_peak) else np.nan,
            'gaia_blended': bool(pd.notna(p.blended) and str(p.blended).strip().lower() not in ('0', '0.0', 'false', '')),
            'gaia_unreliable_ast': str(p.unreliable_astrometry).lower() == 'true' if pd.notna(p.unreliable_astrometry) else False,
            'gaia_unreliable_g': str(p.unreliable_g_photometry).lower() == 'true' if pd.notna(p.unreliable_g_photometry) else False,
            'gaia_nss': float(p.non_single_star) if np.isfinite(p.non_single_star) else np.nan,
            'gaia_excess_noise': float(p.astrometric_excess_noise) if np.isfinite(p.astrometric_excess_noise) else np.nan,
            'gaia_matched_transits': mt,
            'gaia_g_mag': float(p.phot_g_mean_mag) if np.isfinite(p.phot_g_mean_mag) else np.nan,
            'gaia_bp_mag': float(p.phot_bp_mean_mag) if np.isfinite(p.phot_bp_mean_mag) else np.nan,
            'gaia_rp_mag': float(p.phot_rp_mean_mag) if np.isfinite(p.phot_rp_mean_mag) else np.nan,
            'gaia_bp_rp': float(p.bp_rp) if np.isfinite(p.bp_rp) else np.nan,
            'gaia_var_flag': '' if pd.isna(p.phot_variable_flag) else str(p.phot_variable_flag),
            'gaia_var_class': '' if pd.isna(p.phot_variable_best_class) else str(p.phot_variable_best_class),
            'has_epoch_photometry': str(p.has_epoch_photometry).lower() == 'true',
            'has_epoch_astrometry': str(p.has_epoch_astrometry).lower() == 'true',
            'in_gaia_vari_microlensing': bool(p.in_gaia_vari_microlensing),
            'sep_match_arcsec': float(p.sep_match),
            'sep_j2000_arcsec': float(p.sep_j2000),
            'sep_j2017_arcsec': float(p.sep_j2017),
            'n_in_1arcsec': int(len(in1)),
            'n_bright_comp_1arcsec': int(len(bright_comp)),
            'n_neighbors_2arcsec': int(len(other2)),
            'brightest_neighbor_dmag_2arcsec': br_dmag2,
        })

    xm = pd.DataFrame(rows)
    # Assign strict sky-disjoint cohorts
    in_val_sky = (xm.glon >= VAL_GLON_LO) & (xm.glon <= VAL_GLON_HI)
    def assign_cohort(r):
        if r['catalogue'] == 'OCVS_GD_ECL':
            return 'VAL_SKY_OCVS_ECL'
        if r['catalogue'] == 'OCVS_GD_LPV':
            return 'VAL_SKY_OCVS_LPV'
        if r['catalogue'].startswith('OGLE_GD') and (VAL_GLON_LO <= r['glon'] <= VAL_GLON_HI):
            return 'VAL_SKY_GD'
        if r['catalogue'] == 'OGLE_EWS':
            return 'DISCOVERY_EWS'
        return 'DISCOVERY_GD_BLG'
    xm['cohort'] = [assign_cohort(r) for r in xm.to_dict('records')]

    # Deduplicate same Gaia source_id across catalogues/years (prefer GD_B1 > EWS > GD_B2, then smaller sep)
    prio = {'OGLE_GD_B1': 0, 'OGLE_EWS': 1, 'OGLE_GD_B2': 2, 'OCVS_GD_ECL': 3, 'OCVS_GD_LPV': 4}
    xm['_prio'] = xm.catalogue.map(prio)
    xm['is_duplicate_gaia'] = False
    ok_mask = xm.match_status.eq('matched_both_mt25')
    ok_sorted = xm[ok_mask].sort_values(['source_id', '_prio', 'sep_match_arcsec'])
    dup_idx = ok_sorted[ok_sorted.duplicated(subset=['source_id'], keep='first')].index
    xm.loc[dup_idx, 'is_duplicate_gaia'] = True
    xm.loc[dup_idx, 'match_status'] = 'duplicate_gaia_source_id'
    xm = xm.drop(columns=['_prio'])

    xm.to_csv(D / 'crossmatch_all.csv', index=False)
    sel = xm[xm.match_status.eq('matched_both_mt25')].copy().reset_index(drop=True)
    assert sel.source_id.is_unique
    sel.to_csv(D / 'cohort_selected.csv', index=False)

    n_micro = int(sel.cohort.isin(['DISCOVERY_EWS', 'DISCOVERY_GD_BLG', 'VAL_SKY_GD']).sum())
    delta_chi2_fwer = float(max(25.0, 2.0 * np.log(max(n_micro, 1) / 0.01)))
    csum = dict(
        total_targets=int(len(xm)),
        failed_tap_chunks=int(len(failed)),
        total_tap_chunks=int(len(chunks)),
        match_status_counts=xm.match_status.value_counts().to_dict(),
        selected_unique_gaia=int(len(sel)),
        selected_by_cohort=sel.cohort.value_counts().to_dict(),
        selected_in_gaia_vari_microlensing=int(sel.in_gaia_vari_microlensing.sum()),
        selected_microlensing_total=n_micro,
        fwer_alpha=0.01,
        delta_chi2_fwer_min=delta_chi2_fwer,
        crossmatch_sha256=sha_file(D / 'crossmatch_all.csv'),
        selected_sha256=sha_file(D / 'cohort_selected.csv'),
    )
    save_json(A / 'crossmatch_summary.json', csum)
    print('CROSSMATCH SUMMARY:', json.dumps(csum, indent=2), flush=True)


def dl_gaia_batch(ids, product, raw_dir, batch_dir, work_root, timeout=120):
    tag = sha_bytes(','.join(ids).encode())[:14]
    bp = batch_dir / f'{tag}_{product}.csv'
    url = DATALINK + urllib.parse.urlencode(dict(
        ID=','.join(ids), RELEASE='Gaia DR4', FORMAT='CSV',
        DATA_STRUCTURE='DATAMODEL_GAIA', RETRIEVAL_TYPE=product.upper(),
    ))
    log = dict(requested=list(ids), product=product, url=url)
    t0 = time.time()
    try:
        if bp.exists():
            raw = bp.read_bytes()
        else:
            req = urllib.request.Request(url, headers={'User-Agent': 'ellis-wormhole-phase18/1.0'})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read()
        text = raw.decode('utf-8-sig')
        reader = csv.reader(io.StringIO(text))
        head = next(reader)
        ix = head.index('source_id')
        out = {}
        id_set = set(ids)
        for row in reader:
            if len(row) != len(head) or row[ix] not in id_set:
                raise ValueError(f'Unexpected CSV row for {product}')
            out.setdefault(row[ix], []).append(row)
        bp.parent.mkdir(parents=True, exist_ok=True)
        bp.write_bytes(raw)
        rec = []
        for sid, rows in sorted(out.items()):
            path = raw_dir / sid / f'{product}.csv'
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open('w', newline='') as f:
                w = csv.writer(f)
                w.writerow(head)
                w.writerows(rows)
            rec.append(dict(source_id=sid, file=str(path.relative_to(work_root)), sha256=sha_file(path), rows=len(rows), bytes=path.stat().st_size))
        log.update(status='ok', elapsed_s=round(time.time() - t0, 2), file=str(bp.relative_to(work_root)), sha256=sha_bytes(raw), received=rec, missing=sorted(id_set - set(out)))
    except Exception as exc:
        log.update(status='failed', elapsed_s=round(time.time() - t0, 2), error=repr(exc), received=[], missing=list(ids))
    print('P18 DL', product, log['status'], len(log['received']), '/', len(ids), f"{log['elapsed_s']}s", flush=True)
    return log


def stage_fetch(work_dir, workers=3, budget=2400):
    W = Path(work_dir).resolve()
    D = W / '01_data/phase18'
    A = W / '03_validation/phase18/acquisition'
    raw_gaia = D / 'raw_gaia'
    batches = D / 'batches_gaia'
    raw_ogle = D / 'raw_ogle'
    der_gaia = D / 'derived'
    der_ogle = D / 'derived_ogle'
    for p in (raw_gaia, batches, raw_ogle, der_gaia, der_ogle):
        p.mkdir(parents=True, exist_ok=True)

    sel = pd.read_csv(D / 'cohort_selected.csv', dtype={'source_id': str, 'event': str, 'subfield': str})
    ids = sel.source_id.tolist()
    end = time.time() + budget

    # 1. Extract GD tarballs directly (already downloaded + checksummed!)
    for tname, subdir in [('gd_data.tar.gz', 'data'), ('gd_data_c.tar.gz', 'data_c')]:
        tp = D / 'metadata' / tname
        if tp.exists():
            with tarfile.open(tp, 'r:gz') as tf:
                for mem in tf.getmembers():
                    if mem.isfile() and mem.name.endswith('.dat'):
                        ev = Path(mem.name).stem
                        out = raw_ogle / f'{ev}.dat'
                        if not out.exists():
                            out.write_bytes(tf.extractfile(mem).read())

    # 2. Fetch remaining OGLE EWS & OCVS light curves
    ogle_manifest_path = A / 'ogle_fetch_manifest.json'
    om_list = json.loads(ogle_manifest_path.read_text()) if ogle_manifest_path.exists() else []
    done_ogle = {r['event']: r for r in om_list if r.get('status') == 'ok'}

    def fetch_one_ogle(rec):
        ev = rec['event']
        sid = rec['source_id']
        dst = raw_ogle / f'{ev}.dat'
        if dst.exists() and dst.stat().st_size > 0:
            return dict(event=ev, source_id=sid, catalogue=rec['catalogue'], url=rec['phot_url'], status='ok', file=str(dst.relative_to(W)), sha256=sha_file(dst), bytes=dst.stat().st_size)
        for attempt in range(3):
            try:
                req = urllib.request.Request(rec['phot_url'], headers={'User-Agent': 'ellis-wormhole-phase18/1.0'})
                with urllib.request.urlopen(req, timeout=40) as resp:
                    raw = resp.read()
                if len(raw) == 0:
                    raise ValueError('empty OGLE response')
                dst.write_bytes(raw)
                return dict(event=ev, source_id=sid, catalogue=rec['catalogue'], url=rec['phot_url'], status='ok', file=str(dst.relative_to(W)), sha256=sha_bytes(raw), bytes=len(raw))
            except Exception as exc:
                err = repr(exc)
                time.sleep(1.5 * (attempt + 1))
        return dict(event=ev, source_id=sid, catalogue=rec['catalogue'], url=rec['phot_url'], status='failed', error=err)

    todo_ogle = [r for r in sel.to_dict('records') if r['event'] not in done_ogle]
    if todo_ogle:
        print(f'Fetching {len(todo_ogle)} OGLE light curves...', flush=True)
        with cf.ThreadPoolExecutor(max_workers=6) as ex:
            for k, r in enumerate(ex.map(fetch_one_ogle, todo_ogle), 1):
                done_ogle[r['event']] = r
                if k % 100 == 0 or k == len(todo_ogle):
                    save_json(ogle_manifest_path, list(done_ogle.values()))
                    print(f'  OGLE {k}/{len(todo_ogle)} ok={sum(x["status"]=="ok" for x in done_ogle.values())}', flush=True)
        save_json(ogle_manifest_path, list(done_ogle.values()))

    # 3. Fetch Gaia DR4 DataLink epoch_photometry + epoch_astrometry
    bpath = A / 'gaia_batch_manifest.json'
    blogs = json.loads(bpath.read_text()) if bpath.exists() else []
    for size, nw in ((5, workers), (3, 2), (2, 2), (1, 2)):
        received = {(x['source_id'], r['product']) for r in blogs for x in r.get('received', [])}
        jobs = []
        for prod in ('epoch_photometry', 'epoch_astrometry'):
            rem = [i for i in ids if (i, prod) not in received]
            jobs += [(rem[j:j + size], prod) for j in range(0, len(rem), size)]
        if not jobs or time.time() >= end:
            break
        print(f'P18 DATALINK pass size={size} workers={nw} jobs={len(jobs)}', flush=True)
        with cf.ThreadPoolExecutor(max_workers=nw) as ex:
            futs = [ex.submit(dl_gaia_batch, j[0], j[1], raw_gaia, batches, W, 120) for j in jobs]
            for fut in cf.as_completed(futs):
                blogs.append(fut.result())
                save_json(bpath, blogs)

    # 4. Ingest Gaia DR4 + OGLE-IV into derived tables
    errcorr = E.load_errcorr_table(D / 'metadata/errcorr-OIV-BLG-I.dat')
    products = {(x['source_id'], r['product']): x for r in blogs for x in r.get('received', [])}
    P.D = D
    P.R = raw_gaia
    P.O = der_gaia
    ing_rows = []
    for rec in sel.to_dict('records'):
        sid = rec['source_id']
        ev = rec['event']
        has_g = (sid, 'epoch_photometry') in products and (sid, 'epoch_astrometry') in products
        ogle_p = raw_ogle / f'{ev}.dat'
        has_o = ogle_p.exists() and ogle_p.stat().st_size > 0
        row = dict(source_id=sid, event=ev, cohort=rec['cohort'], catalogue=rec['catalogue'], has_gaia_pair=has_g, has_ogle=has_o, status='missing_product')
        if not (has_g and has_o):
            ing_rows.append(row)
            continue
        try:
            g_stat = P.process(sid)
            if g_stat['status'] != 'ok':
                row.update(status='gaia_' + g_stat['status'], gaia_n=int(g_stat.get('matched_transits', 0)))
                ing_rows.append(row)
                continue
            ec = errcorr.get(rec['subfield']) if rec['catalogue'] == 'OGLE_EWS' else None
            # OCVS/gd/lpv files omit the 2450000 HJD prefix!
            hjd_off = 2450000.0 if rec['catalogue'] == 'OCVS_GD_LPV' else 0.0
            odf, ometa = E.read_ogle_phot(
                ogle_p, float(rec['ra']), float(rec['dec']),
                errcorr_coeff=ec, hjd_offset=hjd_off,
                t0_hjd=rec['t0_hjd'] if np.isfinite(rec.get('t0_hjd', np.nan)) else None,
                tau=rec['tau'] if np.isfinite(rec.get('tau', np.nan)) else None,
            )
            odf.to_csv(der_ogle / f'{sid}.csv', index=False)
            g_ast = pd.read_csv(der_gaia / sid / 'astrometry_transit.csv', dtype={'transit_id': str})
            g_t = g_ast.t.to_numpy()
            visits = np.unique(np.r_[0, np.cumsum(np.diff(np.sort(g_t)) > 1.0)])
            t0_g = float(E.hjd_utc_to_gaia_tcb(np.array([rec['t0_hjd']]))[0]) if np.isfinite(rec.get('t0_hjd', np.nan)) else np.nan
            tau_g = float(rec['tau']) if np.isfinite(rec.get('tau', np.nan)) else np.nan
            n_g_in_event = int(np.sum(np.abs(g_t - t0_g) < 2.0 * max(tau_g, 30.0))) if np.isfinite(t0_g) and np.isfinite(tau_g) else int(len(g_t))
            ok = (ometa['n_clean'] >= 50) and (ometa['n_baseline'] >= 20) and (len(visits) >= 4) and (n_g_in_event >= 1)
            row.update(
                status='ok' if ok else 'failed_min_coverage',
                gaia_n=int(len(g_ast)),
                gaia_visits=int(len(visits)),
                gaia_in_event=n_g_in_event,
                ogle_n_raw=int(ometa['n_raw']),
                ogle_n_clean=int(ometa['n_clean']),
                ogle_n_baseline=int(ometa['n_baseline']),
                ogle_i_ref=float(ometa['i_ref']) if np.isfinite(ometa['i_ref']) else np.nan,
                ogle_mad_norm_raw=float(ometa['mad_norm_raw']) if np.isfinite(ometa['mad_norm_raw']) else np.nan,
                ogle_mad_scale=float(ometa['mad_scale']),
                ogle_errcorr_applied=bool(ec is not None),
            )
        except Exception as exc:
            row.update(status='error', error=repr(exc))
        ing_rows.append(row)
    ing = pd.DataFrame(ing_rows)
    ing.to_csv(A / 'ingest_audit.csv', index=False)
    print('P18 INGEST SUMMARY:', ing.groupby(['cohort', 'status']).size().to_dict(), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True, choices=['build-targets', 'crossmatch', 'fetch'])
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p18_work')
    ap.add_argument('--probe-dir', default='/home/antigravity/ellis_p18_work/meta_probe')
    ap.add_argument('--chunk-size', type=int, default=30)
    ap.add_argument('--workers', type=int, default=3)
    ap.add_argument('--budget', type=int, default=2400)
    args = ap.parse_args()
    if args.stage == 'build-targets':
        stage_build_targets(args.work_dir, args.probe_dir)
    elif args.stage == 'crossmatch':
        stage_crossmatch(args.work_dir, chunk_size=args.chunk_size, workers=args.workers)
    else:
        stage_fetch(args.work_dir, workers=args.workers, budget=args.budget)


if __name__ == '__main__':
    main()
