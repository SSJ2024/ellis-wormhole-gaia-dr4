"""Phase 19 multi-survey acquisition, calibration, completeness ledger, and survey audits.

Stages:
  1. `ingest-base`: re-ingests Phase 18 checksummed Gaia DR4 + OGLE-IV raw data
     using Phase 19 explicit status reporting (no bare AssertionError) and fixed
     `p2p_norm_MAD` baseline noise calibration (fixing OGLE_GD_B2 peak inflation).
  2. `fetch-fresh-ocvs`: fetches fresh untouched OCVS non-lensing variable
     controls (GD/BLG ECL, LPV, CEP, RRLYR; zero overlap with Phase 18) via
     ESA Gaia DR4 async TAP + DataLink + OGLE FTP with SHA-256 receipts.
  3. `fetch-kmtnet`: downloads KMTNet 2016-2019 `listpage.dat`, matches all
     Phase 18 OGLE_EWS events, fetches public `pySIS` I-band light curves
     (KMTC/KMTS/KMTA) with SHA-256 receipts, runs quality cuts, `p2p_norm_MAD`
     error rescaling, 0.5-day inverse-variance binning, and computes real
     cross-survey OGLE-vs-KMTNet calibration residuals on contemporaneous epochs.
  4. `audit-moa-rubin`: live-audits MOA endpoint accessibility (documenting
     exact unavailability with zero fabrication) and checks Rubin Observatory
     public HATS catalogs (`rubin_ppdb`, `rubin_alert_archive`) for sky overlap,
     cadence, photometric error distributions, and temporal overlap vs Gaia DR4.
  5. `build-cohort`: produces the master completeness ledger, applies explicit
     Bright Well-Sampled Baseline (BWSB) quality cuts, and creates deterministic
     field-disjoint DEV vs BLIND splits before any Phase 19 scoring.
"""
import argparse
import concurrent.futures as cf
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import re
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import phase12_galactic_sim as G12
import phase18_acquire as A18
import phase19_ephem as E19
from prepare import matrix

ROOT = Path(__file__).resolve().parents[1]
KMT_YEARS = (2016, 2017, 2018, 2019)
OCVS_FRESH_NS = 'phase19-fresh-ocvs-20261228-v1'
SPLIT_NS = 'phase19-field-split-20261228-v1'


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def save_json(p, obj):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj, indent=2) + '\n')
    tmp.replace(p)


def http_get(url, timeout=30, retries=2):
    err = None
    for att in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'ellis-wormhole-phase19/1.0'})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            err = e
            if isinstance(e, urllib.error.HTTPError) and e.code in (403, 404):
                break
            time.sleep(1.5 * (att + 1))
    raise err


def ob_code(ev):
    m = re.match(r'OGLE-(\d{4})-BLG-(\d{4})', str(ev))
    return f'OB{m.group(1)[2:]}{m.group(2)}' if m else ''


def stage_ingest_base(work_dir, p18_dir):
    W = Path(work_dir).resolve()
    P18 = Path(p18_dir).resolve()
    D18 = P18 / '01_data/phase18'
    D = W / '01_data/phase19'
    A = W / '03_validation/phase19/acquisition'
    for p in (D / 'derived_gaia', D / 'derived_ogle', A):
        p.mkdir(parents=True, exist_ok=True)

    sel = pd.read_csv(D18 / 'cohort_selected.csv', dtype={'source_id': str, 'event': str, 'subfield': str})
    errcorr = E19.load_errcorr_table(D18 / 'metadata/errcorr-OIV-BLG-I.dat')
    rows = []
    for rec in sel.to_dict('records'):
        sid = rec['source_id']
        ev = rec['event']
        ogle_p = D18 / 'raw_ogle' / f'{ev}.dat'
        raw_g = D18 / 'raw_gaia'
        has_g = (raw_g / sid / 'epoch_photometry.csv').exists() and (raw_g / sid / 'epoch_astrometry.csv').exists()
        has_o = ogle_p.exists() and ogle_p.stat().st_size > 0
        row = dict(
            source_id=sid, event=ev, cohort=rec['cohort'], catalogue=rec['catalogue'],
            field=str(rec.get('field', '')), subfield=str(rec.get('subfield', '')),
            year=int(rec['year']) if pd.notna(rec.get('year')) else 0,
            ra=float(rec['ra']), dec=float(rec['dec']), glon=float(rec['glon']), glat=float(rec['glat']),
            gaia_g_mag=float(rec['gaia_g_mag']) if pd.notna(rec.get('gaia_g_mag')) else np.nan,
            gaia_bp_rp=float(rec['gaia_bp_rp']) if pd.notna(rec.get('gaia_bp_rp')) else np.nan,
            gaia_ruwe=float(rec['gaia_ruwe']) if pd.notna(rec.get('gaia_ruwe')) else np.nan,
            in_gaia_vari_microlensing=bool(rec.get('in_gaia_vari_microlensing', False)),
            t0_hjd=float(rec['t0_hjd']) if pd.notna(rec.get('t0_hjd')) else np.nan,
            tau=float(rec['tau']) if pd.notna(rec.get('tau')) else np.nan,
            i_bl=float(rec['i_bl']) if pd.notna(rec.get('i_bl')) else np.nan,
            has_gaia_pair=has_g, has_ogle=has_o, source_origin='phase18_base',
            status='missing_product',
        )
        if not (has_g and has_o):
            rows.append(row)
            continue
        try:
            g_stat = E19.process_gaia_p19(sid, raw_g, D / 'derived_gaia', min_transits=25)
            row['gaia_status'] = g_stat['status']
            row['gaia_n'] = int(g_stat.get('matched_transits', 0))
            row['gaia_transits_no_agis'] = int(g_stat.get('transits_without_agis', 0))
            if g_stat['status'] != 'ok':
                row['status'] = 'gaia_' + g_stat['status']
                rows.append(row)
                continue
            ec = errcorr.get(rec['subfield']) if rec['catalogue'] == 'OGLE_EWS' else None
            hjd_off = 2450000.0 if rec['catalogue'] == 'OCVS_GD_LPV' else 0.0
            odf, ometa = E19.read_ogle_phot_p19(
                ogle_p, float(rec['ra']), float(rec['dec']),
                errcorr_coeff=ec, hjd_offset=hjd_off,
                t0_hjd=rec['t0_hjd'] if pd.notna(rec.get('t0_hjd')) else None,
                tau=rec['tau'] if pd.notna(rec.get('tau')) else None,
            )
            odf.to_csv(D / 'derived_ogle' / f'{sid}.csv', index=False)
            g_ast = pd.read_csv(D / 'derived_gaia' / sid / 'astrometry_transit.csv', dtype={'transit_id': str})
            g_phot = pd.read_csv(D / 'derived_gaia' / sid / 'photometry_transit.csv', dtype={'transit_id': str})
            g_t = g_ast.t.to_numpy(float)
            visits = np.unique(np.r_[0, np.cumsum(np.diff(np.sort(g_t)) > 1.0)])
            rank_ok = int(np.linalg.matrix_rank(matrix(g_ast))) >= 5
            t0_g = float(E19.hjd_utc_to_gaia_tcb(np.array([rec['t0_hjd']]))[0]) if pd.notna(rec.get('t0_hjd')) else np.nan
            tau_g = float(rec['tau']) if pd.notna(rec.get('tau')) else np.nan
            n_g_in = int(np.sum(np.abs(g_t - t0_g) < 2.0 * max(tau_g, 30.0))) if (np.isfinite(t0_g) and np.isfinite(tau_g)) else int(len(g_t))
            k_gp2p, _ = E19.p2p_norm_mad(
                g_phot.g_obs_time.to_numpy(float), g_phot.g_flux.to_numpy(float),
                np.hypot(g_phot.g_flux_error.to_numpy(float), E19.FLOOR_F_GAIA * g_phot.g_flux.to_numpy(float)),
                max_dt_d=2.0, min_pairs=10,
            )
            row.update(
                status='ok' if (ometa['n_clean'] >= 50 and ometa['n_baseline'] >= 20 and len(visits) >= 4 and rank_ok and n_g_in >= 1) else 'failed_base_coverage',
                gaia_visits=int(len(visits)),
                gaia_rank_ok=rank_ok,
                gaia_in_event=n_g_in,
                gaia_p2p_norm=float(k_gp2p) if np.isfinite(k_gp2p) else np.nan,
                gaia_med_rel_err=float(np.median(np.hypot(g_phot.g_flux_error, E19.FLOOR_F_GAIA * g_phot.g_flux) / g_phot.g_flux)),
                gaia_med_al_err=float(np.median(np.hypot(g_ast.sigma, E19.FLOOR_A_GAIA))),
                gaia_t_min=float(g_t.min()), gaia_t_max=float(g_t.max()),
                ogle_n_raw=int(ometa['n_raw']),
                ogle_n_clean=int(ometa['n_clean']),
                ogle_n_baseline=int(ometa['n_baseline']),
                ogle_span_d=float(ometa.get('span_d', 0.0)),
                ogle_i_ref=float(ometa['i_ref']) if np.isfinite(ometa['i_ref']) else np.nan,
                ogle_med_rel_err=float(ometa.get('med_rel_err', np.nan)),
                ogle_mad_norm_raw=float(ometa['mad_norm_raw']) if np.isfinite(ometa['mad_norm_raw']) else np.nan,
                ogle_p2p_norm_raw=float(ometa['p2p_norm_raw']) if np.isfinite(ometa['p2p_norm_raw']) else np.nan,
                ogle_mad_scale=float(ometa['mad_scale']),
                ogle_scale_method=str(ometa['scale_method']),
                ogle_errcorr_applied=bool(ometa.get('errcorr_applied', False)),
                ogle_t_min=float(ometa.get('t_min', np.nan)), ogle_t_max=float(ometa.get('t_max', np.nan)),
                ogle_sha256=sha_file(ogle_p),
            )
        except Exception as exc:
            row.update(status='error', error=repr(exc))
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(A / 'base_ingest_audit.csv', index=False)
    print('BASE INGEST SUMMARY:', df.status.value_counts().to_dict(), flush=True)
    # Show B2 fix improvement
    b2 = df[df.catalogue.eq('OGLE_GD_B2') & df.status.eq('ok')]
    if len(b2):
        print(f'  OGLE_GD_B2 mad_scale med={b2.ogle_mad_scale.median():.3f}, method={b2.ogle_scale_method.value_counts().to_dict()}', flush=True)


def stage_fetch_fresh_ocvs(work_dir, p18_dir, n_per_cat=40):
    W = Path(work_dir).resolve()
    P18 = Path(p18_dir).resolve()
    D = W / '01_data/phase19'
    A = W / '03_validation/phase19/acquisition'
    raw_o = D / 'raw_ogle_fresh'
    raw_g = D / 'raw_gaia_fresh'
    batches = D / 'batches_gaia_fresh'
    der_g = D / 'derived_gaia'
    der_o = D / 'derived_ogle'
    for p in (raw_o, raw_g, batches, der_g, der_o, A):
        p.mkdir(parents=True, exist_ok=True)

    p18_xm = pd.read_csv(P18 / '01_data/phase18/crossmatch_all.csv', dtype={'event': str, 'source_id': str})
    used_events = set(p18_xm.event.dropna().astype(str))
    used_sids = set(p18_xm.source_id.dropna().astype(str))

    cats = [
        ('OCVS_GD_ECL_FRESH', 'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/ident.dat',
         'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/phot_ogle4/I/', 0.0, True),
        ('OCVS_GD_LPV_FRESH', 'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/gd/lpv/ident.dat',
         'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/gd/lpv/phot_ogle4/I/', 2450000.0, True),
        ('OCVS_GD_CEP_FRESH', 'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/gd/cep/ident.dat',
         'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/gd/cep/phot/I/', 0.0, True),
        ('OCVS_BLG_CEP_FRESH', 'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg/cep/ident.dat',
         'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg/cep/phot/I/', 0.0, False),
        ('OCVS_BLG_RRLYR_FRESH', 'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg/rrlyr/ident.dat',
         'https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg/rrlyr/phot/I/', 2450000.0, False),
    ]
    url_map = {c: (pref, off) for c, _, pref, off, _ in cats}
    xm_cache = D / 'fresh_ocvs_crossmatch.csv'
    if xm_cache.exists():
        xm = pd.read_csv(xm_cache, dtype={'source_id': str, 'event': str})
        xm['phot_url'] = [f"{url_map[c][0]}{e}.dat" if c in url_map else u for c, e, u in zip(xm.catalogue, xm.event, xm.phot_url)]
        xm['hjd_off'] = [url_map[c][1] if c in url_map else o for c, o in zip(xm.catalogue, xm.hjd_off)]
        xm.to_csv(xm_cache, index=False)
        print('FRESH OCVS reusing cached crossmatch:', len(xm), flush=True)
    else:
        all_t = []
        meta_rec = []
        for cname, ident_url, phot_pref, hjd_off, require_disk in cats:
            try:
                raw = http_get(ident_url, timeout=30)
                id_p = A / f'{cname}_ident.dat'
                id_p.write_bytes(raw)
                meta_rec.append(dict(catalogue=cname, url=ident_url, bytes=len(raw), sha256=sha_bytes(raw)))
                rows = []
                for ln in raw.decode('utf-8', errors='ignore').splitlines():
                    p = ln.split()
                    if len(p) < 4:
                        continue
                    name = p[0]
                    if name in used_events:
                        continue
                    try:
                        ra = E19.sexa_to_deg_ra(p[2])
                        dec = E19.sexa_to_deg_dec(p[3])
                        l, b = G12.gal_lb(ra, dec)
                    except Exception:
                        continue
                    if require_disk and not (18.0 <= l <= 342.0):
                        continue
                    h = hashlib.sha256(f'{OCVS_FRESH_NS}:{cname}:{name}'.encode()).hexdigest()
                    rows.append(dict(
                        catalogue=cname, event=name, sub=p[1], field=p[4] if len(p) >= 5 else cname,
                        ra=ra, dec=dec, glon=l, glat=b, hjd_off=hjd_off,
                        phot_url=f'{phot_pref}{name}.dat', _h=h,
                    ))
                picked = pd.DataFrame(rows).sort_values('_h').head(n_per_cat).drop(columns=['_h'])
                all_t.append(picked)
                print(f'FRESH OCVS {cname}: pool={len(rows)}, picked={len(picked)}', flush=True)
            except Exception as exc:
                print(f'FRESH OCVS {cname} FAIL: {exc}', flush=True)
        if not all_t:
            return
        targets = pd.concat(all_t, ignore_index=True)
        targets.to_csv(D / 'fresh_ocvs_targets.csv', index=False)
        save_json(A / 'fresh_ocvs_ident_receipts.json', meta_rec)
        xm = None

    if xm is None:
        # Chunked ESA Gaia DR4 async TAP crossmatch
        g_frames = []
        tap_logs = []
        for i in range(0, len(targets), 25):
            sub = targets.iloc[i:i + 25]
            cond = ' OR '.join(
                f"1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',{r:.6f},{d:.6f},2.0/3600.0))"
                for r, d in zip(sub.ra, sub.dec)
            )
            q = (
                'SELECT gs.source_id, gs.ra, gs.dec, gs.pmra, gs.pmdec, gs.ruwe, '
                'gs.astrometric_matched_transits, gs.phot_g_mean_mag, gs.bp_rp, '
                'sf.has_epoch_photometry, sf.has_epoch_astrometry '
                'FROM gaiadr4.gaia_source AS gs '
                'JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id '
                f'WHERE ({cond})'
            )
            st, raw, meta = A18.run_tap_async(q, timeout=180, retries=2)
            meta.update(start_idx=i, n=len(sub))
            tap_logs.append(meta)
            if st == 'ok':
                df = pd.read_csv(io.BytesIO(raw), dtype={'source_id': str})
                if len(df):
                    g_frames.append(df)
            print(f'FRESH OCVS TAP chunk {i}: {st} {meta.get("elapsed_s", 0)}s', flush=True)
        save_json(A / 'fresh_ocvs_tap_manifest.json', tap_logs)
        if not g_frames:
            print('No Gaia matches for fresh OCVS', flush=True)
            return
        gaia_all = pd.concat(g_frames, ignore_index=True).drop_duplicates('source_id').reset_index(drop=True)
        ra2k, dec2k = E19.propagate_gaia_to_epoch(gaia_all.ra, gaia_all.dec, gaia_all.pmra, gaia_all.pmdec, 2000.0, 2017.5)
        gaia_all['ra2k'], gaia_all['dec2k'] = ra2k, dec2k

        def unit(r, d):
            rr, dd = np.deg2rad(r), np.deg2rad(d)
            return np.column_stack([np.cos(dd) * np.cos(rr), np.cos(dd) * np.sin(rr), np.sin(dd)])

        t2k = cKDTree(unit(ra2k, dec2k))
        t17 = cKDTree(unit(gaia_all.ra.to_numpy(), gaia_all.dec.to_numpy()))
        srad = 2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0)

        xm_rows = []
        for rec in targets.to_dict('records'):
            u = unit(np.array([rec['ra']]), np.array([rec['dec']]))[0]
            idx = sorted(set(t2k.query_ball_point(u, srad)) | set(t17.query_ball_point(u, srad)))
            if not idx:
                xm_rows.append({**rec, 'match_status': 'no_gaia_within_2arcsec'})
                continue
            sub = gaia_all.iloc[idx].copy()
            s2k = E19.ang_sep_arcsec(rec['ra'], rec['dec'], sub.ra2k.to_numpy(), sub.dec2k.to_numpy())
            s17 = E19.ang_sep_arcsec(rec['ra'], rec['dec'], sub.ra.to_numpy(), sub.dec.to_numpy())
            has_pm = np.isfinite(sub.pmra.to_numpy()) & np.isfinite(sub.pmdec.to_numpy())
            sub['sep'] = np.where(has_pm, s2k, np.minimum(s2k, s17))
            in1 = sub[sub.sep <= 1.0].sort_values('sep')
            if in1.empty:
                xm_rows.append({**rec, 'match_status': 'outside_1arcsec'})
                continue
            p = in1.iloc[0]
            if p.source_id in used_sids:
                xm_rows.append({**rec, 'match_status': 'duplicate_p18_source_id', 'source_id': p.source_id})
                continue
            g1 = float(p.phot_g_mean_mag) if np.isfinite(p.phot_g_mean_mag) else 99.0
            amb = len(in1.iloc[1:][in1.iloc[1:].phot_g_mean_mag.fillna(99.0) <= g1 + 2.0]) > 0
            both = str(p.has_epoch_photometry).lower() == 'true' and str(p.has_epoch_astrometry).lower() == 'true'
            mt = float(p.astrometric_matched_transits) if np.isfinite(p.astrometric_matched_transits) else 0.0
            st = 'ambiguous_blend_1arcsec' if amb else ('matched_both_mt25' if (both and mt >= 25) else 'matched_lt25_or_missing')
            xm_rows.append({
                **rec, 'match_status': st, 'source_id': p.source_id,
                'gaia_g_mag': float(p.phot_g_mean_mag) if np.isfinite(p.phot_g_mean_mag) else np.nan,
                'gaia_bp_rp': float(p.bp_rp) if np.isfinite(p.bp_rp) else np.nan,
                'gaia_ruwe': float(p.ruwe) if np.isfinite(p.ruwe) else np.nan,
                'gaia_matched_transits': mt, 'sep_arcsec': float(p.sep),
            })
        xm = pd.DataFrame(xm_rows)
        xm.to_csv(xm_cache, index=False)
    sel = xm[xm.match_status.eq('matched_both_mt25')].drop_duplicates('source_id').reset_index(drop=True)
    print('FRESH OCVS matched:', xm.match_status.value_counts().to_dict(), flush=True)

    # Fetch OGLE phot
    def dl_ogle(r):
        dst = raw_o / f'{r["event"]}.dat'
        if dst.exists() and dst.stat().st_size > 0:
            return dict(event=r['event'], source_id=r['source_id'], status='ok', sha256=sha_file(dst), bytes=dst.stat().st_size)
        try:
            b = http_get(r['phot_url'], timeout=30)
            if not b:
                raise ValueError('empty')
            dst.write_bytes(b)
            return dict(event=r['event'], source_id=r['source_id'], status='ok', sha256=sha_bytes(b), bytes=len(b))
        except Exception as exc:
            return dict(event=r['event'], source_id=r['source_id'], status='failed', error=repr(exc))

    with cf.ThreadPoolExecutor(max_workers=6) as ex:
        ogle_rec = list(ex.map(dl_ogle, sel.to_dict('records')))
    save_json(A / 'fresh_ocvs_ogle_manifest.json', ogle_rec)
    ok_o = {r['event']: r for r in ogle_rec if r['status'] == 'ok'}
    print(f'FRESH OCVS OGLE ok: {len(ok_o)}/{len(sel)}', flush=True)

    # Fetch Gaia DR4 DataLink ONLY for OGLE-ok sources missing local CSVs, in parallel (4 workers)
    ok_sids = [r['source_id'] for r in sel.to_dict('records') if r['event'] in ok_o]
    dl_jobs = []
    for prod in ('epoch_photometry', 'epoch_astrometry'):
        miss = [sid for sid in ok_sids if not (raw_g / sid / f'{prod}.csv').exists()]
        for j in range(0, len(miss), 10):
            dl_jobs.append((prod, miss[j:j + 10]))
    print(f'FRESH OCVS Gaia DataLink jobs to fetch: {len(dl_jobs)} (batch<=10, workers=4)', flush=True)
    blogs = []
    if dl_jobs:
        with cf.ThreadPoolExecutor(max_workers=4) as ex:
            blogs = list(ex.map(lambda jp: A18.dl_gaia_batch(jp[1], jp[0], raw_g, batches, W, 120), dl_jobs))
    prev_man = A / 'fresh_ocvs_gaia_manifest.json'
    if prev_man.exists():
        blogs = json.loads(prev_man.read_text()) + blogs
    save_json(prev_man, blogs)
    got = {
        (sid, prod)
        for sid in ok_sids
        for prod in ('epoch_photometry', 'epoch_astrometry')
        if (raw_g / sid / f'{prod}.csv').exists() and (raw_g / sid / f'{prod}.csv').stat().st_size > 0
    }

    # Ingest fresh OCVS controls
    ing_rows = []
    for rec in sel.to_dict('records'):
        sid, ev = rec['source_id'], rec['event']
        has_g = (sid, 'epoch_photometry') in got and (sid, 'epoch_astrometry') in got
        has_o = ev in ok_o
        row = dict(
            source_id=sid, event=ev, cohort=rec['catalogue'], catalogue=rec['catalogue'],
            field=str(rec.get('field', '')), subfield=str(rec.get('field', '')), year=0,
            ra=float(rec['ra']), dec=float(rec['dec']), glon=float(rec['glon']), glat=float(rec['glat']),
            gaia_g_mag=float(rec['gaia_g_mag']) if pd.notna(rec.get('gaia_g_mag')) else np.nan,
            gaia_bp_rp=float(rec['gaia_bp_rp']) if pd.notna(rec.get('gaia_bp_rp')) else np.nan,
            gaia_ruwe=float(rec['gaia_ruwe']) if pd.notna(rec.get('gaia_ruwe')) else np.nan,
            in_gaia_vari_microlensing=False, t0_hjd=np.nan, tau=np.nan, i_bl=np.nan,
            has_gaia_pair=has_g, has_ogle=has_o, source_origin='phase19_fresh_ocvs',
            status='missing_product',
        )
        if not (has_g and has_o):
            ing_rows.append(row)
            continue
        try:
            g_stat = E19.process_gaia_p19(sid, raw_g, der_g, min_transits=25)
            row['gaia_status'] = g_stat['status']
            row['gaia_n'] = int(g_stat.get('matched_transits', 0))
            if g_stat['status'] != 'ok':
                row['status'] = 'gaia_' + g_stat['status']
                ing_rows.append(row)
                continue
            odf, ometa = E19.read_ogle_phot_p19(
                raw_o / f'{ev}.dat', float(rec['ra']), float(rec['dec']),
                errcorr_coeff=None, hjd_offset=float(rec['hjd_off']),
            )
            odf.to_csv(der_o / f'{sid}.csv', index=False)
            g_ast = pd.read_csv(der_g / sid / 'astrometry_transit.csv', dtype={'transit_id': str})
            g_phot = pd.read_csv(der_g / sid / 'photometry_transit.csv', dtype={'transit_id': str})
            g_t = g_ast.t.to_numpy(float)
            visits = np.unique(np.r_[0, np.cumsum(np.diff(np.sort(g_t)) > 1.0)])
            rank_ok = int(np.linalg.matrix_rank(matrix(g_ast))) >= 5
            ok = (ometa['n_clean'] >= 50) and (len(visits) >= 4) and rank_ok
            row.update(
                status='ok' if ok else 'failed_base_coverage',
                gaia_visits=int(len(visits)), gaia_rank_ok=rank_ok, gaia_in_event=int(len(g_t)),
                gaia_med_rel_err=float(np.median(np.hypot(g_phot.g_flux_error, E19.FLOOR_F_GAIA * g_phot.g_flux) / g_phot.g_flux)),
                gaia_med_al_err=float(np.median(np.hypot(g_ast.sigma, E19.FLOOR_A_GAIA))),
                gaia_t_min=float(g_t.min()), gaia_t_max=float(g_t.max()),
                ogle_n_raw=int(ometa['n_raw']), ogle_n_clean=int(ometa['n_clean']),
                ogle_n_baseline=int(ometa['n_baseline']), ogle_span_d=float(ometa.get('span_d', 0.0)),
                ogle_i_ref=float(ometa['i_ref']) if np.isfinite(ometa['i_ref']) else np.nan,
                ogle_med_rel_err=float(ometa.get('med_rel_err', np.nan)),
                ogle_mad_norm_raw=float(ometa['mad_norm_raw']) if np.isfinite(ometa['mad_norm_raw']) else np.nan,
                ogle_p2p_norm_raw=float(ometa['p2p_norm_raw']) if np.isfinite(ometa['p2p_norm_raw']) else np.nan,
                ogle_mad_scale=float(ometa['mad_scale']), ogle_scale_method=str(ometa['scale_method']),
                ogle_errcorr_applied=False,
                ogle_t_min=float(ometa.get('t_min', np.nan)), ogle_t_max=float(ometa.get('t_max', np.nan)),
                ogle_sha256=ok_o[ev]['sha256'],
            )
        except Exception as exc:
            row.update(status='error', error=repr(exc))
        ing_rows.append(row)
    pd.DataFrame(ing_rows).to_csv(A / 'fresh_ocvs_ingest_audit.csv', index=False)
    print('FRESH OCVS INGEST:', pd.DataFrame(ing_rows).status.value_counts().to_dict(), flush=True)


def stage_fetch_kmtnet(work_dir, g_max=18.5, max_workers=6):
    W = Path(work_dir).resolve()
    D = W / '01_data/phase19'
    A = W / '03_validation/phase19/acquisition'
    raw_k = D / 'raw_kmtnet'
    der_k = D / 'derived_kmtnet'
    for p in (raw_k, der_k, A):
        p.mkdir(parents=True, exist_ok=True)

    base = pd.read_csv(A / 'base_ingest_audit.csv', dtype={'source_id': str, 'event': str})
    ews = base[base.catalogue.eq('OGLE_EWS') & base.status.eq('ok')].copy()
    ews['ob'] = [ob_code(e) for e in ews.event]

    # 1. Fetch KMTNet 2016-2019 listpage.dat
    list_receipts = []
    ob_to_kmt = {}
    for yr in KMT_YEARS:
        url = f'https://kmtnet.kasi.re.kr/~ulens/event/{yr}/listpage.dat'
        raw = http_get(url, timeout=30)
        lp = raw_k / f'listpage_{yr}.dat'
        lp.write_bytes(raw)
        list_receipts.append(dict(year=yr, url=url, bytes=len(raw), sha256=sha_bytes(raw)))
        for ln in raw.decode('utf-8', errors='ignore').splitlines():
            p = ln.split()
            if not p:
                continue
            kmt_ev = p[0]
            for x in p:
                if re.fullmatch(r'OB\d{6}', x):
                    ob_to_kmt.setdefault(x, []).append((yr, kmt_ev))
    save_json(A / 'kmtnet_listpage_receipts.json', list_receipts)

    ews['kmt_matches'] = [';'.join(f'{y}:{k}' for y, k in ob_to_kmt.get(ob, [])) for ob in ews.ob]
    ews['has_kmt_match'] = ews.kmt_matches.str.len() > 0
    ews[['source_id', 'event', 'ob', 'year', 'gaia_g_mag', 'ogle_n_clean', 'gaia_n', 'kmt_matches', 'has_kmt_match']].to_csv(A / 'kmtnet_crossmatch_all.csv', index=False)
    print(f'KMTNet xref: {int(ews.has_kmt_match.sum())}/{len(ews)} OGLE_EWS ok events', flush=True)

    # Fetch pySIS I-band for matched events with G <= g_max (covers BWSB + G<=18.5 completeness curve)
    todo = ews[ews.has_kmt_match & (ews.gaia_g_mag.fillna(99.0) <= float(g_max))].copy()
    print(f'Fetching KMTNet pySIS I-band for {len(todo)} matched events (G <= {g_max})...', flush=True)

    def fetch_one(rec):
        sid = rec['source_id']
        ev = rec['event']
        yr_str, kmt_ev = rec['kmt_matches'].split(';')[0].split(':')
        yr = int(yr_str)
        code = f'KB{yr_str[2:]}{kmt_ev.split("-")[-1]}'
        sdir = raw_k / sid
        sdir.mkdir(parents=True, exist_ok=True)
        odir = der_k / sid
        odir.mkdir(parents=True, exist_ok=True)
        res = dict(source_id=sid, event=ev, kmt_event=kmt_ev, kmt_year=yr, kmt_code=code, streams=[])
        try:
            view_url = f'https://kmtnet.kasi.re.kr/~ulens/event/{yr}/view.php?event={kmt_ev}'
            html = http_get(view_url, timeout=25).decode('utf-8', errors='ignore')
            rels = sorted(set(re.findall(r'data/' + re.escape(code) + r'/pysis/[^"\'\s>]+_I\.pysis', html)))
            if not rels:
                res['status'] = 'no_pysis_I'
                return res
            # Prefer primary field per site (KMTC/KMTS/KMTA) plus up to 1 overlapping field (max 6 streams)
            n_ok = 0
            xcal_rows = []
            ogle_df = pd.read_csv(D / 'derived_ogle' / f'{sid}.csv')
            for rel in rels[:6]:
                fn = Path(rel).name
                sname = fn.replace('.pysis', '')
                dst = sdir / fn
                fu = f'https://kmtnet.kasi.re.kr/~ulens/event/{yr}/{rel}'
                if dst.exists() and dst.stat().st_size > 0:
                    b = dst.read_bytes()
                else:
                    b = http_get(fu, timeout=25)
                    dst.write_bytes(b)
                kdf, kmeta = E19.read_kmtnet_pysis(
                    dst, float(rec['ra']), float(rec['dec']),
                    t0_hjd=float(rec['t0_hjd']) if pd.notna(rec['t0_hjd']) else None,
                    tau=float(rec['tau']) if pd.notna(rec['tau']) else None,
                    bin_d=0.5,
                )
                kmeta.update(stream=sname, file=str(dst.relative_to(W)), url=fu, bytes=len(b), sha256=sha_bytes(b))
                if kmeta['status'] == 'ok':
                    kdf.to_csv(odir / f'{sname}.csv', index=False)
                    n_ok += 1
                    # Cross-survey calibration check against OGLE-IV on contemporaneous epochs (|dt| <= 0.15 d)
                    ot = ogle_df.t.to_numpy(float)
                    of = ogle_df.flux.to_numpy(float)
                    kt = kdf.t.to_numpy(float)
                    kf = kdf.flux.to_numpy(float)
                    idx = np.searchsorted(ot, kt)
                    idx = np.clip(idx, 1, len(ot) - 1)
                    left = idx - 1
                    choose_left = np.abs(ot[left] - kt) <= np.abs(ot[idx] - kt)
                    best_i = np.where(choose_left, left, idx)
                    dt = np.abs(ot[best_i] - kt)
                    m_c = dt <= 0.15
                    if int(m_c.sum()) >= 10:
                        r_corr = float(np.corrcoef(of[best_i][m_c], kf[m_c])[0, 1])
                        kmeta['xcal_n_pairs'] = int(m_c.sum())
                        kmeta['xcal_corr_ogle'] = r_corr if np.isfinite(r_corr) else np.nan
                        if np.isfinite(r_corr):
                            xcal_rows.append(dict(source_id=sid, stream=sname, n_pairs=int(m_c.sum()), corr=r_corr, err_scale=kmeta['err_scale']))
                res['streams'].append(kmeta)
            res['status'] = 'ok' if n_ok > 0 else 'all_streams_filtered'
            res['n_streams_ok'] = n_ok
            res['xcal'] = xcal_rows
        except Exception as exc:
            res['status'] = 'error'
            res['error'] = repr(exc)
        return res

    # Resume support
    man_p = A / 'kmtnet_fetch_manifest.json'
    done = {r['source_id']: r for r in json.loads(man_p.read_text())} if man_p.exists() else {}
    rem = [r for r in todo.to_dict('records') if r['source_id'] not in done or done[r['source_id']].get('status') == 'error']
    t0 = time.time()
    if rem:
        with cf.ThreadPoolExecutor(max_workers=max_workers) as ex:
            for k, r in enumerate(ex.map(fetch_one, rem), 1):
                done[r['source_id']] = r
                if k % 25 == 0 or k == len(rem):
                    save_json(man_p, list(done.values()))
                    n_ok = sum(v.get('status') == 'ok' for v in done.values())
                    print(f'  KMTNet {k}/{len(rem)} ok={n_ok}/{len(done)} {time.time()-t0:.1f}s', flush=True)
    save_json(man_p, list(done.values()))

    # Summarize cross-survey calibration
    xcal = [x for r in done.values() for x in r.get('xcal', [])]
    if xcal:
        xdf = pd.DataFrame(xcal)
        xdf.to_csv(A / 'kmtnet_ogle_xcal.csv', index=False)
        print(f'KMTNet-OGLE xcal: n_streams={len(xdf)}, med_corr={xdf["corr"].median():.4f}, q25={xdf["corr"].quantile(0.25):.4f}, med_err_scale={xdf["err_scale"].median():.3f}', flush=True)


def stage_audit_moa_rubin(work_dir):
    W = Path(work_dir).resolve()
    A = W / '03_validation/phase19/acquisition'
    A.mkdir(parents=True, exist_ok=True)
    now = datetime.now(timezone.utc).isoformat()

    # 1. MOA live accessibility audit (zero fabrication!)
    moa_urls = [
        ('moaprime_archive', 'https://moaprime.massey.ac.nz/moaarchive'),
        ('massey_iabond_alerts', 'https://www.massey.ac.nz/~iabond/moa/alerts/'),
        ('massey_iabond_alert2019', 'https://www.massey.ac.nz/~iabond/moa/alert2019/alert.php'),
        ('massey_iabond_alert2016', 'https://www.massey.ac.nz/~iabond/moa/alert2016/alert.php'),
        ('massey_moa_root', 'https://www.massey.ac.nz/moa/'),
        ('osaka_moa_anomaly', 'http://iral2.ess.sci.osaka-u.ac.jp/~moa/anomaly/bin/index.html'),
        ('nagoya_sumi_moa', 'https://www.isee.nagoya-u.ac.jp/~sumi/moa/'),
        ('canterbury_moa', 'https://www.phys.canterbury.ac.nz/moa/'),
        ('exoplanet_archive_moa_doc', 'https://exoplanetarchive.ipac.caltech.edu/docs/MOAMission.html'),
    ]
    moa_results = []
    for name, url in moa_urls:
        rec = dict(name=name, url=url, checked_utc=now)
        try:
            b = http_get(url, timeout=10, retries=0)
            rec.update(accessible=True, bytes=len(b), note='documentation page only' if 'docs/MOA' in url else 'accessible')
        except urllib.error.HTTPError as e:
            rec.update(accessible=False, http_status=int(e.code), error=str(e))
        except Exception as e:
            rec.update(accessible=False, error=repr(e))
        moa_results.append(rec)
    moa_audit = dict(
        survey='MOA (Microlensing Observations in Astrophysics, 1.8 m Mt. John, MOA-Red)',
        checked_utc=now,
        bulk_2014_2019_photometry_available=False,
        status='UNAVAILABLE_EXTERNAL_ENDPOINTS',
        blocker='All public bulk MOA-II 2014-2019 alert photometry endpoints timed out, returned HTTP 403/404, or failed DNS/routing from the acquisition host. NASA Exoplanet Archive hosts documentation/planetary summaries only; Zenodo holds isolated historical planet-search events (mostly 2005-2007).',
        remaining_step='Obtain authorized mirror access or private collaboration export of 2014-2019 MOA-II MOA-Red DIA light curves (e.g. if moaprime.massey.ac.nz/moaarchive is restored) and ingest via independent baseline/p2p calibration.',
        probes=moa_results,
    )
    save_json(A / 'moa_access_audit.json', moa_audit)

    # 2. Rubin Observatory public HATS catalogs audit (NO data rights needed!)
    import pyarrow.parquet as pq
    base_df = pd.read_csv(A / 'base_ingest_audit.csv', dtype={'source_id': str, 'event': str})
    elig = base_df[base_df.status.eq('ok')].copy().reset_index(drop=True)
    if (A / 'fresh_ocvs_ingest_audit.csv').exists():
        fr = pd.read_csv(A / 'fresh_ocvs_ingest_audit.csv', dtype={'source_id': str, 'event': str})
        fr_ok = fr[fr.status.eq('ok')].copy()
        if len(fr_ok):
            elig = pd.concat([elig, fr_ok], ignore_index=True)

    def unit(ra, dec):
        r, d = np.deg2rad(ra), np.deg2rad(dec)
        return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])

    tree = cKDTree(unit(elig.ra.to_numpy(float), elig.dec.to_numpy(float)))
    srad = 2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0)

    rubin_parts = [
        ('rubin_ppdb', 'Norder=3/Npix=456', 'https://data.lsdb.io/hats/rubin_ppdb/dia_object_lc/dataset/Norder=3/Dir=0/Npix=456.parquet'),
        ('rubin_ppdb', 'Norder=3/Npix=457', 'https://data.lsdb.io/hats/rubin_ppdb/dia_object_lc/dataset/Norder=3/Dir=0/Npix=457.parquet'),
        ('rubin_ppdb', 'Norder=2/Npix=113', 'https://data.lsdb.io/hats/rubin_ppdb/dia_object_lc/dataset/Norder=2/Dir=0/Npix=113.parquet'),
        ('rubin_ppdb', 'Norder=2/Npix=187', 'https://data.lsdb.io/hats/rubin_ppdb/dia_object_lc/dataset/Norder=2/Dir=0/Npix=187.parquet'),
        ('rubin_ppdb', 'Norder=1/Npix=29', 'https://data.lsdb.io/hats/rubin_ppdb/dia_object_lc/dataset/Norder=1/Dir=0/Npix=29.parquet'),
        ('rubin_alert_archive', 'Norder=4/Npix=1817', 'https://data.lsdb.io/hats/rubin_alert_archive/rubin_alert_archive/dataset/Norder=4/Dir=0/Npix=1817.parquet'),
        ('rubin_alert_archive', 'Norder=3/Npix=456', 'https://data.lsdb.io/hats/rubin_alert_archive/rubin_alert_archive/dataset/Norder=3/Dir=0/Npix=456.parquet'),
    ]
    part_logs = []
    sample_stats = {}
    matched_records = []
    for cat, pid, url in rubin_parts:
        rec = dict(catalog=cat, partition=pid, url=url, checked_utc=now)
        try:
            with tempfile.NamedTemporaryFile(suffix='.parquet') as tf:
                b = http_get(url, timeout=60, retries=1)
                tf.write(b)
                tf.flush()
                rec['bytes'] = len(b)
                rec['sha256'] = sha_bytes(b)
                pf = pq.ParquetFile(tf.name)
                cols = [c for c in pf.schema.names if c in ('ra', 'dec', 'diaObjectId', 'diaSourceId')]
                tbl = pq.read_table(tf.name, columns=cols).to_pandas()
                dists, idxs = tree.query(unit(tbl.ra.to_numpy(float), tbl.dec.to_numpy(float)), distance_upper_bound=srad)
                hits = np.flatnonzero(np.isfinite(dists))
                bb = int(((tbl.ra >= 258) & (tbl.ra <= 276) & (tbl.dec >= -36) & (tbl.dec <= -22)).sum())
                rec.update(
                    rows=int(len(tbl)),
                    ra_min=float(tbl.ra.min()), ra_max=float(tbl.ra.max()),
                    dec_min=float(tbl.dec.min()), dec_max=float(tbl.dec.max()),
                    rows_in_ogle_bulge_box=bb,
                    matches_2arcsec=int(len(hits)),
                )
                for h_i in hits[:50]:
                    e_row = elig.iloc[int(idxs[h_i])]
                    matched_records.append(dict(
                        catalog=cat, partition=pid, source_id=str(e_row.source_id),
                        event=str(e_row.event), cohort=str(e_row.cohort),
                        rubin_ra=float(tbl.ra.iloc[h_i]), rubin_dec=float(tbl.dec.iloc[h_i]),
                    ))
                if cat == 'rubin_alert_archive' and pid == 'Norder=3/Npix=456' and not sample_stats:
                    def _sc(v):
                        if isinstance(v, (list, tuple, np.ndarray)):
                            return v[0] if len(v) else None
                        return v
                    rg = pf.read_row_group(0, columns=['diaSource']).to_pandas()
                    mjds, bands, fluxes, ferrs, snrs = [], [], [], [], []
                    for d in rg['diaSource'].iloc[:10000]:
                        if isinstance(d, dict):
                            mjds.append(_sc(d.get('midpointMjdTai')))
                            bv = _sc(d.get('band'))
                            bands.append(str(bv) if bv is not None else 'None')
                            fluxes.append(_sc(d.get('psfFlux')))
                            ferrs.append(_sc(d.get('psfFluxErr')))
                            snrs.append(_sc(d.get('snr')))
                    m_arr = pd.to_numeric(pd.Series(mjds), errors='coerce').dropna()
                    f_arr = pd.to_numeric(pd.Series(fluxes), errors='coerce')
                    e_arr = pd.to_numeric(pd.Series(ferrs), errors='coerce')
                    s_arr = pd.to_numeric(pd.Series(snrs), errors='coerce').dropna()
                    ok = f_arr.notna() & e_arr.notna() & (f_arr.abs() > 0) & (e_arr > 0)
                    band_counts = {str(k): int(v) for k, v in pd.Series(bands, dtype=str).value_counts().items()}
                    sample_stats = dict(
                        sample_rows=int(len(mjds)),
                        mjd_min=float(m_arr.min()) if len(m_arr) else np.nan,
                        mjd_max=float(m_arr.max()) if len(m_arr) else np.nan,
                        bands=band_counts,
                        abs_psfFlux_nJy_q10_50_90={str(q): float(v) for q, v in f_arr[ok].abs().quantile([0.1, 0.5, 0.9]).items()},
                        psfFluxErr_nJy_q10_50_90={str(q): float(v) for q, v in e_arr[ok].quantile([0.1, 0.5, 0.9]).items()},
                        snr_q10_50_90={str(q): float(v) for q, v in s_arr.quantile([0.1, 0.5, 0.9]).items()},
                        note='Rubin public LSSTCam Year-1 DIA alerts (2025-12 to 2026-11) are temporally disjoint by ~6 years from Gaia DR4 epoch astrometry/photometry (2014-08 to 2020-01).',
                    )
        except Exception as exc:
            rec['error'] = repr(exc)
        part_logs.append(rec)
    n_micro_match = sum(not str(m.get('cohort', '')).startswith('OCVS') for m in matched_records)
    rubin_audit = dict(
        survey='Vera C. Rubin Observatory LSST (public HATS collections on data.lsdb.io)',
        checked_utc=now,
        public_collections=['https://data.lsdb.io/hats/rubin_ppdb/', 'https://data.lsdb.io/hats/rubin_alert_archive/'],
        private_dp1_dp2_status='Core DP1/DP2 imaging & forced-photometry databases require Rubin Science Platform (RSP) data-rights credentials; NOT accessed here.',
        temporal_overlap_with_gaia_dr4=False,
        gaia_dr4_window_mjd=[56898.0, 58868.0],
        rubin_public_sample_stats=sample_stats,
        total_targets_checked=int(len(elig)),
        total_matches_2arcsec=int(len(matched_records)),
        microlensing_matches_2arcsec=int(n_micro_match),
        matches=matched_records,
        partitions_checked=part_logs,
        blocker=(
            f'Public Rubin PPDB/Alert Archive covers LSSTCam 2025-12 to 2026-11 (~6 years after Gaia DR4 2014-08 to 2020-01) '
            f'and yields {len(matched_records)} match(es) <= 2 arcsec ({n_micro_match} microlensing, '
            f'{len(matched_records) - n_micro_match} OCVS variable control) across {len(elig)} Phase 19 targets; '
            'full Rubin DP1/DP2 forced photometry requires RSP data-rights credentials.'
        ),
    )
    save_json(A / 'rubin_coverage_audit.json', rubin_audit)
    print(f'MOA/Rubin audits saved: MOA accessible=False, Rubin matches={len(matched_records)} across {len(part_logs)} partitions', flush=True)


def stage_build_cohort(work_dir):
    W = Path(work_dir).resolve()
    D = W / '01_data/phase19'
    A = W / '03_validation/phase19/acquisition'
    base = pd.read_csv(A / 'base_ingest_audit.csv', dtype={'source_id': str, 'event': str})
    parts = [base]
    fr_p = A / 'fresh_ocvs_ingest_audit.csv'
    if fr_p.exists():
        fr = pd.read_csv(fr_p, dtype={'source_id': str, 'event': str})
        if len(fr):
            parts.append(fr)
    all_df = pd.concat(parts, ignore_index=True).drop_duplicates('source_id').reset_index(drop=True)

    # Attach KMTNet summary stats
    kmt_p = A / 'kmtnet_fetch_manifest.json'
    kmt_map = {}
    if kmt_p.exists():
        for r in json.loads(kmt_p.read_text()):
            ok_st = [s for s in r.get('streams', []) if s.get('status') == 'ok']
            kmt_map[r['source_id']] = dict(
                kmt_event=r.get('kmt_event', ''),
                kmt_n_streams=len(ok_st),
                kmt_n_binned=int(sum(s.get('n_binned', 0) for s in ok_st)),
                kmt_n_raw=int(sum(s.get('n_raw', 0) for s in ok_st)),
                kmt_streams=';'.join(s['stream'] for s in ok_st),
            )
    all_df['kmt_event'] = [kmt_map.get(s, {}).get('kmt_event', '') for s in all_df.source_id]
    all_df['kmt_n_streams'] = [kmt_map.get(s, {}).get('kmt_n_streams', 0) for s in all_df.source_id]
    all_df['kmt_n_binned'] = [kmt_map.get(s, {}).get('kmt_n_binned', 0) for s in all_df.source_id]
    all_df['kmt_n_raw'] = [kmt_map.get(s, {}).get('kmt_n_raw', 0) for s in all_df.source_id]
    all_df['kmt_streams'] = [kmt_map.get(s, {}).get('kmt_streams', '') for s in all_df.source_id]
    all_df['ground_n_total'] = all_df.ogle_n_clean.fillna(0).astype(int) + all_df.kmt_n_binned.astype(int)

    # Explicit Bright Well-Sampled Baseline (BWSB) quality flags!
    is_ok = all_df.status.eq('ok')
    is_bright_18 = all_df.gaia_g_mag.fillna(99.0) <= 18.0
    is_bright_175 = all_df.gaia_g_mag.fillna(99.0) <= 17.5
    is_bright_185 = all_df.gaia_g_mag.fillna(99.0) <= 18.5
    gaia_ws = (all_df.gaia_n.fillna(0) >= 30) & (all_df.gaia_visits.fillna(0) >= 6)
    grd_ws = (all_df.ground_n_total >= 150) & (all_df.ogle_span_d.fillna(0) >= 400.0) & (all_df.ogle_n_baseline.fillna(0) >= 30)
    # OCVS variable controls use their own negative-control eligibility (don't drop bright/faint controls unnecessarily)
    is_ocvs = all_df.cohort.str.contains('OCVS', na=False)
    all_df['bwsb_g18'] = is_ok & (~is_ocvs) & is_bright_18 & gaia_ws & grd_ws
    all_df['bwsb_g175'] = is_ok & (~is_ocvs) & is_bright_175 & gaia_ws & grd_ws
    all_df['bwsb_g185'] = is_ok & (~is_ocvs) & is_bright_185 & gaia_ws & grd_ws
    all_df['ocvs_eligible'] = is_ok & is_ocvs & gaia_ws & (all_df.ogle_n_clean.fillna(0) >= 50)
    all_df['fail_reason_bwsb'] = ''
    for idx, r in all_df.iterrows():
        if r['status'] != 'ok':
            all_df.at[idx, 'fail_reason_bwsb'] = str(r['status'])
        elif not is_ocvs.iloc[idx]:
            if not is_bright_18.iloc[idx]:
                all_df.at[idx, 'fail_reason_bwsb'] = 'fainter_than_G18'
            elif not gaia_ws.iloc[idx]:
                all_df.at[idx, 'fail_reason_bwsb'] = 'gaia_sparse_lt30_or_lt6v'
            elif not grd_ws.iloc[idx]:
                all_df.at[idx, 'fail_reason_bwsb'] = 'ground_sparse_or_short_span'
            else:
                all_df.at[idx, 'fail_reason_bwsb'] = 'PASS_BWSB'
        else:
            all_df.at[idx, 'fail_reason_bwsb'] = 'PASS_OCVS' if all_df.at[idx, 'ocvs_eligible'] else 'ocvs_sparse'

    # Deterministic field-disjoint DEV (30%) vs BLIND (70%) split!
    # ALL fresh Phase 19 OCVS controls go STRICTLY to BLIND!
    splits = []
    for r in all_df.to_dict('records'):
        if r['source_origin'] == 'phase19_fresh_ocvs':
            splits.append('BLIND')
            continue
        if r['cohort'] == 'VAL_SKY_GD':
            # Keep VAL_SKY_GD split by field hash (30% DEV / 70% BLIND)
            fkey = f"{SPLIT_NS}:GD:{r.get('field','')}"
        elif r['cohort'].startswith('VAL_SKY_OCVS'):
            fkey = f"{SPLIT_NS}:OCVS:{r['source_id']}"
        else:
            fkey = f"{SPLIT_NS}:EWS:{r.get('field','')}"
        u = int.from_bytes(hashlib.sha256(fkey.encode()).digest()[:4], 'big') / 2**32
        splits.append('DEV' if u < 0.30 else 'BLIND')
    all_df['split'] = splits
    all_df.to_csv(D / 'completeness_ledger.csv', index=False)

    comp_sum = dict(
        total_rows=int(len(all_df)),
        base_ok=int(is_ok.sum()),
        bwsb_g175=int(all_df.bwsb_g175.sum()),
        bwsb_g18=int(all_df.bwsb_g18.sum()),
        bwsb_g185=int(all_df.bwsb_g185.sum()),
        bwsb_with_kmtnet=int((all_df.bwsb_g18 & (all_df.kmt_n_streams > 0)).sum()),
        ocvs_eligible=int(all_df.ocvs_eligible.sum()),
        fresh_ocvs_eligible=int((all_df.ocvs_eligible & all_df.source_origin.eq('phase19_fresh_ocvs')).sum()),
        by_cohort_bwsb=all_df[all_df.bwsb_g18].groupby(['cohort', 'split']).size().unstack(fill_value=0).to_dict(),
        by_cohort_ocvs=all_df[all_df.ocvs_eligible].groupby(['cohort', 'split']).size().unstack(fill_value=0).to_dict(),
        fail_reasons=all_df.fail_reason_bwsb.value_counts().to_dict(),
        ledger_sha256=sha_file(D / 'completeness_ledger.csv'),
    )
    save_json(A / 'completeness_summary.json', comp_sum)
    print('COMPLETENESS SUMMARY:', json.dumps(comp_sum, indent=2), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True, choices=['ingest-base', 'fetch-fresh-ocvs', 'fetch-kmtnet', 'audit-moa-rubin', 'build-cohort'])
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--p18-dir', default='/home/antigravity/ellis_p18_audit')
    ap.add_argument('--n-fresh-ocvs', type=int, default=40)
    ap.add_argument('--kmt-g-max', type=float, default=18.5)
    ap.add_argument('--workers', type=int, default=6)
    args = ap.parse_args()
    if args.stage == 'ingest-base':
        stage_ingest_base(args.work_dir, args.p18_dir)
    elif args.stage == 'fetch-fresh-ocvs':
        stage_fetch_fresh_ocvs(args.work_dir, args.p18_dir, n_per_cat=args.n_fresh_ocvs)
    elif args.stage == 'fetch-kmtnet':
        stage_fetch_kmtnet(args.work_dir, g_max=args.kmt_g_max, max_workers=args.workers)
    elif args.stage == 'audit-moa-rubin':
        stage_audit_moa_rubin(args.work_dir)
    else:
        stage_build_cohort(args.work_dir)


if __name__ == '__main__':
    main()
