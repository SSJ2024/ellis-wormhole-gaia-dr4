"""Phase 33 Stage B: Signal-blind ZTF DR (zg/zr/zi) + Gaia DR4 (v5 CCD guard) WINDOWS_99 cadence audit.

STRICT SIGNAL SEALING:
  - Raw Gaia DR4 CSVs archived under raw_gaia/ with SHA-256 receipts; parser reads ONLY
    AA_SAFE / PP_SAFE columns (centroid_pos_al and g_flux are NEVER parsed).
  - Raw ZTF DR nph_light_curves CSVs archived under raw_ztf/ with SHA-256 receipts; parser reads ONLY
    SAFE_ZTF_COLS (mag is NEVER parsed).
  - Single richest clean ZTF oid per (source_id, filtercode) within 1.0" median separation of Gaia DR4
    (and Stage A already enforces n_nbr_2as == 0) so zeropoints from overlapping ZTF fields are NEVER mixed.
  - Unchanged cadence rules: ZTF single-band unmixed 12/3/3/10 (zg/zr/zi evaluated separately;
    every qualifying band emitted!) + Gaia DR4 v5 6/2/2/10.
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import math
import pathlib
import statistics
import sys
import time
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase25_cadence as c
import phase25_metadata as p
import phase28_stage_a as A28
import phase28_stage_b as B28
import phase30_detector as D30
import phase30_stage_b as B30
import phase32_stage_a as A32
import phase33_transport as T33
import phase33_ztf_bulk as Z33
import phase33_stage_a as A33
import phase33_receipts as V33

ZTF_BASE = 'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'
ZTF_RADIUS_DEG = 2.0 / 3600.0
ZTF_BAD_CATFLAGS_MASK = 32768
ZTF_BANDS = ('zg', 'zr', 'zi')
GAIA_DR4_TMAX_TCB = 3576.0

AA_SAFE = B30.AA_SAFE
PP_SAFE = B30.PP_SAFE
SAFE_ZTF_COLS = ('oid', 'expid', 'hjd', 'mjd', 'magerr', 'catflags', 'filtercode', 'ra', 'dec', 'limitmag')
assert 'centroid_pos_al' not in AA_SAFE and 'g_flux' not in PP_SAFE and 'g_flux_mag' not in PP_SAFE
assert 'mag' not in SAFE_ZTF_COLS and 'flux' not in SAFE_ZTF_COLS


def ztf_url(ra: float, dec: float) -> str:
    return (
        f'{ZTF_BASE}?POS=CIRCLE+{ra:.8f}+{dec:.8f}+{ZTF_RADIUS_DEG:.8f}'
        f'&BAD_CATFLAGS_MASK={ZTF_BAD_CATFLAGS_MASK}&FORMAT=CSV'
    )


def fetch_ztf_raw(raw_z: A28.RawP28, field: str, sid: str, ra: float, dec: float) -> tuple[list[dict[str, str]], str]:
    url = ztf_url(ra, dec)
    key = f'{field}_{sid}_ztf'
    last_info: dict = {}
    for attempt in range(4):
        k = key if attempt == 0 else f'{key}_r{attempt}'
        b, r = raw_z.get(k, url, timeout=90)
        last_info = r
        if r.get('http') == 200 and not r.get('error'):
            text = b.decode('utf-8-sig', 'replace')
            lines = [ln for ln in text.splitlines() if ln and not ln.startswith('#')]
            if not lines:
                return [], 'EMPTY_RESPONSE'
            header = [h.strip() for h in lines[0].split(',')]
            if any(col not in header for col in SAFE_ZTF_COLS):
                if raw_z.offline:
                    return [], f'MISSING_COLS:{",".join(col for col in SAFE_ZTF_COLS if col not in header)}'
            else:
                idx = {col: header.index(col) for col in SAFE_ZTF_COLS}
                rows: list[dict[str, str]] = []
                for vals in csv.reader(lines[1:]):
                    if len(vals) < len(header):
                        continue
                    rows.append({col: vals[i].strip() for col, i in idx.items()})
                return rows, 'OK'
        if raw_z.offline:
            if not (raw_z.path / f'{key}_r{attempt + 1}.response').exists():
                break
        elif attempt < 3:
            time.sleep(2.0 * (attempt + 1))
    return [], f'HTTP_{last_info.get("http")}_{last_info.get("error", "")}'


def select_primary_ztf_oids(
    ztf_rows: list[dict[str, str]],
    gaia_ra: float,
    gaia_dec: float,
    max_match_as: float = 1.0,
) -> tuple[dict[str, dict], list[dict]]:
    """Signal-blind clean filtering and single richest oid selection per (source_id, filtercode).

    Never parses or inspects `mag`. Rejects any oid whose median position exceeds `max_match_as`
    arcseconds from Gaia DR4, and selects the single oid with the most clean epochs per band
    (tie-break: smallest numeric oid) to avoid mixing zeropoints across overlapping ZTF fields.
    """
    by_band_oid: dict[str, dict[str, list[dict]]] = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in ztf_rows:
        filt = r['filtercode']
        if filt not in ZTF_BANDS:
            continue
        try:
            cf = int(float(r['catflags']))
            mjd = float(r['mjd'])
            me = float(r['magerr'])
            zra = float(r['ra'])
            zdec = float(r['dec'])
        except (ValueError, TypeError):
            continue
        if cf != 0:
            continue
        if not (math.isfinite(mjd) and math.isfinite(me) and math.isfinite(zra) and math.isfinite(zdec)):
            continue
        if not (0.0 < me < 1.0):
            continue
        sep_as = p.ssep(gaia_ra, gaia_dec, zra, zdec) * 3600.0
        if sep_as > 2.0:
            continue
        by_band_oid[filt][r['oid']].append({
            'oid': r['oid'],
            'band': filt,
            'mjd': mjd,
            'mag_err': me,
            'ra': zra,
            'dec': zdec,
            'sep_as': sep_as,
            'limitmag': r['limitmag'],
        })

    selected: dict[str, dict] = {}
    all_clean_rows: list[dict] = []
    for filt in ZTF_BANDS:
        candidates = []
        for oid, ep_list in by_band_oid.get(filt, {}).items():
            med_ra = statistics.median(e['ra'] for e in ep_list)
            med_dec = statistics.median(e['dec'] for e in ep_list)
            med_sep_as = p.ssep(gaia_ra, gaia_dec, med_ra, med_dec) * 3600.0
            if med_sep_as <= max_match_as:
                # Sort by clean count desc, then smallest numeric oid
                oid_key = int(oid) if oid.isdigit() else 10**30
                candidates.append((len(ep_list), -oid_key, oid, med_sep_as, ep_list))
        if not candidates:
            continue
        candidates.sort(key=lambda t: (t[0], t[1]), reverse=True)
        _, _, best_oid, best_sep, best_eps = candidates[0]
        # Deduplicate exact timestamp keeping smallest mag_err
        by_mjd: dict[float, dict] = {}
        for e in best_eps:
            prev = by_mjd.get(e['mjd'])
            if prev is None or e['mag_err'] < prev['mag_err']:
                by_mjd[e['mjd']] = e
        dedup_eps = sorted(by_mjd.values(), key=lambda e: e['mjd'])
        selected[filt] = {
            'oid': best_oid,
            'n_oids_matched_1as': len(candidates),
            'n_oids_total_2as': len(by_band_oid.get(filt, {})),
            'med_sep_as': round(best_sep, 4),
            'n_clean_epochs': len(dedup_eps),
            'n_clean_nights': c.n_days([e['mjd'] for e in dedup_eps]),
            'n_pre_dr4_epochs': sum((e['mjd'] - 55197.0) <= GAIA_DR4_TMAX_TCB for e in dedup_eps),
            'n_pre_dr4_nights': c.n_days([e['mjd'] for e in dedup_eps if (e['mjd'] - 55197.0) <= GAIA_DR4_TMAX_TCB]),
            'epochs': dedup_eps,
        }
        all_clean_rows.extend(dedup_eps)
    return selected, all_clean_rows


def run(
    out_dir: str | pathlib.Path,
    offline: bool = False,
    gaia_workers: int = 4,
    ztf_workers: int = 4,
    receipts_only: bool = False,
) -> dict:
    out_path = pathlib.Path(out_dir)
    B28.verify_sha_lock(out_path, 'STAGE_A_LOCK.sha256')
    with (out_path / 'cohort_lock.csv').open() as fh:
        cohort = list(csv.DictReader(fh))
    assert len(cohort)>0 and len({r["gaia_source_id"] for r in cohort})==len(cohort)
    assert not {r["gaia_source_id"] for r in cohort} & A33.exclusions()
    if receipts_only:
        receipt_lock = json.loads((out_path/'TRANSPORT_COMPLETE.json').read_text())
        assert receipt_lock.get('complete') is True
        assert receipt_lock['attempted_source_ids'] == [m['gaia_source_id'] for m in cohort]
        V33.inventory(out_path)
    else:
        with ThreadPoolExecutor(max_workers=2) as io:
            a=io.submit(T33.retrieve,out_path,cohort,offline,gaia_workers)
            z=io.submit(Z33.retrieve,out_path,cohort,offline,ztf_workers)
            a.result();z.result()

    raw_g = A28.RawP28(out_path / 'raw_gaia', offline=offline)
    raw_z = A28.RawP28(out_path / 'raw_ztf', offline=offline)

    def fetch_g(meta: dict) -> tuple[str, str, list[dict], int, int, int]:
        sid = meta['gaia_source_id']
        field = meta['field']
        a_rows, sa = T33.read_source(raw_g, field, sid, 'EPOCH_ASTROMETRY', AA_SAFE)
        g_rows, sg = T33.read_source(raw_g, field, sid, 'EPOCH_PHOTOMETRY', PP_SAFE)
        if sa != 'OK' or sg != 'OK':
            return sid, f'GAIA_ERR:{sa}|{sg}', [], 0, 0, 0
        try:
            transits, n_al, n_gp, n_drop = D30.gaia_transits_v5(a_rows, g_rows, sid)
            return sid, 'OK', transits, n_al, n_gp, n_drop
        except (ValueError, TypeError, KeyError, ZeroDivisionError) as exc:
            return sid, f'PARSE_ERR:{exc}', [], 0, 0, 0

    print(f'[STAGE-B] Fetching/loading Gaia DR4 v5 epoch receipts ({len(cohort)} stars, workers={gaia_workers})...', flush=True)
    gaia_res: dict[str, tuple[str, list[dict], int, int, int]] = {}
    with ThreadPoolExecutor(max_workers=gaia_workers) as ex:
        for i, (sid, st, tr, n_al, n_gp, n_drop) in enumerate(ex.map(fetch_g, cohort), 1):
            gaia_res[sid] = (st, tr, n_al, n_gp, n_drop)
            if i % 40 == 0 or i == len(cohort):
                print(f'  Gaia {i}/{len(cohort)} done', flush=True)

    def fetch_z(meta: dict) -> tuple[str, str, dict[str, dict], list[dict]]:
        sid = meta['gaia_source_id']
        field = meta['field']
        ra = float(meta['gaia_ra'])
        dec = float(meta['gaia_dec'])
        rows, st = Z33.read_source(raw_z, meta)
        if st != 'OK':
            return sid, st, {}, []
        sel, clean_rows = select_primary_ztf_oids(rows, ra, dec)
        match_st = 'OK' if sel else 'NO_CLEAN_ZTF_OID'
        return sid, match_st, sel, clean_rows

    print(f'[STAGE-B] Fetching/loading ZTF DR light-curve receipts ({len(cohort)} stars, workers={ztf_workers})...', flush=True)
    ztf_res: dict[str, tuple[str, dict[str, dict], list[dict]]] = {}
    with ThreadPoolExecutor(max_workers=ztf_workers) as ex:
        for i, (sid, st, sel, clean_rows) in enumerate(ex.map(fetch_z, cohort), 1):
            ztf_res[sid] = (st, sel, clean_rows)
            if i % 40 == 0 or i == len(cohort):
                print(f'  ZTF {i}/{len(cohort)} done', flush=True)

    # Emit signal-blind tables
    gaia_transit_rows: list[dict] = []
    ztf_time_rows: list[dict] = []
    source_rows: list[dict] = []
    jw_rows: list[dict] = []
    j_qual_win: list[dict] = []
    j_qual_wb: list[dict] = []
    seen_pairs: dict[tuple[str, str], dict] = {}

    for meta in cohort:
        sid = meta['gaia_source_id']
        field = meta['field']
        f16 = float(meta['f_frac_16as'])
        assert f16 >= 0.80
        g_st, gt, n_al, n_gp, n_drop = gaia_res[sid]
        z_st, z_sel, z_clean = ztf_res[sid]
        g_ok = g_st == 'OK'
        z_ok = z_st == 'OK'

        gaia_transit_rows.extend(gt)
        for e in z_clean:
            ztf_time_rows.append({
                'field': field,
                'gaia_source_id': sid,
                'oid': e['oid'],
                'band': e['band'],
                'mjd': f'{e["mjd"]:.8f}',
                'mag_err': f'{e["mag_err"]:.6f}',
                'limitmag': e['limitmag'],
                'sep_as': f'{e["sep_as"]:.4f}',
            })

        band_times = {b: [e['mjd'] for e in z_sel[b]['epochs']] for b in z_sel}
        band_pre_dr4 = {
            b: [e['mjd'] for e in z_sel[b]['epochs'] if (e['mjd'] - 55197.0) <= GAIA_DR4_TMAX_TCB]
            for b in z_sel
        }
        band_eps = {b: z_sel[b]['epochs'] for b in z_sel}

        gaia_rich_w = 0
        opt_any_w = 0
        j_pri_w = 0
        j_by_b = {b: 0 for b in ZTF_BANDS}

        for t0, te in A32.WINDOWS_99:
            gw = (
                c.g_window(gt, t0, te)
                if g_ok
                else {
                    'al_inside': '', 'al_before': '', 'al_after': '', 'al_outside': '',
                    'al_scan_diverse': '', 'al_median_sigma_mas': '', 'g_inside': '', 'gaia_rich': 'UNKNOWN',
                }
            )
            if gw['gaia_rich'] is True:
                gaia_rich_w += 1

            b_rich: dict[str, bool | str] = {}
            b_inside: dict[str, int | str] = {}
            b_pre_out: dict[str, int | str] = {}
            b_med_me: dict[str, str] = {}
            for b in ZTF_BANDS:
                if z_ok and b in band_times:
                    wb_res = c.independent_window(band_times[b], t0, te)
                    wb_pre = c.independent_window(band_pre_dr4[b], t0, te)
                    b_rich[b] = bool(wb_res['independent_rich'])
                    b_inside[b] = wb_res['inside_nights']
                    b_pre_out[b] = wb_pre['outside_nights']
                    me_in = [e['mag_err'] for e in band_eps[b] if abs((e['mjd'] - 55197.0) - t0) <= te]
                    b_med_me[b] = f'{statistics.median(me_in):.5f}' if me_in else ''
                else:
                    b_rich[b] = False if z_ok else 'UNKNOWN'
                    b_inside[b] = 0 if z_ok else ''
                    b_pre_out[b] = 0 if z_ok else ''
                    b_med_me[b] = ''

            any_rich: bool | str = (
                any(b_rich[b] is True for b in ZTF_BANDS) if z_ok else 'UNKNOWN'
            )
            j_band: dict[str, bool | str] = {}
            for b in ZTF_BANDS:
                if g_ok and z_ok:
                    j_band[b] = bool(b_rich[b] is True and gw['gaia_rich'] is True)
                else:
                    j_band[b] = 'UNKNOWN'
            j_pri: bool | str = (
                any(j_band[b] is True for b in ZTF_BANDS) if (g_ok and z_ok) else 'UNKNOWN'
            )

            if any_rich is True:
                opt_any_w += 1
            if j_pri is True:
                j_pri_w += 1
            for b in ZTF_BANDS:
                if j_band[b] is True:
                    j_by_b[b] += 1

            jw_rows.append({
                'field': field,
                'gaia_source_id': sid,
                'gaia_g_mag': meta['gaia_g_mag'],
                'f_frac_16as': meta['f_frac_16as'],
                'f_frac_4as': meta['f_frac_4as'],
                'gaia_ruwe': meta['gaia_ruwe'],
                'nss_multiplicity_flag': meta['nss_multiplicity_flag'],
                't0_tcb': t0,
                'tE_days': te,
                'gaia_status': g_st,
                'ztf_status': z_st,
                'zg_inside': b_inside['zg'],
                'zg_rich': b_rich['zg'],
                'zg_pre_dr4_outside': b_pre_out['zg'],
                'zg_med_mag_err': b_med_me['zg'],
                'zr_inside': b_inside['zr'],
                'zr_rich': b_rich['zr'],
                'zr_pre_dr4_outside': b_pre_out['zr'],
                'zr_med_mag_err': b_med_me['zr'],
                'zi_inside': b_inside['zi'],
                'zi_rich': b_rich['zi'],
                'zi_pre_dr4_outside': b_pre_out['zi'],
                'zi_med_mag_err': b_med_me['zi'],
                'any_single_band_rich': any_rich,
                'al_inside': gw['al_inside'],
                'al_before': gw['al_before'],
                'al_after': gw['al_after'],
                'al_outside': gw['al_outside'],
                'al_scan_diverse': gw['al_scan_diverse'],
                'al_median_sigma_mas': gw['al_median_sigma_mas'],
                'g_gaia_inside': gw['g_inside'],
                'gaia_rich': gw['gaia_rich'],
                'joint_rich_zg': j_band['zg'],
                'joint_rich_zr': j_band['zr'],
                'joint_rich_zi': j_band['zi'],
                'joint_rich_primary': j_pri,
            })

            if j_pri is True:
                qual_bands = [b for b in ZTF_BANDS if j_band[b] is True]
                j_qual_win.append({
                    'field': field,
                    'gaia_source_id': sid,
                    'gaia_g_mag': meta['gaia_g_mag'],
                    'f_frac_16as': meta['f_frac_16as'],
                    'f_frac_4as': meta['f_frac_4as'],
                    'gaia_ruwe': meta['gaia_ruwe'],
                    'nss_multiplicity_flag': meta['nss_multiplicity_flag'],
                    't0_tcb': t0,
                    'tE_days': te,
                    'qual_bands': ';'.join(qual_bands),
                    'n_qual_bands': len(qual_bands),
                    'al_inside': gw['al_inside'],
                    'al_outside': gw['al_outside'],
                    'al_median_sigma_mas': gw['al_median_sigma_mas'],
                })
                for b in qual_bands:
                    oid = z_sel[b]['oid']
                    j_qual_wb.append({
                        'field': field,
                        'gaia_source_id': sid,
                        'ztf_oid': oid,
                        'band': b,
                        'gaia_g_mag': meta['gaia_g_mag'],
                        'f_frac_16as': meta['f_frac_16as'],
                        'f_frac_4as': meta['f_frac_4as'],
                        'gaia_ruwe': meta['gaia_ruwe'],
                        'nss_multiplicity_flag': meta['nss_multiplicity_flag'],
                        't0_tcb': t0,
                        'tE_days': te,
                        'pre_dr4_outside_nights': b_pre_out[b],
                        'med_mag_err': b_med_me[b],
                        'al_inside': gw['al_inside'],
                        'al_outside': gw['al_outside'],
                        'al_median_sigma_mas': gw['al_median_sigma_mas'],
                    })
                    key = (sid, b)
                    if key not in seen_pairs:
                        seen_pairs[key] = {
                            'field': field,
                            'gaia_source_id': sid,
                            'ztf_oid': oid,
                            'band': b,
                            'gaia_g_mag': meta['gaia_g_mag'],
                            'f_frac_16as': meta['f_frac_16as'],
                            'f_frac_4as': meta['f_frac_4as'],
                            'gaia_ruwe': meta['gaia_ruwe'],
                            'gaia_aen_mas': meta['gaia_aen_mas'],
                            'nss_number_of_pairs': meta['nss_number_of_pairs'],
                            'nss_multiplicity_flag': meta['nss_multiplicity_flag'],
                            'n_qual_windows': 0,
                            'best_t0_tcb': t0,
                            'best_tE_days': te,
                            'best_al_outside': int(gw['al_outside']),
                            'n_clean_epochs': z_sel[b]['n_clean_epochs'],
                            'n_pre_dr4_nights': z_sel[b]['n_pre_dr4_nights'],
                            'med_sep_as': z_sel[b]['med_sep_as'],
                        }
                    seen_pairs[key]['n_qual_windows'] += 1
                    cand_rank = (te, int(gw['al_outside']), -t0)
                    best_rank = (seen_pairs[key]['best_tE_days'], seen_pairs[key]['best_al_outside'], -seen_pairs[key]['best_t0_tcb'])
                    if cand_rank > best_rank:
                        seen_pairs[key]['best_t0_tcb'] = t0
                        seen_pairs[key]['best_tE_days'] = te
                        seen_pairs[key]['best_al_outside'] = int(gw['al_outside'])

        source_rows.append({
            'field': field,
            'gaia_source_id': sid,
            'gaia_g_mag': meta['gaia_g_mag'],
            'f_frac_16as': meta['f_frac_16as'],
            'f_frac_4as': meta['f_frac_4as'],
            'gaia_ruwe': meta['gaia_ruwe'],
            'nss_multiplicity_flag': meta['nss_multiplicity_flag'],
            'gaia_status': g_st,
            'gaia_paired_transits_v5': len(gt),
            'gaia_al_clean_v5': n_al,
            'gaia_g_clean': n_gp,
            'gaia_dropped_v5': n_drop,
            'ztf_status': z_st,
            'zg_oid': z_sel['zg']['oid'] if 'zg' in z_sel else '',
            'zg_clean_epochs': z_sel['zg']['n_clean_epochs'] if 'zg' in z_sel else 0,
            'zg_pre_dr4_nights': z_sel['zg']['n_pre_dr4_nights'] if 'zg' in z_sel else 0,
            'zg_oids_1as': z_sel['zg']['n_oids_matched_1as'] if 'zg' in z_sel else 0,
            'zr_oid': z_sel['zr']['oid'] if 'zr' in z_sel else '',
            'zr_clean_epochs': z_sel['zr']['n_clean_epochs'] if 'zr' in z_sel else 0,
            'zr_pre_dr4_nights': z_sel['zr']['n_pre_dr4_nights'] if 'zr' in z_sel else 0,
            'zr_oids_1as': z_sel['zr']['n_oids_matched_1as'] if 'zr' in z_sel else 0,
            'zi_oid': z_sel['zi']['oid'] if 'zi' in z_sel else '',
            'zi_clean_epochs': z_sel['zi']['n_clean_epochs'] if 'zi' in z_sel else 0,
            'zi_pre_dr4_nights': z_sel['zi']['n_pre_dr4_nights'] if 'zi' in z_sel else 0,
            'gaia_rich_windows': gaia_rich_w,
            'ztf_any_rich_windows': opt_any_w,
            'joint_rich_windows_primary': j_pri_w,
            'joint_rich_zg': j_by_b['zg'],
            'joint_rich_zr': j_by_b['zr'],
            'joint_rich_zi': j_by_b['zi'],
            'qualified_any_band': j_pri_w > 0,
        })

    pair_rows = sorted(seen_pairs.values(), key=lambda r: (r['field'], r['gaia_source_id'], r['band']))
    p.csv_write(out_path / 'gaia_transits.csv', gaia_transit_rows, list(gaia_transit_rows[0].keys()) if gaia_transit_rows else [])
    p.csv_write(out_path / 'ztf_sources.csv', source_rows, list(source_rows[0].keys()))
    p.csv_write(out_path / 'ztf_times.csv', ztf_time_rows, list(ztf_time_rows[0].keys()) if ztf_time_rows else [])
    p.csv_write(out_path / 'joint_windows.csv', jw_rows, list(jw_rows[0].keys()))
    p.csv_write(out_path / 'joint_qualified_windows.csv', j_qual_win, list(j_qual_win[0].keys()) if j_qual_win else ['field', 'gaia_source_id'])
    p.csv_write(out_path / 'joint_qualified_window_bands.csv', j_qual_wb, list(j_qual_wb[0].keys()) if j_qual_wb else ['field', 'gaia_source_id'])
    p.csv_write(out_path / 'qualified_star_bands.csv', pair_rows, list(pair_rows[0].keys()) if pair_rows else ['field', 'gaia_source_id'])

    by_field = {}
    for f in sorted({r['field'] for r in cohort}):
        sub_s = [r for r in source_rows if r['field'] == f]
        sub_wb = [r for r in j_qual_wb if r['field'] == f]
        sub_p = [r for r in pair_rows if r['field'] == f]
        by_field[f] = {
            'enrolled': len(sub_s),
            'gaia_ok': sum(r['gaia_status'] == 'OK' for r in sub_s),
            'ztf_ok': sum(r['ztf_status'] == 'OK' for r in sub_s),
            'qualified_stars': sum(bool(r['qualified_any_band']) for r in sub_s),
            'window_bands': dict(collections.Counter(r['band'] for r in sub_wb)),
            'star_bands': dict(collections.Counter(r['band'] for r in sub_p)),
        }

    qual_stars = sorted({r['gaia_source_id'] for r in pair_rows})
    t0_counts = collections.Counter(r['t0_tcb'] for r in j_qual_win)
    te_counts = collections.Counter(r['tE_days'] for r in j_qual_win)
    wb_band_counts = collections.Counter(r['band'] for r in j_qual_wb)
    sb_band_counts = collections.Counter(r['band'] for r in pair_rows)
    pre_dr4_out_ok = sum(int(r['pre_dr4_outside_nights']) >= 10 for r in j_qual_wb)

    summary = {
        'enrolled_stars': len(source_rows),
        'gaia_ok': sum(r['gaia_status'] == 'OK' for r in source_rows),
        'gaia_unknown_or_err': sum(r['gaia_status'] != 'OK' for r in source_rows),
        'ztf_ok': sum(r['ztf_status'] == 'OK' for r in source_rows),
        'ztf_no_match': sum(r['ztf_status'] == 'NO_CLEAN_ZTF_OID' for r in source_rows),
        'ztf_http_err': sum(r['ztf_status'] not in ('OK', 'NO_CLEAN_ZTF_OID') for r in source_rows),
        'source_windows_evaluated': len(jw_rows),
        'ztf_any_single_band_rich_windows': sum(r['any_single_band_rich'] is True for r in jw_rows),
        'gaia_rich_windows': sum(r['gaia_rich'] is True for r in jw_rows),
        'unique_joint_rich_windows': len(j_qual_win),
        'joint_rich_window_bands_total': len(j_qual_wb),
        'window_bands_by_band': dict(sorted(wb_band_counts.items())),
        'window_bands_with_pre_dr4_outside_ge10': pre_dr4_out_ok,
        'unique_qualified_stars': len(qual_stars),
        'qualified_star_yield_pct': round(100.0 * len(qual_stars) / len(source_rows), 2),
        'sealed_stars_remaining': len(source_rows) - len(qual_stars),
        'unique_star_bands_total': len(pair_rows),
        'star_bands_by_band': dict(sorted(sb_band_counts.items())),
        'by_tE_windows': {str(k): v for k, v in sorted(te_counts.items())},
        'top_t0_windows': {str(k): v for k, v in t0_counts.most_common(10)},
        'by_field': by_field,
    }
    (out_path / 'stage_b_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

    V33.lock_raw(out_path)
    lock_files = [
        'RAW_RECEIPTS.sha256',
        'gaia_transits.csv',
        'ztf_sources.csv',
        'ztf_times.csv',
        'joint_windows.csv',
        'joint_qualified_windows.csv',
        'joint_qualified_window_bands.csv',
        'qualified_star_bands.csv',
        'stage_b_summary.json',
        'gaia_transport.csv',
        'ztf_transport.csv',
        'ztf_object_map.csv',
        'ztf_initial_coordinate_keys.json',
    ]
    if receipts_only:
        lock_files.append('TRANSPORT_COMPLETE.json')
    lock_lines = [f'{p.hashb((out_path / fn).read_bytes())}  {fn}' for fn in lock_files]
    (out_path / 'STAGE_B_LOCK.sha256').write_text('\n'.join(lock_lines) + '\n')
    print('\n=== PHASE 33 STAGE B COMPLETE ===')
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase33/commissioning'))
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--receipts-only', action='store_true')
    ap.add_argument('--gaia-workers', type=int, default=4)
    ap.add_argument('--ztf-workers', type=int, default=4)
    args = ap.parse_args()
    run(args.out, offline=args.offline, gaia_workers=args.gaia_workers, ztf_workers=args.ztf_workers, receipts_only=args.receipts_only)
