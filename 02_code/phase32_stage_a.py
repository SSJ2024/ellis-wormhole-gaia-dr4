"""Phase 32 Stage A: Metadata-only enrollment of N=160 isolated (f_frac_16as >= 0.80, n_brighter_16as == 0)
northern/equatorial |b|=14 deg Gaia DR4 stars (G in [13.5, 16.0]) with RUWE, astrometric_excess_noise,
and gaiadr4.nss_multiplicity metadata, plus multi-radius (2", 4", 8", 16", 24") crowding and WINDOWS_99 lock.

ZERO epoch photometry, astrometry, residuals, or ZTF light curves are queried or read.
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase25_cadence as c
import phase25_metadata as p
import phase28_stage_a as A28
import phase30_stage_a as A30
import phase32_common as C32

NS = 'phase32-ztf-dr-ruwe-v5-20261230'
FIELDS: dict[str, tuple[float, float, float, float]] = {
    'G040p14': (*C32.galactic_to_icrs(40.0, 14.0), 40.0, 14.0),
    'G040m14': (*C32.galactic_to_icrs(40.0, -14.0), 40.0, -14.0),
    'G060p14': (*C32.galactic_to_icrs(60.0, 14.0), 60.0, 14.0),
    'G060m14': (*C32.galactic_to_icrs(60.0, -14.0), 60.0, -14.0),
}
CONE_RADIUS_DEG = 0.40
ENROLL_PER_FIELD = 40
BATCH_SIZE = 50
MAX_BATCHES = 5
G_MIN = 13.5
G_MAX = 16.0
ISO_MIN_F16 = 0.80
RADIUS_AS = 24.0
PARENT_COLS = [
    'source_id', 'ra', 'dec', 'l', 'b', 'ref_epoch', 'pmra', 'pmdec',
    'phot_g_mean_mag', 'ruwe', 'astrometric_excess_noise',
]
FLAG_COLS = ['source_id', 'has_epoch_astrometry', 'has_epoch_photometry']
NSS_COLS = ['source_id', 'nss_number_of_pairs']
NB_COLS = ['source_id', 'ra', 'dec', 'phot_g_mean_mag']
T0_GRID = list(range(1900, 3501, 50))
TE_GRID = (30, 60, 120)
WINDOWS_99 = [(t0, te) for te in TE_GRID for t0 in T0_GRID]


def order_hash(field: str, sid: str) -> str:
    return hashlib.sha256(f'{NS}:{field}:{sid}'.encode()).hexdigest()


def load_all_historical_gaia() -> tuple[set[str], dict[str, int]]:
    g_p30, excl_counts = A30.load_all_historical_gaia()
    p30_path = pathlib.Path('03_validation/phase30/results/cohort_lock.csv')
    with p30_path.open() as fh:
        p30_cohort = {r['gaia_source_id'] for r in csv.DictReader(fh)}
    g_all = g_p30 | p30_cohort
    excl_counts['gaia_p30_p31_cohort'] = len(p30_cohort)
    excl_counts['gaia_union_p32'] = len(g_all)
    return g_all, excl_counts


def gaia_query_fast(
    raw: A28.RawP28,
    key: str,
    query: str,
    fields: list[str],
    maxrec: int = 100000,
    prefer_async: bool = True,
):
    if prefer_async:
        rows, st = raw.gaia_async(key + '_uws', query, fields, maxrec=maxrec, max_polls=90)
        return rows, ('OK_UWS' if st == 'OK' else st)
    return raw.gaia_query(key, query, fields, maxrec=maxrec)


def run(out_dir: str | pathlib.Path, offline: bool = False, prefer_async: bool = True) -> dict:
    out_path = pathlib.Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    raw = A28.RawP28(out_path / 'raw_gaia_meta', offline=offline)

    g_excl, excl_counts = load_all_historical_gaia()
    p.csv_write(
        out_path / 'historical_exclusions_gaia.csv',
        [{'source_id': s} for s in sorted(g_excl, key=int)],
        ['source_id'],
    )

    enrolled_rows: list[dict] = []
    crowd_rows: list[dict] = []
    field_stats: dict[str, dict] = {}

    for field, (cra, cdec, l0, b0) in FIELDS.items():
        print(
            f'\n=== STAGE A FIELD {field} (l={l0}, b={b0:+}, ra={cra:.6f}, dec={cdec:+.6f}, r={CONE_RADIUS_DEG}) ===',
            flush=True,
        )
        w_g = (
            f'g.phot_g_mean_mag BETWEEN {G_MIN} AND {G_MAX} '
            f"AND 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{cra:.6f},{cdec:.6f},{CONE_RADIUS_DEG}))"
        )
        qg = (
            'SELECT TOP 20000 g.source_id,g.ra,g.dec,g.l,g.b,g.ref_epoch,g.pmra,g.pmdec,'
            'g.phot_g_mean_mag,g.ruwe,g.astrometric_excess_noise '
            'FROM gaiadr4.gaia_source AS g '
            f'WHERE {w_g} ORDER BY g.source_id'
        )
        cq = f'SELECT COUNT(*) AS n FROM gaiadr4.gaia_source AS g WHERE {w_g}'
        g_rows, gs = gaia_query_fast(raw, f'{field}_gaia_parent', qg, PARENT_COLS, maxrec=20000, prefer_async=prefer_async)
        g_cnt, gcs = gaia_query_fast(raw, f'{field}_gaia_count', cq, ['n'], maxrec=100, prefer_async=prefer_async)
        assert gs.startswith('OK') and gcs.startswith('OK'), f'{field} parent/count failed: {gs}, {gcs}'
        gn_expected = int(g_cnt[0]['n'])
        assert len(g_rows) == gn_expected and len(g_rows) < 20000, f'{field} count mismatch {len(g_rows)} vs {gn_expected}'
        assert len({r['source_id'] for r in g_rows}) == len(g_rows)

        pre_eligible: list[tuple[int, dict]] = []
        excl_reasons: collections.Counter[str] = collections.Counter()
        for g in g_rows:
            g['_hash'] = order_hash(field, g['source_id'])
        g_sorted = sorted(g_rows, key=lambda r: r['_hash'])
        for rank, g in enumerate(g_sorted, 1):
            sid = g['source_id']
            pmra, pmdec = c.fl(g['pmra']), c.fl(g['pmdec'])
            pm_ok = c.valid(pmra, pmdec) and math.hypot(pmra, pmdec) <= 50.0
            if sid in g_excl:
                excl_reasons['EXCLUDED_HISTORICAL_GAIA'] += 1
            elif not pm_ok:
                excl_reasons['EXCLUDED_PM_MISSING_OR_GT50'] += 1
            else:
                pre_eligible.append((rank, g))

        pad_deg = (RADIUS_AS + 2.0) / 3600.0
        field_enrolled: list[dict] = []
        field_checked = 0
        field_failed_iso = 0
        field_failed_2as = 0
        batch_idx = 0
        while len(field_enrolled) < ENROLL_PER_FIELD and batch_idx < MAX_BATCHES:
            batch = pre_eligible[batch_idx * BATCH_SIZE:(batch_idx + 1) * BATCH_SIZE]
            if not batch:
                break
            b_ids = ','.join(g['source_id'] for _, g in batch)
            qf = f'SELECT source_id,has_epoch_astrometry,has_epoch_photometry FROM gaiadr4.all_source_flags WHERE source_id IN ({b_ids})'
            fl_rows, fs = gaia_query_fast(raw, f'{field}_flags_b{batch_idx}', qf, FLAG_COLS, maxrec=500, prefer_async=prefer_async)
            assert fs.startswith('OK'), f'{field} flags batch {batch_idx} failed: {fs}'
            fl_map = {str(x['source_id']): x for x in fl_rows}

            clauses = [
                f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(g['ra']):.10f},{float(g['dec']):.10f},{pad_deg:.10f}))=1"
                for _, g in batch
            ]
            qn = 'SELECT source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE ' + ' OR '.join(clauses)
            nb_rows, ns = gaia_query_fast(raw, f'{field}_nb_b{batch_idx}', qn, NB_COLS, maxrec=100000, prefer_async=prefer_async)
            assert ns.startswith('OK'), f'{field} neighbor batch {batch_idx} failed: {ns}'
            nbs = list({str(r['source_id']): r for r in nb_rows}.values())

            for rank, g in batch:
                fl_rec = fl_map.get(g['source_id'])
                if fl_rec is None:
                    excl_reasons['EXCLUDED_UNKNOWN_EPOCH_FLAGS'] += 1
                    continue
                ha_raw = fl_rec['has_epoch_astrometry'].strip()
                hp_raw = fl_rec['has_epoch_photometry'].strip()
                ha = None if ha_raw == '' else p.boolean(ha_raw)
                hp = None if hp_raw == '' else p.boolean(hp_raw)
                if ha is None or hp is None:
                    excl_reasons['EXCLUDED_UNKNOWN_EPOCH_FLAGS'] += 1
                    continue
                if not (ha and hp):
                    excl_reasons['EXCLUDED_EPOCH_FLAGS_FALSE'] += 1
                    continue

                star_fmt = {
                    'gaia_source_id': g['source_id'],
                    'gaia_ra': g['ra'],
                    'gaia_dec': g['dec'],
                    'gaia_g_mag': g['phot_g_mean_mag'],
                }
                st = C32.compute_crowding_multiradius(star_fmt, nbs)
                field_checked += 1
                f16 = float(st['f_frac_16as'])
                nb16 = int(st['n_brighter_16as'])
                n2 = int(st['n_nbr_2as'])
                isolated_ok = (f16 >= ISO_MIN_F16) and (nb16 == 0) and (n2 == 0)
                if isolated_ok and len(field_enrolled) < ENROLL_PER_FIELD:
                    ruwe_val = c.fl(g['ruwe'])
                    aen_val = c.fl(g['astrometric_excess_noise'])
                    rec = {
                        'field': field,
                        'sha256_order_rank': rank,
                        'sha256_key': g['_hash'],
                        'gaia_source_id': g['source_id'],
                        'gaia_ra': g['ra'],
                        'gaia_dec': g['dec'],
                        'gaia_l': g['l'],
                        'gaia_b': g['b'],
                        'gaia_ref_epoch': g['ref_epoch'],
                        'gaia_pmra': g['pmra'],
                        'gaia_pmdec': g['pmdec'],
                        'gaia_g_mag': g['phot_g_mean_mag'],
                        'gaia_ruwe': f'{ruwe_val:.6f}' if math.isfinite(ruwe_val) else '',
                        'gaia_aen_mas': f'{aen_val:.6f}' if math.isfinite(aen_val) else '',
                        'has_epoch_astrometry': ha_raw,
                        'has_epoch_photometry': hp_raw,
                        'nss_number_of_pairs': '',
                        'nss_multiplicity_flag': False,
                        **st,
                    }
                    field_enrolled.append(rec)
                    enrolled_rows.append(rec)
                    crowd_rows.append({
                        'field': field,
                        'gaia_source_id': g['source_id'],
                        'gaia_ra': g['ra'],
                        'gaia_dec': g['dec'],
                        'gaia_g_mag': g['phot_g_mean_mag'],
                        **st,
                    })
                elif len(field_enrolled) < ENROLL_PER_FIELD:
                    if n2 > 0:
                        field_failed_2as += 1
                    else:
                        field_failed_iso += 1
            batch_idx += 1
        assert len(field_enrolled) == ENROLL_PER_FIELD, f'{field} enrolled {len(field_enrolled)} < {ENROLL_PER_FIELD}'

        eligible = pre_eligible
        id_list = ','.join(r['gaia_source_id'] for r in field_enrolled)
        q_nss = f'SELECT source_id,number_of_pairs AS nss_number_of_pairs FROM gaiadr4.nss_multiplicity WHERE source_id IN ({id_list})'
        nss_rows, nss_st = gaia_query_fast(raw, f'{field}_nss_mult', q_nss, NSS_COLS, maxrec=500, prefer_async=prefer_async)
        assert nss_st.startswith('OK'), f'{field} nss_multiplicity failed: {nss_st}'
        nss_map = {str(x['source_id']): str(x['nss_number_of_pairs']).strip() for x in nss_rows}
        for rec in field_enrolled:
            nv = nss_map.get(rec['gaia_source_id'], '')
            rec['nss_number_of_pairs'] = nv
            rec['nss_multiplicity_flag'] = bool(nv != '' and int(float(nv)) > 0)
        ruwes = [float(r['gaia_ruwe']) for r in field_enrolled if r['gaia_ruwe'] != '']
        field_stats[field] = {
            'ra_deg': round(cra, 6),
            'dec_deg': round(cdec, 6),
            'l_deg': l0,
            'b_deg': b0,
            'parent_count': gn_expected,
            'eligible_after_meta': len(eligible),
            'excluded_counts': dict(excl_reasons),
            'crowding_checked': field_checked,
            'failed_iso_16as': field_failed_iso,
            'failed_nbr_2as': field_failed_2as,
            'batches_used': batch_idx,
            'enrolled': len(field_enrolled),
            'median_f_frac_16as': round(statistics.median(float(r['f_frac_16as']) for r in field_enrolled), 4),
            'median_f_frac_4as': round(statistics.median(float(r['f_frac_4as']) for r in field_enrolled), 4),
            'median_ruwe': round(statistics.median(ruwes), 4) if ruwes else None,
            'n_ruwe_gt_1p4': sum(v > 1.4 for v in ruwes),
            'n_nss_multiplicity': sum(bool(r['nss_multiplicity_flag']) for r in field_enrolled),
        }
        print(f'  -> {field}: {json.dumps(field_stats[field])}', flush=True)

    assert len(enrolled_rows) == ENROLL_PER_FIELD * len(FIELDS)
    assert len({r['gaia_source_id'] for r in enrolled_rows}) == len(enrolled_rows)

    p.csv_write(out_path / 'cohort_lock.csv', enrolled_rows, list(enrolled_rows[0].keys()))
    p.csv_write(out_path / 'crowding_gaia_24as.csv', crowd_rows, list(crowd_rows[0].keys()))

    cw_rows = [
        {
            'field': r['field'],
            'gaia_source_id': r['gaia_source_id'],
            'gaia_ra': r['gaia_ra'],
            'gaia_dec': r['gaia_dec'],
            'gaia_g_mag': r['gaia_g_mag'],
            't0_tcb': t0,
            'tE_days': te,
            'mjd_mid': 55197 + t0,
        }
        for r in enrolled_rows
        for t0, te in WINDOWS_99
    ]
    assert len(cw_rows) == len(enrolled_rows) * 99
    p.csv_write(out_path / 'cohort_windows_lock.csv', cw_rows, list(cw_rows[0].keys()))

    all_ruwe = [float(r['gaia_ruwe']) for r in enrolled_rows if r['gaia_ruwe'] != '']
    all_aen = [float(r['gaia_aen_mas']) for r in enrolled_rows if r['gaia_aen_mas'] != '']
    all_g = [float(r['gaia_g_mag']) for r in enrolled_rows]
    all_f16 = [float(r['f_frac_16as']) for r in enrolled_rows]
    all_f4 = [float(r['f_frac_4as']) for r in enrolled_rows]

    summary = {
        'namespace': NS,
        'cone_radius_deg': CONE_RADIUS_DEG,
        'g_range': [G_MIN, G_MAX],
        'iso_min_f16': ISO_MIN_F16,
        'require_n_brighter_16as_zero': True,
        'require_n_nbr_2as_zero': True,
        'enrolled_total': len(enrolled_rows),
        'windows_per_star': len(WINDOWS_99),
        'source_windows_locked': len(cw_rows),
        'historical_exclusions': excl_counts,
        'g_mag_min_med_max': [round(min(all_g), 4), round(statistics.median(all_g), 4), round(max(all_g), 4)],
        'f_frac_16as_min_med_max': [round(min(all_f16), 4), round(statistics.median(all_f16), 4), round(max(all_f16), 4)],
        'f_frac_4as_min_med_max': [round(min(all_f4), 4), round(statistics.median(all_f4), 4), round(max(all_f4), 4)],
        'ruwe_count_present': len(all_ruwe),
        'ruwe_median_max': [round(statistics.median(all_ruwe), 4), round(max(all_ruwe), 4)] if all_ruwe else None,
        'n_ruwe_gt_1p4': sum(v > 1.4 for v in all_ruwe),
        'n_aen_gt_0p5_mas': sum(v > 0.5 for v in all_aen),
        'n_nss_multiplicity': sum(bool(r['nss_multiplicity_flag']) for r in enrolled_rows),
        'fields': field_stats,
    }
    (out_path / 'stage_a_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

    lock_files = [
        'historical_exclusions_gaia.csv',
        'cohort_lock.csv',
        'crowding_gaia_24as.csv',
        'cohort_windows_lock.csv',
        'stage_a_summary.json',
    ]
    lock_lines = [f'{p.hashb((out_path / fn).read_bytes())}  {fn}' for fn in lock_files]
    (out_path / 'STAGE_A_LOCK.sha256').write_text('\n'.join(lock_lines) + '\n')
    print('\n=== PHASE 32 STAGE A COMPLETE ===')
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=pathlib.Path, default=pathlib.Path('03_validation/phase32/results'))
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--sync', action='store_true')
    args = ap.parse_args()
    run(args.out, offline=args.offline, prefer_async=not args.sync)
