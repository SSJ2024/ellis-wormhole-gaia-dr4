"""Phase 40 Stage A (Objectives 1 & 2): Alert-independent selection of 100 bright Gaia DR4
stars across 5 diverse KMTNet Galactic bulge fields + distant giant classification.

- Zero light-curve downloads; pure Gaia DR4 metadata via async UWS TAP.
- Excludes all historical Phase 18-39 cohorts (OGLE_EWS, OCVS, VVV, P31-35B) AND
  live `gaiadr4.vari_microlensing` sources for strict alert independence.
- NO pre-filtering on distance, color, logg, RUWE, excess noise, or crowding at enrollment,
  preserving an unbiased survival funnel from brightness-limited Gaia stars -> usable giants.
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import phase28_stage_a as A28
import phase32_common as C32
import phase38_catalog as C38

NS = 'phase40-kmtnet-bulge-pilot-20270102'

# 5 diverse KMTNet Galactic bulge fields (v1.1: centered on Chip K patch 04/04 active silicon
# to avoid the central 4-chip mosaic cross-gap discovered in the v1.0 pre-flight check)
BULGE_FIELDS = (
    {'field': 'BLG02', 'cadence': '0.5h_A', 'ra': 268.047470, 'dec': -28.567690, 'l':  1.06, 'b': -1.04, 'kmt_stars': 20720650},
    {'field': 'BLG03', 'cadence': '0.5h_A', 'ra': 269.956670, 'dec': -27.489320, 'l':  2.83, 'b': -1.96, 'kmt_stars': 21823729},
    {'field': 'BLG14', 'cadence': '1.0h',   'ra': 263.608030, 'dec': -28.337500, 'l': -0.80, 'b':  2.41, 'kmt_stars': 22976019},
    {'field': 'BLG04', 'cadence': '1.0h',   'ra': 270.458960, 'dec': -29.518170, 'l':  1.29, 'b': -3.33, 'kmt_stars': 19574272},
    {'field': 'BLG33', 'cadence': '2.5h',   'ra': 272.833320, 'dec': -29.546870, 'l':  2.26, 'b': -5.16, 'kmt_stars': 14197452},
)

G_MIN = 12.0
G_MAX = 16.5
ENROLL_PER_FIELD = 20
BATCH_SIZE = 30
MAX_BATCHES = 5
RADIUS_AS = 24.0

PARENT_COLS = [
    'source_id', 'ra', 'dec', 'l', 'b', 'ref_epoch',
    'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag', 'bp_rp',
    'parallax', 'parallax_error', 'parallax_over_error', 'tentative_parallax_bias',
    'pmra', 'pmdec', 'pmra_error', 'pmdec_error',
    'ruwe', 'astrometric_excess_noise', 'astrometric_matched_transits',
    'visibility_periods_used', 'ipd_frac_multi_peak', 'phot_variable_flag',
    'distance_gspphot', 'teff', 'logg', 'ebpminrp',
    'radial_velocity', 'classprob_dsc_combmod_star',
]
FLAG_COLS = ['source_id', 'has_epoch_astrometry', 'has_epoch_photometry']
NSS_COLS = ['source_id', 'nss_number_of_pairs']
ML_COLS = ['source_id']
NB_COLS = ['source_id', 'ra', 'dec', 'phot_g_mean_mag']


def order_hash(field: str, sid: str) -> str:
    return hashlib.sha256(f'{NS}:{field}:{sid}'.encode('ascii')).hexdigest()


def _sf(val: object) -> float:
    try:
        v = float(str(val).strip())
        return v if math.isfinite(v) else math.nan
    except (ValueError, TypeError):
        return math.nan


def _bool_str(val: object) -> bool | None:
    s = str(val).strip().lower()
    if s in ('true', 't', '1'):
        return True
    if s in ('false', 'f', '0'):
        return False
    return None


def load_local_exclusions(repo_root: pathlib.Path = ROOT) -> tuple[set[str], dict[str, int]]:
    ex: set[str] = set()
    counts: dict[str, int] = {}

    p32 = repo_root / '03_validation/phase32/results/historical_exclusions_gaia.csv'
    with p32.open() as fh:
        s32 = {r['source_id'].strip() for r in csv.DictReader(fh) if r.get('source_id', '').strip()}
    counts['p32_historical'] = len(s32)
    ex |= s32

    p38 = repo_root / '03_validation/phase38/data/searched_stars_3234.csv'
    with p38.open() as fh:
        s38 = {r['gaia_source_id'].strip() for r in csv.DictReader(fh) if r.get('gaia_source_id', '').strip()}
    counts['p38_searched_3234'] = len(s38)
    ex |= s38

    p19 = repo_root / 'archives/v0.19.0/phase19_completeness_ledger.csv'
    with p19.open() as fh:
        s19 = {r['source_id'].strip() for r in csv.DictReader(fh) if r.get('source_id', '').strip()}
    counts['p19_ledger_2385'] = len(s19)
    ex |= s19

    counts['local_union'] = len(ex)
    return ex, counts


def classify_bulge_giant(row: dict) -> dict[str, object]:
    """Classify a bright Gaia DR4 bulge star as distant giant, foreground, or ambiguous."""
    g = _sf(row.get('phot_g_mean_mag'))
    bp_rp = _sf(row.get('bp_rp'))
    plx = _sf(row.get('parallax'))
    plx_err = _sf(row.get('parallax_error'))
    plx_bias = _sf(row.get('tentative_parallax_bias'))
    if not math.isfinite(plx_bias):
        plx_bias = 0.0
    plx_corr = plx - plx_bias if math.isfinite(plx) else math.nan
    poe_corr = (plx_corr / plx_err) if (math.isfinite(plx_corr) and math.isfinite(plx_err) and plx_err > 0) else math.nan

    d_gsp_pc = _sf(row.get('distance_gspphot'))
    d_gsp_kpc = d_gsp_pc / 1000.0 if (math.isfinite(d_gsp_pc) and d_gsp_pc > 0) else math.nan
    teff = _sf(row.get('teff'))
    logg = _sf(row.get('logg'))
    ebpminrp = _sf(row.get('ebpminrp'))

    edsd = {}
    for tag, L in (('L135', 1.35), ('L250', 2.50), ('L400', 4.00)):
        _, _, st = C38.distance_posterior_quadrature(
            plx, plx_err, scale_length_kpc=L, parallax_bias_mas=plx_bias,
            r_min_kpc=0.05, r_max_kpc=25.0, n_grid=260,
        )
        edsd[tag] = st

    d_med = edsd['L250']['d_median_kpc']
    # Prefer GSP-Phot reddening A_G ~ 1.89 * E(BP-RP) when finite (Casagrande & VandenBerg 2018)
    a_g_est = 1.89 * max(0.0, ebpminrp) if math.isfinite(ebpminrp) else math.nan
    bp_rp_0 = (bp_rp - ebpminrp) if (math.isfinite(bp_rp) and math.isfinite(ebpminrp)) else math.nan
    if math.isfinite(g) and math.isfinite(d_med) and d_med > 0:
        mu = 5.0 * math.log10(d_med * 1000.0 / 10.0)
        m_g_est = g - mu - (a_g_est if math.isfinite(a_g_est) else 0.0)
    else:
        m_g_est = math.nan

    strongly_foreground = (
        (math.isfinite(plx_corr) and math.isfinite(poe_corr) and plx_corr > 0.35 and poe_corr >= 4.0)
        or (math.isfinite(d_gsp_kpc) and math.isfinite(logg) and d_gsp_kpc < 3.5 and logg >= 3.8)
    )
    giant_indicator = (
        (math.isfinite(logg) and logg < 3.5)
        or (math.isfinite(teff) and math.isfinite(m_g_est) and teff <= 5600.0 and m_g_est < 2.5)
        or (math.isfinite(bp_rp) and bp_rp >= 1.2 and math.isfinite(plx_corr) and plx_corr < 0.30)
    )
    distant_indicator = (
        (math.isfinite(d_med) and d_med >= 4.0)
        or (math.isfinite(plx_corr) and math.isfinite(poe_corr) and plx_corr < 0.30 and poe_corr < 3.0)
    )
    if strongly_foreground:
        gclass = 'foreground_star'
    elif distant_indicator and giant_indicator:
        gclass = 'confirmed_distant_giant'
    else:
        gclass = 'ambiguous_or_intermediate'

    strict_giant = bool(
        (not strongly_foreground)
        and math.isfinite(d_med) and d_med >= 4.5
        and (
            (math.isfinite(logg) and logg < 3.2)
            or (math.isfinite(m_g_est) and math.isfinite(teff) and m_g_est < 1.5 and teff < 5500.0)
        )
    )
    # Also flag likely red clump / RGB bulge stars by (plx_corr < 0.25) & (M_G < 1.5 or logg < 3.0)
    return {
        'parallax_corr_mas': round(plx_corr, 6) if math.isfinite(plx_corr) else '',
        'parallax_over_error_corr': round(poe_corr, 4) if math.isfinite(poe_corr) else '',
        'd_gspphot_kpc': round(d_gsp_kpc, 4) if math.isfinite(d_gsp_kpc) else '',
        'd_edsd_L135_kpc': round(edsd['L135']['d_median_kpc'], 4),
        'd_edsd_L250_kpc': round(d_med, 4),
        'd_edsd_L250_q16_kpc': round(edsd['L250']['d_q16_kpc'], 4),
        'd_edsd_L250_q84_kpc': round(edsd['L250']['d_q84_kpc'], 4),
        'd_edsd_L400_kpc': round(edsd['L400']['d_median_kpc'], 4),
        'a_g_est': round(a_g_est, 4) if math.isfinite(a_g_est) else '',
        'bp_rp_0_est': round(bp_rp_0, 4) if math.isfinite(bp_rp_0) else '',
        'm_g_est': round(m_g_est, 4) if math.isfinite(m_g_est) else '',
        'giant_class': gclass,
        'strict_distant_giant': strict_giant,
    }


def _query_cone_parent(raw: A28.RawP28, field: str, cra: float, cdec: float, radius_deg: float) -> tuple[list[dict], int, float]:
    """Query all bright stars in an interior cone, shrinking radius if count > 18000."""
    for rad in (radius_deg, 0.08, 0.06, 0.045):
        if rad > radius_deg + 1e-9:
            continue
        rtag = f'{int(round(rad * 1000)):03d}'
        w_g = (
            f'phot_g_mean_mag BETWEEN {G_MIN} AND {G_MAX} '
            f"AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{cra:.6f},{cdec:.6f},{rad:.4f}))"
        )
        cq = f'SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE {w_g}'
        cnt_rows, cst = raw.gaia_async(f'{field}_r{rtag}_cnt', cq, ['n'], maxrec=100, max_polls=40)
        if cst != 'OK':
            raise RuntimeError(f'{field} count failed: {cst}')
        n_exp = int(cnt_rows[0]['n'])
        print(f'[P40-A] {field} r={rad:.4f} deg: COUNT(*)={n_exp}', flush=True)
        if n_exp > 18000:
            continue
        if n_exp < 80:
            raise RuntimeError(f'{field} too few bright stars ({n_exp}) at r={rad}')
        cols_sql = ','.join(PARENT_COLS)
        pq = f'SELECT {cols_sql} FROM gaiadr4.gaia_source WHERE {w_g} ORDER BY source_id'
        p_rows, pst = raw.gaia_async(f'{field}_r{rtag}_parent', pq, PARENT_COLS, maxrec=20000, max_polls=90)
        if pst != 'OK':
            raise RuntimeError(f'{field} parent failed: {pst}')
        if len(p_rows) != n_exp:
            raise RuntimeError(f'{field} count mismatch {len(p_rows)} vs {n_exp}')
        return p_rows, n_exp, rad
    raise RuntimeError(f'{field} exceeded 18000 stars even at smallest radius')


def run(cone_radius_deg: float = 0.08, offline: bool = False) -> dict:
    raw_dir = ROOT / '03_validation/phase40/raw_private/gaia_meta'
    out_dir = ROOT / '03_validation/phase40/results'
    raw_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    raw = A28.RawP28(raw_dir, offline=offline)
    local_excl, excl_counts = load_local_exclusions(ROOT)

    enrolled_rows: list[dict] = []
    field_summaries: dict[str, dict] = {}
    pad_deg = (RADIUS_AS + 2.0) / 3600.0

    for fmeta in BULGE_FIELDS:
        field = fmeta['field']
        cra, cdec = fmeta['ra'], fmeta['dec']
        print(f'\n=== P40 STAGE A: {field} (cad={fmeta["cadence"]}, l={fmeta["l"]}, b={fmeta["b"]:+}) ===', flush=True)
        p_rows, n_parent, rad_used = _query_cone_parent(raw, field, cra, cdec, cone_radius_deg)

        # Rank all stars deterministically by SHA-256 (alert-independent, brightness-only!)
        for r in p_rows:
            r['_hash'] = order_hash(field, r['source_id'])
        ranked = sorted(p_rows, key=lambda r: r['_hash'])

        # Exclude known local historical cohorts first (zero alert selection bias on remainder)
        excl_counter: collections.Counter[str] = collections.Counter()
        pre_pool: list[tuple[int, dict]] = []
        for rank, r in enumerate(ranked, 1):
            if r['source_id'] in local_excl:
                excl_counter['EXCLUDED_LOCAL_HISTORICAL'] += 1
            else:
                pre_pool.append((rank, r))

        field_enrolled: list[dict] = []
        n_checked_flags = 0
        n_has_both_epochs = 0
        n_vari_ml = 0
        n_unknown_flags = 0
        batch_idx = 0
        while len(field_enrolled) < ENROLL_PER_FIELD and batch_idx < MAX_BATCHES:
            batch = pre_pool[batch_idx * BATCH_SIZE:(batch_idx + 1) * BATCH_SIZE]
            if not batch:
                break
            b_ids = ','.join(r['source_id'] for _, r in batch)
            qf = f'SELECT source_id,has_epoch_astrometry,has_epoch_photometry FROM gaiadr4.all_source_flags WHERE source_id IN ({b_ids})'
            fl_rows, fst = raw.gaia_async(f'{field}_flags_b{batch_idx}', qf, FLAG_COLS, maxrec=200, max_polls=60)
            if fst != 'OK':
                raise RuntimeError(f'{field} flags batch {batch_idx} failed: {fst}')
            fl_map = {str(x['source_id']): x for x in fl_rows}

            qml = f'SELECT source_id FROM gaiadr4.vari_microlensing WHERE source_id IN ({b_ids})'
            ml_rows, mlst = raw.gaia_async(f'{field}_variml_b{batch_idx}', qml, ML_COLS, maxrec=200, max_polls=60)
            if mlst != 'OK':
                raise RuntimeError(f'{field} vari_microlensing batch {batch_idx} failed: {mlst}')
            ml_set = {str(x['source_id']) for x in ml_rows}

            for rank, g in batch:
                sid = g['source_id']
                if sid in ml_set:
                    n_vari_ml += 1
                    excl_counter['EXCLUDED_GAIA_VARI_MICROLENSING'] += 1
                    continue
                fl_rec = fl_map.get(sid)
                if fl_rec is None:
                    n_unknown_flags += 1
                    excl_counter['EXCLUDED_UNKNOWN_FLAGS'] += 1
                    continue
                ha = _bool_str(fl_rec.get('has_epoch_astrometry'))
                hp = _bool_str(fl_rec.get('has_epoch_photometry'))
                if ha is None or hp is None:
                    n_unknown_flags += 1
                    excl_counter['EXCLUDED_UNKNOWN_FLAGS'] += 1
                    continue
                n_checked_flags += 1
                if ha and hp:
                    n_has_both_epochs += 1
                    if len(field_enrolled) < ENROLL_PER_FIELD:
                        field_enrolled.append((rank, g))
                else:
                    excl_counter['EXCLUDED_NO_DR4_EPOCHS'] += 1
            batch_idx += 1

        if len(field_enrolled) != ENROLL_PER_FIELD:
            raise RuntimeError(f'{field} enrolled {len(field_enrolled)} < {ENROLL_PER_FIELD}')

        # Query nss_multiplicity and 24" Gaia crowding ONLY for the 20 enrolled stars
        e_ids = ','.join(g['source_id'] for _, g in field_enrolled)
        q_nss = f'SELECT source_id,number_of_pairs AS nss_number_of_pairs FROM gaiadr4.nss_multiplicity WHERE source_id IN ({e_ids})'
        nss_rows, nst = raw.gaia_async(f'{field}_nss', q_nss, NSS_COLS, maxrec=200, max_polls=60)
        if nst != 'OK':
            raise RuntimeError(f'{field} nss failed: {nst}')
        nss_map = {str(x['source_id']): str(x.get('nss_number_of_pairs', '')).strip() for x in nss_rows}

        clauses = [
            f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(g['ra']):.10f},{float(g['dec']):.10f},{pad_deg:.10f}))=1"
            for _, g in field_enrolled
        ]
        # Split into 2 chunks of 10 stars to stay well under TAP query/row limits in crowded bulge!
        nb_all: dict[str, dict] = {}
        for c_idx in range(0, len(clauses), 10):
            qn = 'SELECT source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE ' + ' OR '.join(clauses[c_idx:c_idx + 10])
            nb_rows, nbst = raw.gaia_async(f'{field}_nb_c{c_idx // 10}', qn, NB_COLS, maxrec=100000, max_polls=90)
            if nbst != 'OK':
                raise RuntimeError(f'{field} neighbors c{c_idx // 10} failed: {nbst}')
            for nr in nb_rows:
                nb_all[str(nr['source_id'])] = nr
        nbs = list(nb_all.values())

        f_epoch = (n_has_both_epochs / n_checked_flags) if n_checked_flags > 0 else math.nan
        field_recs = []
        for rank, g in field_enrolled:
            sid = g['source_id']
            star_fmt = {
                'gaia_source_id': sid,
                'gaia_ra': g['ra'],
                'gaia_dec': g['dec'],
                'gaia_g_mag': g['phot_g_mean_mag'],
            }
            crowd = C32.compute_crowding_multiradius(star_fmt, nbs)
            gcls = classify_bulge_giant(g)
            nss_v = nss_map.get(sid, '')
            rec = {
                'field': field,
                'cadence_tier': fmeta['cadence'],
                'sha256_order_rank': rank,
                'sha256_key': g['_hash'],
                'gaia_source_id': sid,
                'gaia_ra': float(g['ra']),
                'gaia_dec': float(g['dec']),
                'gaia_l': float(g['l']),
                'gaia_b': float(g['b']),
                'gaia_ref_epoch': float(g['ref_epoch']),
                'phot_g_mean_mag': _sf(g['phot_g_mean_mag']),
                'phot_bp_mean_mag': _sf(g['phot_bp_mean_mag']),
                'phot_rp_mean_mag': _sf(g['phot_rp_mean_mag']),
                'bp_rp': _sf(g['bp_rp']),
                'parallax': _sf(g['parallax']),
                'parallax_error': _sf(g['parallax_error']),
                'parallax_over_error': _sf(g['parallax_over_error']),
                'tentative_parallax_bias': _sf(g['tentative_parallax_bias']),
                'pmra': _sf(g['pmra']),
                'pmdec': _sf(g['pmdec']),
                'pmra_error': _sf(g['pmra_error']),
                'pmdec_error': _sf(g['pmdec_error']),
                'ruwe': _sf(g['ruwe']),
                'astrometric_excess_noise': _sf(g['astrometric_excess_noise']),
                'astrometric_matched_transits': _sf(g['astrometric_matched_transits']),
                'visibility_periods_used': _sf(g['visibility_periods_used']),
                'ipd_frac_multi_peak': _sf(g['ipd_frac_multi_peak']),
                'phot_variable_flag': str(g.get('phot_variable_flag', '')).strip(),
                'teff': _sf(g['teff']),
                'logg': _sf(g['logg']),
                'ebpminrp': _sf(g['ebpminrp']),
                'radial_velocity': _sf(g['radial_velocity']),
                'classprob_dsc_combmod_star': _sf(g['classprob_dsc_combmod_star']),
                'nss_number_of_pairs': nss_v,
                'nss_multiplicity_flag': bool(nss_v != '' and int(float(nss_v)) > 0),
                'f_epoch_field': round(f_epoch, 4) if math.isfinite(f_epoch) else '',
                **gcls,
                **crowd,
            }
            field_recs.append(rec)
            enrolled_rows.append(rec)

        gclasses = collections.Counter(r['giant_class'] for r in field_recs)
        field_summaries[field] = {
            'cadence_tier': fmeta['cadence'],
            'center_ra': cra,
            'center_dec': cdec,
            'center_l': fmeta['l'],
            'center_b': fmeta['b'],
            'cone_radius_deg': rad_used,
            'parent_count_g12_165': n_parent,
            'checked_for_flags': n_checked_flags,
            'has_both_dr4_epochs': n_has_both_epochs,
            'f_epoch': round(f_epoch, 4) if math.isfinite(f_epoch) else None,
            'excluded_counts': dict(excl_counter),
            'enrolled': len(field_recs),
            'n_confirmed_distant_giant': gclasses.get('confirmed_distant_giant', 0),
            'n_strict_distant_giant': sum(bool(r['strict_distant_giant']) for r in field_recs),
            'n_foreground_star': gclasses.get('foreground_star', 0),
            'n_ambiguous': gclasses.get('ambiguous_or_intermediate', 0),
            'med_g': round(float(np.nanmedian([r['phot_g_mean_mag'] for r in field_recs])), 3),
            'med_ruwe': round(float(np.nanmedian([r['ruwe'] for r in field_recs])), 3),
            'n_ruwe_gt_1p4': sum(math.isfinite(r['ruwe']) and r['ruwe'] > 1.4 for r in field_recs),
            'n_nss_flag': sum(bool(r['nss_multiplicity_flag']) for r in field_recs),
            'med_n_nbr_2as': round(float(np.nanmedian([r['n_nbr_2as'] for r in field_recs])), 2),
            'med_f_frac_4as': round(float(np.nanmedian([r['f_frac_4as'] for r in field_recs])), 4),
            'med_f_frac_16as': round(float(np.nanmedian([r['f_frac_16as'] for r in field_recs])), 4),
            'med_d_L250_kpc': round(float(np.nanmedian([r['d_edsd_L250_kpc'] for r in field_recs])), 3),
            'n_neighbors_fetched': len(nbs),
        }
        print(f'[P40-A] {field} DONE: f_epoch={f_epoch:.3f}, giants={gclasses.get("confirmed_distant_giant",0)}/20 '
              f'(strict={field_summaries[field]["n_strict_distant_giant"]}), fg={gclasses.get("foreground_star",0)}/20, '
              f'med_f4={field_summaries[field]["med_f_frac_4as"]:.3f}, n_ruwe>1.4={field_summaries[field]["n_ruwe_gt_1p4"]}',
              flush=True)

    df = pd.DataFrame(enrolled_rows)
    cat_path = out_dir / 'cohort_100_catalog.csv'
    df.to_csv(cat_path, index=False, lineterminator='\n')

    tot_chk = sum(v['checked_for_flags'] for v in field_summaries.values())
    tot_ep = sum(v['has_both_dr4_epochs'] for v in field_summaries.values())
    overall_gc = collections.Counter(df['giant_class'])
    summary = {
        'namespace': NS,
        'n_enrolled': int(len(df)),
        'n_fields': len(BULGE_FIELDS),
        'g_range': [G_MIN, G_MAX],
        'local_exclusions': excl_counts,
        'total_checked_for_flags': tot_chk,
        'total_has_both_dr4_epochs': tot_ep,
        'overall_f_epoch': round(tot_ep / tot_chk, 4) if tot_chk else None,
        'giant_class_counts': dict(overall_gc),
        'n_strict_distant_giant': int(df['strict_distant_giant'].sum()),
        'n_ruwe_le_1p4': int((df['ruwe'] <= 1.4).sum()),
        'n_nss_flag': int(df['nss_multiplicity_flag'].sum()),
        'n_phot_variable': int((df['phot_variable_flag'] == 'VARIABLE').sum()),
        'by_field': field_summaries,
        'catalog_sha256': C38.sha256_file(cat_path),
    }
    (out_dir / 'stage_a_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== P40 STAGE A COMPLETE ===')
    print(json.dumps({k: v for k, v in summary.items() if k != 'by_field'}, indent=2))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('--cone-radius', type=float, default=0.08)
    ap.add_argument('--offline', action='store_true')
    args = ap.parse_args()
    run(cone_radius_deg=args.cone_radius, offline=args.offline)


if __name__ == '__main__':
    main()
