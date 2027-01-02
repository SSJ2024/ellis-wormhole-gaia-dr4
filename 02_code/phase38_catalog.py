"""Phase 38 catalog assembly and read-only Gaia DR4 parallax/distance metadata fetch.

Assembles the exact 3,234 completed real-sky stars across:
  - Phase 30/31 (ASAS-SN V/g + Gaia DR4): 115 stars in 4 fields
  - Phase 32 (ZTF zg/zr/zi + Gaia DR4):   97 stars in 4 fields
  - Phase 33 (ZTF zg/zr/zi + Gaia DR4): 2,548 stars in 20 northern cones
  - Phase 35B (ZTF zg/zr/zi + Gaia DR4):  474 stars in 20 northern cones

Provides a one-shot, read-only Gaia DR4 TAP async UWS metadata query (no new stars,
no epoch data) to attach parallax, parallax_error, tentative_parallax_bias,
distance_gspphot, bp_rp, and radial_velocity to the exact 3,234 searched source IDs,
plus a Bailer-Jones-style exponentially-decreasing space-density distance posterior
for every star.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import pathlib
import sys
import zipfile
from typing import Iterable

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import phase28_stage_a as A28

GAIA_DISTANCE_COLS = (
    'source_id',
    'parallax',
    'parallax_error',
    'parallax_over_error',
    'tentative_parallax_bias',
    'distance_gspphot',
    'phot_g_mean_mag',
    'bp_rp',
    'radial_velocity',
    'radial_velocity_error',
    'astrometric_params',
)

EXPECTED_COUNTS = {
    'P31_ASASSN': 115,
    'P32_ZTF': 97,
    'P33_ZTF': 2548,
    'P35B_ZTF': 474,
}
EXPECTED_TOTAL_STARS = 3234


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _safe_float(val: object) -> float:
    if val is None:
        return math.nan
    s = str(val).strip()
    if not s or s.lower() in ('nan', 'none', 'null'):
        return math.nan
    try:
        v = float(s)
        return v if math.isfinite(v) else math.nan
    except ValueError:
        return math.nan


def _iter_p31_scores(repo_root: pathlib.Path):
    base = repo_root / '03_validation/phase31/results/real_search'
    for fname in ('real_full_band_scores.csv', 'real_window_scores.csv'):
        with (base / fname).open() as fh:
            for row in csv.DictReader(fh):
                yield row


def _iter_p32_scores(repo_root: pathlib.Path):
    base = repo_root / '03_validation/phase32/results/real_search'
    for fname in ('real_full_band_scores.csv', 'real_window_scores.csv'):
        with (base / fname).open() as fh:
            for row in csv.DictReader(fh):
                yield row


def _load_p33_complete_and_scores(repo_root: pathlib.Path):
    """Return (cohort_map, score_rows) for the exact 2,548 completed Phase 33 stars."""
    cohort_map: dict[str, dict] = {}
    score_rows: list[dict] = []

    comm_ptr = json.loads((repo_root / '03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json').read_text())
    with zipfile.ZipFile(repo_root / comm_ptr['archive_path']) as zf:
        csum = json.loads(zf.read('real_search/summary.json').decode())
        cset = set(csum['complete_source_ids'])
        for row in csv.DictReader(ln.decode() for ln in zf.open('cohort_lock.csv')):
            if row['gaia_source_id'] in cset:
                cohort_map[row['gaia_source_id']] = row
        for row in csv.DictReader(ln.decode() for ln in zf.open('real_search/scores.csv')):
            if row['gaia_source_id'] in cset:
                score_rows.append(row)

    prog = json.loads((repo_root / '03_validation/phase33/expansion/PROGRESS_SUMMARY.json').read_text())
    for entry in prog['by_batch']:
        bp = entry['batch']
        if bp.startswith('/tmp/'):
            continue
        p = repo_root / bp
        bsum = json.loads((p / 'real_search/summary.json').read_text())
        cset = set(bsum['complete_source_ids'])
        with (p / 'cohort_lock.csv').open() as fh:
            for row in csv.DictReader(fh):
                if row['gaia_source_id'] in cset:
                    cohort_map[row['gaia_source_id']] = row
        with (p / 'real_search/scores.csv').open() as fh:
            for row in csv.DictReader(fh):
                if row['gaia_source_id'] in cset:
                    score_rows.append(row)

    if len(cohort_map) != EXPECTED_COUNTS['P33_ZTF']:
        raise RuntimeError(f"Expected {EXPECTED_COUNTS['P33_ZTF']} P33 complete stars, got {len(cohort_map)}")
    return cohort_map, score_rows


def _load_p35b_complete_and_scores(repo_root: pathlib.Path):
    """Return (cohort_map, score_rows) for the exact 474 completed Phase 35B stars."""
    coh_all = {
        r['gaia_source_id']: r
        for r in csv.DictReader((repo_root / '03_validation/phase35/part_b/results/cohort_lock.csv').open())
    }
    cohort_map: dict[str, dict] = {}
    score_rows: list[dict] = []
    for bdir in sorted((repo_root / '03_validation/phase35/part_b/results/batches').glob('batch_*')):
        bsum = json.loads((bdir / 'real_search/summary.json').read_text())
        cset = set(bsum['complete_source_ids'])
        for sid in cset:
            cohort_map[sid] = coh_all[sid]
        with gzip.open(bdir / 'real_search/scores.csv.gz', 'rt') as fh:
            for row in csv.DictReader(fh):
                if row['gaia_source_id'] in cset:
                    score_rows.append(row)
    if len(cohort_map) != EXPECTED_COUNTS['P35B_ZTF']:
        raise RuntimeError(f"Expected {EXPECTED_COUNTS['P35B_ZTF']} P35B complete stars, got {len(cohort_map)}")
    return cohort_map, score_rows


def assemble_searched_catalog(repo_root: pathlib.Path = ROOT) -> pd.DataFrame:
    """Assemble the exact 3,234-star completed real-sky catalog with per-star coverage stats."""
    repo_root = pathlib.Path(repo_root)

    # 1. Phase 31 (ASAS-SN, 115)
    p30_coh = {
        r['gaia_source_id']: r
        for r in csv.DictReader((repo_root / '03_validation/phase30/results/cohort_lock.csv').open())
    }
    p31_scores = list(_iter_p31_scores(repo_root))
    p31_sids = sorted({r['gaia_source_id'] for r in p31_scores if r.get('mode') == 'FULL_BAND_CURVE'})
    if len(p31_sids) != EXPECTED_COUNTS['P31_ASASSN']:
        raise RuntimeError(f"Expected {EXPECTED_COUNTS['P31_ASASSN']} P31 stars, got {len(p31_sids)}")
    p31_coh = {sid: p30_coh[sid] for sid in p31_sids}

    # 2. Phase 32 (ZTF, 97)
    p32_coh_all = {
        r['gaia_source_id']: r
        for r in csv.DictReader((repo_root / '03_validation/phase32/results/cohort_lock.csv').open())
    }
    p32_scores = list(_iter_p32_scores(repo_root))
    p32_sids = sorted({r['gaia_source_id'] for r in p32_scores if r.get('mode') == 'FULL_BAND_CURVE'})
    if len(p32_sids) != EXPECTED_COUNTS['P32_ZTF']:
        raise RuntimeError(f"Expected {EXPECTED_COUNTS['P32_ZTF']} P32 stars, got {len(p32_sids)}")
    p32_coh = {sid: p32_coh_all[sid] for sid in p32_sids}

    # 3. Phase 33 (ZTF, 2,548) and 4. Phase 35B (ZTF, 474)
    p33_coh, p33_scores = _load_p33_complete_and_scores(repo_root)
    p35b_coh, p35b_scores = _load_p35b_complete_and_scores(repo_root)

    datasets = (
        ('P31_ASASSN', 'ASAS-SN', 'descriptive_asassn', p31_coh, p31_scores),
        ('P32_ZTF', 'ZTF', 'secondary_ztf_p32', p32_coh, p32_scores),
        ('P33_ZTF', 'ZTF', 'primary_ztf_20cones', p33_coh, p33_scores),
        ('P35B_ZTF', 'ZTF', 'primary_ztf_20cones', p35b_coh, p35b_scores),
    )

    records: list[dict] = []
    seen: set[str] = set()
    for phase_tag, survey, pop_group, coh_map, score_rows in datasets:
        per_star_bands: dict[str, set[str]] = collections.defaultdict(set)
        per_star_n_ground: dict[str, list[int]] = collections.defaultdict(list)
        per_star_n_al: dict[str, list[int]] = collections.defaultdict(list)
        per_star_n_visits: dict[str, list[int]] = collections.defaultdict(list)
        per_star_t0_120: dict[str, set[int]] = collections.defaultdict(set)
        per_star_t0_60: dict[str, set[int]] = collections.defaultdict(set)
        per_star_flags: dict[str, int] = collections.Counter()

        for r in score_rows:
            sid = str(r['gaia_source_id'])
            if sid not in coh_map:
                continue
            cand = str(r.get('candidate', '')).strip().lower() in ('true', '1', 't')
            if cand:
                per_star_flags[sid] += 1
            mode = str(r.get('mode', '')).strip()
            band = str(r.get('band', '')).strip()
            if mode == 'FULL_BAND_CURVE':
                if band:
                    per_star_bands[sid].add(band)
                ng = _safe_float(r.get('n_ground'))
                na = _safe_float(r.get('n_AL'))
                nv = _safe_float(r.get('n_visits'))
                if math.isfinite(ng):
                    per_star_n_ground[sid].append(int(round(ng)))
                if math.isfinite(na):
                    per_star_n_al[sid].append(int(round(na)))
                if math.isfinite(nv):
                    per_star_n_visits[sid].append(int(round(nv)))
            else:
                t0 = _safe_float(r.get('t0_tcb'))
                te = _safe_float(r.get('tE_days'))
                if math.isfinite(t0) and math.isfinite(te):
                    t0_i = int(round(t0))
                    te_i = int(round(te))
                    if te_i == 120:
                        per_star_t0_120[sid].add(t0_i)
                    elif te_i == 60:
                        per_star_t0_60[sid].add(t0_i)

        for sid in sorted(coh_map, key=int):
            if sid in seen:
                raise RuntimeError(f'Duplicate source_id across phases: {sid}')
            seen.add(sid)
            c = coh_map[sid]
            bands = sorted(per_star_bands[sid])
            t0_120 = sorted(per_star_t0_120[sid])
            t0_60 = sorted(per_star_t0_60[sid])
            t0_120_late = [t for t in t0_120 if 3050 <= t <= 3500]
            t0_120_mid = [t for t in t0_120 if 2500 <= t < 3050]
            t0_120_early = [t for t in t0_120 if 1900 <= t < 2500]
            records.append({
                'gaia_source_id': sid,
                'phase': phase_tag,
                'survey': survey,
                'population_group': pop_group,
                'field': str(c['field']),
                'gaia_ra': _safe_float(c.get('gaia_ra')),
                'gaia_dec': _safe_float(c.get('gaia_dec')),
                'gaia_l': _safe_float(c.get('gaia_l')),
                'gaia_b': _safe_float(c.get('gaia_b')),
                'gaia_g_mag': _safe_float(c.get('gaia_g_mag')),
                'gaia_pmra': _safe_float(c.get('gaia_pmra')),
                'gaia_pmdec': _safe_float(c.get('gaia_pmdec')),
                'gaia_ruwe': _safe_float(c.get('gaia_ruwe')),
                'f_frac_16as': _safe_float(c.get('f_frac_16as')),
                'bands': ';'.join(bands),
                'n_bands': len(bands),
                'has_g_band': ('g' in bands) or ('zg' in bands),
                'has_r_band': 'zr' in bands,
                'has_v_band': 'V' in bands,
                'med_n_ground': float(np.median(per_star_n_ground[sid])) if per_star_n_ground[sid] else math.nan,
                'med_n_al': float(np.median(per_star_n_al[sid])) if per_star_n_al[sid] else math.nan,
                'med_n_visits': float(np.median(per_star_n_visits[sid])) if per_star_n_visits[sid] else math.nan,
                'n_t0_120': len(t0_120),
                'n_t0_120_early': len(t0_120_early),
                'n_t0_120_mid': len(t0_120_mid),
                'n_t0_120_late': len(t0_120_late),
                't0_120_min': float(t0_120[0]) if t0_120 else math.nan,
                't0_120_max': float(t0_120[-1]) if t0_120 else math.nan,
                'n_t0_60': len(t0_60),
                'n_flags': int(per_star_flags[sid]),
            })

    df = pd.DataFrame(records).sort_values(['phase', 'field', 'gaia_source_id']).reset_index(drop=True)
    if len(df) != EXPECTED_TOTAL_STARS:
        raise RuntimeError(f'Expected {EXPECTED_TOTAL_STARS} stars, got {len(df)}')
    if int(df['n_flags'].sum()) != 0:
        raise RuntimeError(f"Expected 0 real-sky flags, got {int(df['n_flags'].sum())}")
    return df


def fetch_gaia_dr4_distances(
    source_ids: Iterable[str],
    raw_dir: pathlib.Path,
    chunk_size: int = 500,
) -> pd.DataFrame:
    """One-shot read-only Gaia DR4 TAP async UWS query for parallax/distance metadata."""
    ids = sorted({str(s).strip() for s in source_ids}, key=int)
    raw_dir = pathlib.Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    raw = A28.RawP28(raw_dir, offline=False)

    all_rows: list[dict] = []
    cols_sql = ','.join(GAIA_DISTANCE_COLS)
    for idx in range(0, len(ids), chunk_size):
        chunk = ids[idx:idx + chunk_size]
        key = f'p38_gaia_dist_chunk_{idx // chunk_size:02d}'
        q = (
            f'SELECT {cols_sql} FROM gaiadr4.gaia_source '
            f'WHERE source_id IN ({",".join(chunk)}) ORDER BY source_id'
        )
        rows, status = raw.gaia_async(key, q, list(GAIA_DISTANCE_COLS), maxrec=chunk_size + 50, max_polls=90)
        if status != 'OK':
            raise RuntimeError(f'Gaia DR4 async TAP failed on {key}: {status}')
        if len(rows) != len(chunk):
            raise RuntimeError(f'Gaia DR4 row count mismatch on {key}: got {len(rows)} expected {len(chunk)}')
        all_rows.extend(rows)
        print(f'[P38-GAIA] {key}: {len(rows)}/{len(chunk)} OK (total {len(all_rows)}/{len(ids)})', flush=True)

    df = pd.DataFrame(all_rows)
    df['source_id'] = df['source_id'].astype(str)
    for col in GAIA_DISTANCE_COLS:
        if col != 'source_id':
            df[col] = pd.to_numeric(df[col], errors='coerce')
    df = df.sort_values('source_id', key=lambda s: s.astype(np.int64)).reset_index(drop=True)
    if set(df['source_id']) != set(ids):
        raise RuntimeError('Fetched Gaia DR4 source_ids do not match requested 3,234 IDs')
    return df


def edsd_scale_length_kpc(l_deg: float, b_deg: float, base_scale_kpc: float = 1.35) -> float:
    """Sightline-dependent Galactic scale length L(l, b) for the EDSD distance prior.

    Uses the Bailer-Jones et al. (2018) baseline L_0 = 1.35 kpc modulated gently by
    Galactic latitude (shorter effective scale height at higher |b|, longer toward the
    inner Galaxy). For our |b| ~ 14 deg fields, L lies near 1.2–1.5 kpc; sensitivity
    checks also evaluate fixed L in {0.75, 1.35, 2.50} kpc.
    """
    b_rad = math.radians(abs(float(b_deg)))
    l_rad = math.radians(float(l_deg))
    # Smooth thin-disk + halo effective sightline scale length bounded to [0.6, 2.5] kpc
    geom = 1.0 / max(0.35, math.sin(b_rad) / 0.25)
    az = 1.0 + 0.15 * math.cos(l_rad)
    return float(np.clip(base_scale_kpc * (0.65 + 0.35 * geom) * az, 0.6, 2.5))


def distance_posterior_quadrature(
    parallax_mas: float,
    parallax_err_mas: float,
    scale_length_kpc: float = 1.35,
    parallax_bias_mas: float = 0.0,
    r_min_kpc: float = 0.05,
    r_max_kpc: float = 20.0,
    n_grid: int = 240,
) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """Compute normalized EDSD distance posterior P(r | varpi, sigma_varpi, L).

    Prior: P(r | L) proportional to r^2 * exp(-r / L) for r > 0 (Bailer-Jones 2015, 2018).
    Likelihood: Gaussian in parallax around 1/r (with r in kpc and parallax in mas).
    If parallax or parallax_error is missing/non-positive, falls back cleanly to the prior.
    """
    r_grid = np.geomspace(r_min_kpc, r_max_kpc, n_grid)
    dr = np.gradient(r_grid)
    log_prior = 2.0 * np.log(r_grid) - r_grid / float(scale_length_kpc)

    varpi = _safe_float(parallax_mas)
    sig = _safe_float(parallax_err_mas)
    bias = _safe_float(parallax_bias_mas)
    if not math.isfinite(bias):
        bias = 0.0
    if math.isfinite(varpi) and math.isfinite(sig) and sig > 0.0:
        varpi_corr = varpi - bias
        log_like = -0.5 * ((varpi_corr - 1.0 / r_grid) / sig) ** 2
        log_post = log_prior + log_like
        used_parallax = True
    else:
        log_post = log_prior
        used_parallax = False

    log_post -= float(np.max(log_post))
    weights = np.exp(log_post) * dr
    total = float(np.sum(weights))
    if not math.isfinite(total) or total <= 0.0:
        weights = np.exp(log_prior - float(np.max(log_prior))) * dr
        total = float(np.sum(weights))
    weights /= total

    cdf = np.cumsum(weights)
    q16 = float(np.interp(0.16, cdf, r_grid))
    q50 = float(np.interp(0.50, cdf, r_grid))
    q84 = float(np.interp(0.84, cdf, r_grid))
    mean_r = float(np.sum(weights * r_grid))
    return r_grid, weights, {
        'd_mean_kpc': mean_r,
        'd_q16_kpc': q16,
        'd_median_kpc': q50,
        'd_q84_kpc': q84,
        'used_parallax': used_parallax,
    }


def build_locked_catalog(
    out_dir: pathlib.Path,
    repo_root: pathlib.Path = ROOT,
    fetch_gaia: bool = False,
    raw_dir: pathlib.Path | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Assemble 3,234-star catalog, attach Gaia DR4 distances, and lock outputs."""
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cat = assemble_searched_catalog(repo_root)
    dist_path = out_dir / 'gaia_dr4_distances_3234.csv'

    if fetch_gaia or not dist_path.is_file():
        if not fetch_gaia:
            raise FileNotFoundError(f'Missing locked Gaia DR4 distance file: {dist_path}')
        if raw_dir is None:
            raw_dir = out_dir / '_raw_gaia_tap_cache'
        dist_df = fetch_gaia_dr4_distances(cat['gaia_source_id'].tolist(), raw_dir)
        dist_df.to_csv(dist_path, index=False, lineterminator='\n')
    else:
        dist_df = pd.read_csv(dist_path, dtype={'source_id': str})

    merged = cat.merge(dist_df, left_on='gaia_source_id', right_on='source_id', how='left', validate='one_to_one')
    if len(merged) != EXPECTED_TOTAL_STARS or merged['source_id'].isna().any():
        raise RuntimeError('Gaia DR4 distance merge failed to match all 3,234 stars')
    merged = merged.drop(columns=['source_id'])

    # Compute per-star EDSD distance posterior summaries (with zero-point bias correction)
    d_med = []
    d_mean = []
    d_q16 = []
    d_q84 = []
    l_scales = []
    used_plx = []
    for row in merged.itertuples(index=False):
        l_kpc = edsd_scale_length_kpc(row.gaia_l, row.gaia_b)
        _, _, st = distance_posterior_quadrature(
            row.parallax,
            row.parallax_error,
            scale_length_kpc=l_kpc,
            parallax_bias_mas=row.tentative_parallax_bias,
        )
        l_scales.append(l_kpc)
        d_med.append(st['d_median_kpc'])
        d_mean.append(st['d_mean_kpc'])
        d_q16.append(st['d_q16_kpc'])
        d_q84.append(st['d_q84_kpc'])
        used_plx.append(st['used_parallax'])

    merged['edsd_scale_kpc'] = l_scales
    merged['d_edsd_median_kpc'] = d_med
    merged['d_edsd_mean_kpc'] = d_mean
    merged['d_edsd_q16_kpc'] = d_q16
    merged['d_edsd_q84_kpc'] = d_q84
    merged['used_parallax'] = used_plx
    merged['d_gspphot_kpc'] = merged['distance_gspphot'] / 1000.0

    cat_path = out_dir / 'searched_stars_3234.csv'
    merged.to_csv(cat_path, index=False, lineterminator='\n')

    summary = {
        'total_stars': int(len(merged)),
        'by_phase': {k: int(v) for k, v in merged['phase'].value_counts().sort_index().items()},
        'by_survey': {k: int(v) for k, v in merged['survey'].value_counts().sort_index().items()},
        'n_fields': int(merged['field'].nunique()),
        'n_flags_total': int(merged['n_flags'].sum()),
        'n_finite_parallax': int(merged['parallax'].notna().sum()),
        'n_positive_parallax': int((merged['parallax'] > 0).sum()),
        'n_snr_gt_5': int((merged['parallax_over_error'] > 5.0).sum()),
        'n_snr_gt_10': int((merged['parallax_over_error'] > 10.0).sum()),
        'n_finite_distance_gspphot': int(merged['distance_gspphot'].notna().sum()),
        'edsd_median_kpc_quantiles': {
            'p05': float(np.nanquantile(merged['d_edsd_median_kpc'], 0.05)),
            'p16': float(np.nanquantile(merged['d_edsd_median_kpc'], 0.16)),
            'p50': float(np.nanquantile(merged['d_edsd_median_kpc'], 0.50)),
            'p84': float(np.nanquantile(merged['d_edsd_median_kpc'], 0.84)),
            'p95': float(np.nanquantile(merged['d_edsd_median_kpc'], 0.95)),
            'mean': float(np.nanmean(merged['d_edsd_median_kpc'])),
        },
        'gspphot_kpc_quantiles': {
            'p16': float(np.nanquantile(merged['d_gspphot_kpc'].dropna(), 0.16)) if merged['d_gspphot_kpc'].notna().any() else math.nan,
            'p50': float(np.nanquantile(merged['d_gspphot_kpc'].dropna(), 0.50)) if merged['d_gspphot_kpc'].notna().any() else math.nan,
            'p84': float(np.nanquantile(merged['d_gspphot_kpc'].dropna(), 0.84)) if merged['d_gspphot_kpc'].notna().any() else math.nan,
        },
        'by_survey_median_distance_kpc': {
            survey: float(np.nanmedian(grp['d_edsd_median_kpc']))
            for survey, grp in merged.groupby('survey')
        },
        'sha256_gaia_dr4_distances_3234': sha256_file(dist_path),
        'sha256_searched_stars_3234': sha256_file(cat_path),
    }
    sum_path = out_dir / 'catalog_summary.json'
    sum_path.write_text(json.dumps(summary, indent=2) + '\n')

    lock_files = ('gaia_dr4_distances_3234.csv', 'searched_stars_3234.csv', 'catalog_summary.json')
    (out_dir / 'DATA_LOCK.sha256').write_text(
        ''.join(f'{sha256_file(out_dir / name)}  {name}\n' for name in lock_files)
    )
    return merged, summary


def main() -> None:
    parser = argparse.ArgumentParser(description='Assemble Phase 38 3,234-star catalog and Gaia DR4 distances.')
    parser.add_argument('--out', type=pathlib.Path, default=ROOT / '03_validation/phase38/data')
    parser.add_argument('--fetch-gaia-distances', action='store_true')
    parser.add_argument('--raw-cache', type=pathlib.Path, default=None)
    args = parser.parse_args()
    _, summary = build_locked_catalog(
        out_dir=args.out,
        repo_root=ROOT,
        fetch_gaia=args.fetch_gaia_distances,
        raw_dir=args.raw_cache,
    )
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    main()
