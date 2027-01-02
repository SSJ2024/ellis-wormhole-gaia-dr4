"""Phase 39 Objective 3: Archival Gaia DR4 + OGLE-IV / KMTNet Galactic Bulge Audit & Detector v5 Transfer.

100% locally archived data (zero external network calls):
  - Part 3A: Complete 2,385-star archival funnel (survival vs G, rejection causes, temporal overlap,
             Gaia transit count, AL astrometric error, excess noise, RUWE, crowding, OGLE blending fbl,
             and KMTNet overlap) from `archives/v0.19.0/phase19_completeness_ledger.csv` +
             `archives/v0.18.0/phase18_{discovery,val_gd}_cadences.csv`, contrasted against
             Northern |b|=14 deg ZTF (`03_validation/phase38/data/searched_stars_3234.csv`).
  - Part 3B: Re-audit of all 448 archived Phase 22 bulge Ellis injections + 891 controls
             (`archives/v0.22.0/scores.csv`) stratified by G, thetaE, tE, |u0|, blending, and survey mode.
  - Part 3C: Direct frozen Detector v5 bulge transfer test on 18 archived Phase 18 DISCOVERY_EWS
             Galactic bulge stars (6 bright G<=16.5, 6 mid 16.5-17.5, 6 faint 17.5-18.0) using raw
             Gaia DR4 epoch tables via `D30.load_gaia_real_v5` and real OGLE residual backgrounds
             via `B19._background_for_injection` (72 Ellis + 72 matched ordinary point-lens controls).
"""

from __future__ import annotations

import hashlib
import io
import json
import math
import os
import pathlib
import sys
import time
import zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

import phase19_blind as B19
import phase19_models as M19
import phase30_detector as D30
import phase35_prepare as P35
import phase38_population as P38
import phase39_u0_kinematics as O2

NS_P39_O3 = 'ellis-p39-bulge-v5-transfer-v1'
OUT_DIR = ROOT / '03_validation/phase39/results'

P19_LEDGER = ROOT / 'archives/v0.19.0/phase19_completeness_ledger.csv'
P18_DISC_CAD = ROOT / 'archives/v0.18.0/phase18_discovery_cadences.csv'
P18_GD_CAD = ROOT / 'archives/v0.18.0/phase18_val_gd_cadences.csv'
P22_SCORES = ROOT / 'archives/v0.22.0/scores.csv'
P38_STARS = ROOT / '03_validation/phase38/data/searched_stars_3234.csv'

BULGE_ARMS = (
    {'arm': 'bulge_a1M_u_low',   'throat_km': 1.0e6, 'u0_lo': 0.10, 'u0_hi': 0.35},
    {'arm': 'bulge_a1M_u_mid',   'throat_km': 1.0e6, 'u0_lo': 0.35, 'u0_hi': 1.15},
    {'arm': 'bulge_a100k_u_low', 'throat_km': 1.0e5, 'u0_lo': 0.10, 'u0_hi': 0.35},
    {'arm': 'bulge_a100k_u_mid', 'throat_km': 1.0e5, 'u0_lo': 0.35, 'u0_hi': 1.15},
)

BULGE_G_BINS = (
    ('bright_le16p5', 0.0, 16.5),
    ('mid_16p5_17p5', 16.5, 17.5),
    ('faint_17p5_18p0', 17.5, 18.0),
)


def clopper_pearson_95(k: int, n: int) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 1.0)
    lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
    return lo, hi


def _rng(tag: str) -> np.random.Generator:
    digest = hashlib.sha256(f'{NS_P39_O3}:{tag}'.encode('ascii')).digest()[:8]
    return np.random.default_rng(int.from_bytes(digest, 'big'))


def _qstats(series: pd.Series) -> dict:
    v = pd.to_numeric(series, errors='coerce').dropna().to_numpy(dtype=float)
    if len(v) == 0:
        return {'n': 0, 'p16': None, 'p50': None, 'p84': None, 'mean': None}
    q16, q50, q84 = np.percentile(v, [16, 50, 84])
    return {
        'n': int(len(v)),
        'p16': round(float(q16), 4),
        'p50': round(float(q50), 4),
        'p84': round(float(q84), 4),
        'mean': round(float(np.mean(v)), 4),
    }


def run_part3a_archival_funnel() -> tuple[pd.DataFrame, dict]:
    """Audit all 2,385 archived Phase 18/19 low-latitude stars vs Northern ZTF."""
    l19 = pd.read_csv(P19_LEDGER, dtype={'source_id': str})
    c18_d = pd.read_csv(P18_DISC_CAD, dtype={'source_id': str})
    c18_g = pd.read_csv(P18_GD_CAD, dtype={'source_id': str})
    cad_cols = [
        'source_id', 'fbl', 'gaia_parallax', 'gaia_parallax_error', 'gaia_excess_noise',
        'gaia_blended', 'gaia_unreliable_ast', 'gaia_nss',
        'n_in_1arcsec', 'n_bright_comp_1arcsec', 'n_neighbors_2arcsec',
        'brightest_neighbor_dmag_2arcsec',
    ]
    cad = pd.concat([c18_d[cad_cols], c18_g[cad_cols]], ignore_index=True).drop_duplicates('source_id')
    merged = l19.merge(cad, on='source_id', how='left')
    merged['bwsb_g175'] = merged['bwsb_g175'].fillna(False).astype(bool)
    merged['bwsb_g18'] = merged['bwsb_g18'].fillna(False).astype(bool)
    merged['bwsb_g185'] = merged['bwsb_g185'].fillna(False).astype(bool)
    merged['has_kmt'] = merged['kmt_n_streams'].fillna(0) > 0
    merged['fbl_clipped'] = pd.to_numeric(merged['fbl'], errors='coerce').clip(0.0, 1.0)
    # Approximate Gaia+OGLE temporal overlap per star
    ov_lo = np.maximum(pd.to_numeric(merged['gaia_t_min'], errors='coerce'),
                       pd.to_numeric(merged['ogle_t_min'], errors='coerce'))
    ov_hi = np.minimum(pd.to_numeric(merged['gaia_t_max'], errors='coerce'),
                       pd.to_numeric(merged['ogle_t_max'], errors='coerce'))
    merged['joint_overlap_d'] = np.maximum(ov_hi - ov_lo, 0.0)

    # EWS Galactic bulge G-bin survival table
    ews = merged[merged['cohort'] == 'DISCOVERY_EWS'].copy()
    g_edges = [(0.0, 15.5, '<=15.5'), (15.5, 16.5, '15.5-16.5'), (16.5, 17.5, '16.5-17.5'),
               (17.5, 18.0, '17.5-18.0'), (18.0, 18.5, '18.0-18.5'), (18.5, 25.0, '>18.5')]
    funnel_rows = []
    for lo, hi, label in g_edges:
        sub = ews[(ews['gaia_g_mag'] > lo) & (ews['gaia_g_mag'] <= hi)]
        n = len(sub)
        n_g18 = int(sub['bwsb_g18'].sum())
        n_g185 = int(sub['bwsb_g185'].sum())
        n_kmt = int(sub['has_kmt'].sum())
        pass_sub = sub[sub['bwsb_g185']]
        funnel_rows.append({
            'g_bin': label,
            'g_lo': lo,
            'g_hi': hi,
            'n_enrolled_ews': n,
            'share_of_ews': round(n / len(ews), 4) if len(ews) else 0.0,
            'n_pass_bwsb_g18': n_g18,
            'rate_pass_bwsb_g18': round(n_g18 / n, 4) if n else 0.0,
            'n_pass_bwsb_g185': n_g185,
            'rate_pass_bwsb_g185': round(n_g185 / n, 4) if n else 0.0,
            'n_with_kmtnet': n_kmt,
            'med_gaia_n': round(float(sub['gaia_n'].median()), 1) if n else None,
            'med_al_err_mas': round(float(sub['gaia_med_al_err'].median()), 4) if n else None,
            'med_excess_noise_mas': round(float(sub['gaia_excess_noise'].median()), 4) if n else None,
            'med_ruwe': round(float(sub['gaia_ruwe'].median()), 3) if n else None,
            'med_joint_overlap_d': round(float(sub['joint_overlap_d'].median()), 1) if n else None,
            'med_ogle_span_d': round(float(sub['ogle_span_d'].median()), 1) if n else None,
            'med_n_nbr_2as': round(float(sub['n_neighbors_2arcsec'].median()), 2) if sub['n_neighbors_2arcsec'].notna().any() else None,
            'p16_fbl': round(float(sub['fbl_clipped'].quantile(0.16)), 3) if sub['fbl_clipped'].notna().any() else None,
            'med_fbl': round(float(sub['fbl_clipped'].median()), 3) if sub['fbl_clipped'].notna().any() else None,
            'pass_med_al_err_mas': round(float(pass_sub['gaia_med_al_err'].median()), 4) if len(pass_sub) else None,
        })
    funnel_df = pd.DataFrame(funnel_rows)

    # Compare against Northern |b|=14 ZTF sample (3,119 stars)
    p38 = pd.read_csv(P38_STARS, dtype={'gaia_source_id': str})
    ztf = p38[p38['survey'] == 'ZTF']
    ews_g18 = ews[ews['bwsb_g18']]
    ews_g165 = ews[ews['bwsb_g18'] & (ews['gaia_g_mag'] <= 16.5)]
    gd = merged[merged['cohort'].isin(['DISCOVERY_GD_BLG', 'VAL_SKY_GD'])]

    audit_3a = {
        'total_phase19_ledger_stars': int(len(merged)),
        'cohort_counts': merged['cohort'].value_counts().to_dict(),
        'ews_bulge_total': int(len(ews)),
        'ews_bulge_pass_bwsb_g175': int(ews['bwsb_g175'].sum()),
        'ews_bulge_pass_bwsb_g18': int(ews['bwsb_g18'].sum()),
        'ews_bulge_pass_bwsb_g185': int(ews['bwsb_g185'].sum()),
        'ews_bulge_survival_g18': round(float(ews['bwsb_g18'].mean()), 4),
        'ews_bulge_survival_g185': round(float(ews['bwsb_g185'].mean()), 4),
        'ews_bulge_bright_g165_enrolled': int((ews['gaia_g_mag'] <= 16.5).sum()),
        'ews_bulge_bright_g165_usable': int(len(ews_g165)),
        'ews_bulge_bright_g165_quality_survival': round(float(len(ews_g165) / max(1, (ews['gaia_g_mag'] <= 16.5).sum())), 4),
        'ews_bulge_bright_g165_yield_of_all_ews': round(float(len(ews_g165) / len(ews)), 4),
        'ews_bulge_kmtnet_total': int(ews['has_kmt'].sum()),
        'ews_bulge_kmtnet_in_g18': int(ews_g18['has_kmt'].sum()),
        'ews_fail_reason_bwsb': ews['fail_reason_bwsb'].value_counts(dropna=False).to_dict(),
        'inner_disk_gd_total': int(len(gd)),
        'inner_disk_gd_pass_bwsb_g18': int(gd['bwsb_g18'].sum()),
        'quality_comparison': {
            'ews_bulge_all_1679': {
                'abs_glat_deg': _qstats(ews['glat'].abs()),
                'gaia_g_mag': _qstats(ews['gaia_g_mag']),
                'gaia_n': _qstats(ews['gaia_n']),
                'gaia_med_al_err_mas': _qstats(ews['gaia_med_al_err']),
                'gaia_excess_noise_mas': _qstats(ews['gaia_excess_noise']),
                'gaia_ruwe': _qstats(ews['gaia_ruwe']),
                'joint_overlap_d': _qstats(ews['joint_overlap_d']),
                'ogle_span_d': _qstats(ews['ogle_span_d']),
                'n_neighbors_2arcsec': _qstats(ews['n_neighbors_2arcsec']),
                'fbl_clipped': _qstats(ews['fbl_clipped']),
            },
            'ews_bulge_bwsb_g18_592': {
                'abs_glat_deg': _qstats(ews_g18['glat'].abs()),
                'gaia_g_mag': _qstats(ews_g18['gaia_g_mag']),
                'gaia_n': _qstats(ews_g18['gaia_n']),
                'gaia_med_al_err_mas': _qstats(ews_g18['gaia_med_al_err']),
                'gaia_excess_noise_mas': _qstats(ews_g18['gaia_excess_noise']),
                'gaia_ruwe': _qstats(ews_g18['gaia_ruwe']),
                'joint_overlap_d': _qstats(ews_g18['joint_overlap_d']),
                'n_neighbors_2arcsec': _qstats(ews_g18['n_neighbors_2arcsec']),
                'fbl_clipped': _qstats(ews_g18['fbl_clipped']),
            },
            'ews_bulge_bright_g165_120': {
                'abs_glat_deg': _qstats(ews_g165['glat'].abs()),
                'gaia_g_mag': _qstats(ews_g165['gaia_g_mag']),
                'gaia_n': _qstats(ews_g165['gaia_n']),
                'gaia_med_al_err_mas': _qstats(ews_g165['gaia_med_al_err']),
                'gaia_excess_noise_mas': _qstats(ews_g165['gaia_excess_noise']),
                'gaia_ruwe': _qstats(ews_g165['gaia_ruwe']),
                'joint_overlap_d': _qstats(ews_g165['joint_overlap_d']),
                'n_neighbors_2arcsec': _qstats(ews_g165['n_neighbors_2arcsec']),
                'fbl_clipped': _qstats(ews_g165['fbl_clipped']),
            },
            'northern_ztf_b14_3119': {
                'abs_glat_deg': _qstats(ztf['gaia_b'].abs()),
                'gaia_g_mag': _qstats(ztf['gaia_g_mag']),
                'gaia_n': _qstats(ztf['med_n_al']),
                'gaia_ruwe': _qstats(ztf['gaia_ruwe']),
                'f_frac_16as': _qstats(ztf['f_frac_16as']),
                'd_edsd_median_kpc': _qstats(ztf['d_edsd_median_kpc']),
            },
        },
        'selection_caveat': (
            'DISCOVERY_EWS (1,679 stars) is an OGLE-IV Early Warning System microlensing-alert sample '
            '(selected because a microlensing alert occurred in OGLE-IV), whereas DISCOVERY_GD/VAL_SKY_GD '
            '(409 stars) are inner-disk fields. Unbiased bulge field stars will have at least as much '
            'blending/crowding and faint-end attrition unless bright giants (G <= 16.5) are explicitly pre-selected via Gaia DR4.'
        ),
    }
    return funnel_df, audit_3a


def run_part3b_phase22_reaudit() -> tuple[pd.DataFrame, dict]:
    """Stratify all 448 Phase 22 bulge Ellis injections + 891 controls."""
    sc = pd.read_csv(P22_SCORES, dtype={'source_id': str})
    el = sc[sc['truth'] == 'ellis'].copy()
    ctrl = sc[sc['truth'] != 'ellis'].copy()

    el['abs_u0'] = el['true_u0'].abs()
    el['g_bin'] = pd.cut(el['gaia_g_mag'], [0.0, 16.5, 17.5, 18.0],
                         labels=['<=16.5', '16.5-17.5', '17.5-18.0'])
    el['u0_bin'] = pd.cut(el['abs_u0'], [0.0, 0.35, 0.75, 1.15, 2.5],
                          labels=['0-0.35', '0.35-0.75', '0.75-1.15', '1.15-2.0'])

    rows = []
    for suite, g in el.groupby('suite'):
        for gb, s in g.groupby('g_bin', observed=False):
            n = len(s)
            k = int(s['candidate'].sum())
            lo, hi = clopper_pearson_95(k, n)
            rows.append({
                'suite': suite,
                'g_bin': str(gb),
                'n': n,
                'detected': k,
                'rate': round(k / n, 4) if n else None,
                'ci95_lo': round(lo, 4) if n else None,
                'ci95_hi': round(hi, 4) if n else None,
                'med_thetaE': round(float(s['true_thetaE'].median()), 2) if n else None,
                'med_tE': round(float(s['true_tE'].median()), 1) if n else None,
                'med_frac_I': round(float(s['true_frac_I'].median()), 3) if n else None,
            })
    strat_df = pd.DataFrame(rows)

    # Also summarize fresh_benchmark by thetaE x G_bin (cleanest transfer benchmark vs Northern ZTF 97.5%)
    fb = el[el['suite'] == 'fresh_benchmark']
    fb_table = {}
    for th in sorted(fb['true_thetaE'].unique()):
        sub_th = fb[fb['true_thetaE'] == th]
        by_g = {}
        for gb, s in sub_th.groupby('g_bin', observed=False):
            by_g[str(gb)] = {'n': int(len(s)), 'detected': int(s['candidate'].sum()),
                             'rate': round(float(s['candidate'].mean()), 4) if len(s) else None}
        fb_table[f'thetaE_{th:.0f}mas'] = {
            'total_n': int(len(sub_th)),
            'total_detected': int(sub_th['candidate'].sum()),
            'total_rate': round(float(sub_th['candidate'].mean()), 4),
            'by_g_bin': by_g,
        }

    # Summarize all 448 Ellis across u0 bins and survey_mode
    u0_summary = {}
    for ub, s in el.groupby('u0_bin', observed=False):
        u0_summary[str(ub)] = {'n': int(len(s)), 'detected': int(s['candidate'].sum()),
                               'rate': round(float(s['candidate'].mean()), 4) if len(s) else None}

    summary_3b = {
        'total_ellis_trials': int(len(el)),
        'total_ellis_detected': int(el['candidate'].sum()),
        'total_control_trials': int(len(ctrl)),
        'total_control_false_alarms': int(ctrl['candidate'].sum()),
        'by_suite': {
            su: {
                'n': int(len(g)),
                'detected': int(g['candidate'].sum()),
                'rate': round(float(g['candidate'].mean()), 4),
                'top_reject_stages': g['reject_stage'].value_counts().head(5).to_dict(),
                'ogle_only_rate': round(float(g[g['survey_mode'] == 'OGLE+Gaia']['candidate'].mean()), 4),
                'ogle_kmt_rate': round(float(g[g['survey_mode'] == 'OGLE+KMTNet+Gaia']['candidate'].mean()), 4),
            }
            for su, g in el.groupby('suite')
        },
        'fresh_benchmark_by_thetaE_and_G': fb_table,
        'all_ellis_by_u0_bin': u0_summary,
    }
    return strat_df, summary_3b


def select_part3c_bulge_cohort(n_per_gbin: int = 6) -> tuple[pd.DataFrame, dict[str, dict[str, bytes]]]:
    """Select 18 archived Phase 18 DISCOVERY_EWS bulge stars (6 per G bin) with raw Gaia + derived OGLE."""
    l19 = pd.read_csv(P19_LEDGER, dtype={'source_id': str})
    c18 = pd.read_csv(P18_DISC_CAD, dtype={'source_id': str})
    ews = l19[(l19['cohort'] == 'DISCOVERY_EWS') & (l19['bwsb_g18'] == True)].merge(
        c18[['source_id', 'fbl', 'gaia_excess_noise', 'n_neighbors_2arcsec', 'gaia_pmra', 'gaia_pmdec']],
        on='source_id', how='inner',
    )
    ews = ews[ews['fbl'].notna()].copy()

    # Index available raw Gaia + derived OGLE members in archives/v0.18.0/
    gaia_al_map: dict[str, tuple[pathlib.Path, str]] = {}
    gaia_g_map: dict[str, tuple[pathlib.Path, str]] = {}
    for i in range(1, 6):
        zp = ROOT / f'archives/v0.18.0/Phase18_Gaia_DR4_Raw_And_Derived_part0{i}.zip'
        with zipfile.ZipFile(zp) as zf:
            for n in zf.namelist():
                if n.startswith('01_data/phase18/raw_gaia/'):
                    parts = n.split('/')
                    if len(parts) == 5:
                        sid = parts[3]
                        if parts[4] == 'epoch_astrometry.csv':
                            gaia_al_map[sid] = (zp, n)
                        elif parts[4] == 'epoch_photometry.csv':
                            gaia_g_map[sid] = (zp, n)
    ogle_map: dict[str, tuple[pathlib.Path, str]] = {}
    for i in range(1, 6):
        zp = ROOT / f'archives/v0.18.0/Phase18_OGLE_Raw_Derived_And_Receipts_part0{i}.zip'
        with zipfile.ZipFile(zp) as zf:
            for n in zf.namelist():
                if n.startswith('01_data/phase18/derived_ogle/') and n.endswith('.csv'):
                    sid = pathlib.Path(n).stem
                    ogle_map[sid] = (zp, n)

    avail = set(gaia_al_map) & set(gaia_g_map) & set(ogle_map)
    ews = ews[ews['source_id'].isin(avail)].copy()

    picks = []
    for label, lo, hi in BULGE_G_BINS:
        sub = ews[(ews['gaia_g_mag'] > lo) & (ews['gaia_g_mag'] <= hi)].copy()
        sub['_sel_hash'] = sub['source_id'].map(
            lambda s: hashlib.sha256(f'{NS_P39_O3}:{label}:{s}'.encode('ascii')).hexdigest()
        )
        sub = sub.sort_values(['_sel_hash', 'source_id']).head(n_per_gbin).copy()
        sub['g_stratum'] = label
        sub['fbl_used'] = np.clip(sub['fbl'].astype(float), 0.15, 1.0)
        # Gaia 0.1" PSF resolves part of ground OGLE 1.3" blend: conservative midpoint between fbl and 1.0
        sub['fg_used'] = np.clip(0.5 * (sub['fbl_used'] + 1.0), 0.25, 1.0)
        picks.append(sub)
    cohort = pd.concat(picks, ignore_index=True).drop(columns=['_sel_hash'])
    assert len(cohort) == 3 * n_per_gbin

    payloads: dict[str, dict[str, bytes]] = {}
    for sid in cohort['source_id']:
        zp_al, n_al = gaia_al_map[sid]
        zp_g, n_g = gaia_g_map[sid]
        zp_o, n_o = ogle_map[sid]
        with zipfile.ZipFile(zp_al) as z1:
            al_b = z1.read(n_al)
        with zipfile.ZipFile(zp_g) as z2:
            g_b = z2.read(n_g)
        with zipfile.ZipFile(zp_o) as z3:
            o_b = z3.read(n_o)
        payloads[sid] = {'al': al_b, 'g': g_b, 'ogle': o_b}
    return cohort, payloads


_W_CFG: dict | None = None
_W_BULGE_CACHE: dict[str, tuple[M19.JointData, dict, dict]] = {}
_W_PAYLOADS: dict[str, dict[str, bytes]] | None = None


def _init_bulge_worker(payloads: dict[str, dict[str, bytes]]) -> None:
    global _W_CFG, _W_PAYLOADS
    _W_CFG = json.loads(P35.P22_CFG.read_text())
    _W_PAYLOADS = payloads
    _W_BULGE_CACHE.clear()


def _get_bulge_star_bg(sid: str, ra: float, dec: float) -> tuple[M19.JointData, dict, dict]:
    if sid not in _W_BULGE_CACHE:
        raw = _W_PAYLOADS[sid]
        aa = pd.read_csv(io.BytesIO(raw['al']), dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(io.BytesIO(raw['g']), dtype={'source_id': str, 'transit_id': str})
        od = pd.read_csv(io.BytesIO(raw['ogle']))
        ga, gp, ccd, e_agis, n_agis, gstats = D30.load_gaia_real_v5(aa, pp, ra, dec)
        jd_raw = M19.build_joint_data(
            sid, f'P39_bulge_{sid}', od, gp, ga, ccd_df=ccd,
            meta={'e_agis_mas': e_agis, 'data_domain': 'PHASE39_BULGE_V5_TRANSFER'},
        )
        bg = B19._background_for_injection(jd_raw)
        ov_lo = float(max(od['t'].min(), ga['t'].min()))
        ov_hi = float(min(od['t'].max(), ga['t'].max()))
        info = {
            'n_gaia_al_v5': int(len(ga)),
            'n_ogle': int(len(od)),
            'n_tr_dropped_v5': int(gstats.get('n_tr_dropped_v5_flags_or_single', 0)),
            'e_agis_mas': float(e_agis),
            'ov_lo': ov_lo,
            'ov_hi': ov_hi,
        }
        _W_BULGE_CACHE[sid] = (jd_raw, bg, info)
    return _W_BULGE_CACHE[sid]


def _run_bulge_star_trials(star_rec: dict) -> list[dict]:
    """Run all 8 paired bulge trials (4 Ellis + 4 matched point) on one star, reusing bg subtraction."""
    sid = str(star_rec['source_id'])
    ra = float(star_rec['ra'])
    dec = float(star_rec['dec'])
    l_deg = float(star_rec['glon'])
    b_deg = float(star_rec['glat'])
    pmra = float(star_rec['gaia_pmra']) if pd.notna(star_rec['gaia_pmra']) else math.nan
    pmdec = float(star_rec['gaia_pmdec']) if pd.notna(star_rec['gaia_pmdec']) else math.nan
    f_i = float(star_rec['fbl_used'])
    f_g = float(star_rec['fg_used'])

    jd_raw, bg, sinfo = _get_bulge_star_bg(sid, ra, dec)
    t_lo = sinfo['ov_lo'] + 30.0
    t_hi = sinfo['ov_hi'] - 30.0
    if t_hi <= t_lo:
        t_lo, t_hi = sinfo['ov_lo'], sinfo['ov_hi']

    results = []
    for spec in BULGE_ARMS:
        arm = spec['arm']
        rng = _rng(f'{arm}:{sid}')
        t0 = float(rng.uniform(t_lo, t_hi))
        u0 = float(rng.uniform(spec['u0_lo'], spec['u0_hi']))
        sign = float(rng.choice([-1.0, 1.0]))
        phi = float(rng.uniform(0.0, 2.0 * math.pi))
        kin = O2.sample_rate_weighted_kinematics(
            rng, 'halo_isothermal', spec['throat_km'],
            7.5, l_deg, b_deg, ra, dec, pmra, pmdec,
        )
        for truth in ('ellis', 'point'):
            ts = time.monotonic()
            try:
                draw = {
                    'truth': truth,
                    'true_t0': t0,
                    'true_tE': kin['t_e_days'],
                    'true_u0': sign * u0,
                    'true_phi': phi,
                    'true_piE': kin['pi_e'],
                    'true_thetaE': kin['theta_e_mas'],
                    'true_frac_I': f_i,
                    'true_frac_K': f_i,
                    'true_frac_G': f_g,
                }
                syn = B19._synthesize_trial(jd_raw, bg, draw)
                jd_inj = B19._apply_synthetic_to_jd(jd_raw, syn)
                res = D30.screen_joint_v5(jd_inj, delta_chi2_min=25.0, cfg=_W_CFG)
                results.append({
                    'trial_id': f'{arm}_{sid}_{truth}',
                    'pair_id': f'{arm}_{sid}',
                    'arm': arm,
                    'truth': truth,
                    'throat_radius_km': float(spec['throat_km']),
                    'g_stratum': str(star_rec['g_stratum']),
                    'source_id': sid,
                    'event': str(star_rec['event']),
                    'gaia_g_mag': float(star_rec['gaia_g_mag']),
                    'gaia_med_al_err': float(star_rec['gaia_med_al_err']),
                    'fbl_used': f_i,
                    'fg_used': f_g,
                    'n_gaia_al_v5': sinfo['n_gaia_al_v5'],
                    'n_ogle': sinfo['n_ogle'],
                    'n_tr_dropped_v5': sinfo['n_tr_dropped_v5'],
                    'e_agis_mas': sinfo['e_agis_mas'],
                    'joint_overlap_d': round(sinfo['ov_hi'] - sinfo['ov_lo'], 1),
                    'd_s_kpc': 7.5,
                    'd_l_kpc': kin['d_l_kpc'],
                    'v_perp_km_s': kin['v_perp_km_s'],
                    'true_t0': t0,
                    'true_tE': kin['t_e_days'],
                    'true_u0': u0,
                    'true_sign': sign,
                    'true_phi': phi,
                    'true_piE': kin['pi_e'],
                    'true_thetaE': kin['theta_e_mas'],
                    'status': 'evaluated',
                    'candidate': bool(res.get('candidate', False)),
                    'reject_stage': str(res.get('reject_stage', '')),
                    'dchi2_joint_point': float(res.get('dchi2_joint_point', math.nan)),
                    'dchi2_phot_null': float(res.get('dchi2_phot_null', math.nan)),
                    'dchi2_al_null': float(res.get('dchi2_AL_null', math.nan)),
                    'ellis_t0': float(res.get('ellis_t0', math.nan)),
                    'seconds': round(time.monotonic() - ts, 3),
                    'error': '',
                })
            except Exception as exc:
                results.append({
                    'trial_id': f'{arm}_{sid}_{truth}',
                    'pair_id': f'{arm}_{sid}',
                    'arm': arm,
                    'truth': truth,
                    'throat_radius_km': float(spec['throat_km']),
                    'g_stratum': str(star_rec['g_stratum']),
                    'source_id': sid,
                    'event': str(star_rec['event']),
                    'gaia_g_mag': float(star_rec['gaia_g_mag']),
                    'gaia_med_al_err': float(star_rec['gaia_med_al_err']),
                    'fbl_used': f_i,
                    'fg_used': f_g,
                    'n_gaia_al_v5': sinfo['n_gaia_al_v5'],
                    'n_ogle': sinfo['n_ogle'],
                    'n_tr_dropped_v5': sinfo['n_tr_dropped_v5'],
                    'e_agis_mas': sinfo['e_agis_mas'],
                    'joint_overlap_d': round(sinfo['ov_hi'] - sinfo['ov_lo'], 1),
                    'd_s_kpc': 7.5,
                    'd_l_kpc': kin['d_l_kpc'],
                    'v_perp_km_s': kin['v_perp_km_s'],
                    'true_t0': t0,
                    'true_tE': kin['t_e_days'],
                    'true_u0': u0,
                    'true_sign': sign,
                    'true_phi': phi,
                    'true_piE': kin['pi_e'],
                    'true_thetaE': kin['theta_e_mas'],
                    'status': 'error',
                    'candidate': False,
                    'reject_stage': 'error',
                    'dchi2_joint_point': math.nan,
                    'dchi2_phot_null': math.nan,
                    'dchi2_al_null': math.nan,
                    'ellis_t0': math.nan,
                    'seconds': round(time.monotonic() - ts, 3),
                    'error': f'{type(exc).__name__}: {exc}',
                })
    return results


def summarize_part3c(df: pd.DataFrame) -> dict:
    el = df[df['truth'] == 'ellis']
    pt = df[df['truth'] == 'point']
    by_arm = {}
    for spec in BULGE_ARMS:
        arm = spec['arm']
        s_el = el[el['arm'] == arm]
        s_pt = pt[pt['arm'] == arm]
        k = int(s_el['candidate'].sum())
        n = len(s_el)
        lo, hi = clopper_pearson_95(k, n)
        by_arm[arm] = {
            'throat_radius_km': float(spec['throat_km']),
            'u0_range': [spec['u0_lo'], spec['u0_hi']],
            'ellis_n': n,
            'ellis_recovered': k,
            'ellis_rate': round(k / n, 4) if n else 0.0,
            'ellis_ci95': [round(lo, 4), round(hi, 4)],
            'point_n': int(len(s_pt)),
            'point_false_alarms': int(s_pt['candidate'].sum()),
            'med_thetaE_mas': round(float(s_el['true_thetaE'].median()), 2),
            'med_tE_days': round(float(s_el['true_tE'].median()), 1),
            'reject_stages': s_el['reject_stage'].value_counts().to_dict(),
        }

    by_g = {}
    for label, _, _ in BULGE_G_BINS:
        s_el = el[el['g_stratum'] == label]
        s_1m = s_el[s_el['throat_radius_km'] == 1.0e6]
        s_100k = s_el[s_el['throat_radius_km'] == 1.0e5]
        by_g[label] = {
            'n_stars': int(s_el['source_id'].nunique()),
            'all_ellis_n': int(len(s_el)),
            'all_ellis_recovered': int(s_el['candidate'].sum()),
            'all_ellis_rate': round(float(s_el['candidate'].mean()), 4),
            'a1M_n': int(len(s_1m)),
            'a1M_recovered': int(s_1m['candidate'].sum()),
            'a1M_rate': round(float(s_1m['candidate'].mean()), 4),
            'a100k_n': int(len(s_100k)),
            'a100k_recovered': int(s_100k['candidate'].sum()),
            'a100k_rate': round(float(s_100k['candidate'].mean()), 4),
            'med_al_err_mas': round(float(s_el['gaia_med_al_err'].median()), 4),
            'med_fbl': round(float(s_el['fbl_used'].median()), 3),
            'med_n_gaia_al_v5': round(float(s_el['n_gaia_al_v5'].median()), 1),
            'med_n_tr_dropped_v5': round(float(s_el['n_tr_dropped_v5'].median()), 1),
        }

    return {
        'n_stars': int(df['source_id'].nunique()),
        'n_trials_total': int(len(df)),
        'n_errors': int((df['status'] != 'evaluated').sum()),
        'ellis_total': int(len(el)),
        'ellis_recovered_total': int(el['candidate'].sum()),
        'point_total': int(len(pt)),
        'point_false_alarms': int(pt['candidate'].sum()),
        'by_arm': by_arm,
        'by_g_stratum': by_g,
    }


def main(workers: int = 4) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.monotonic()

    print('[P39-O3] Part 3A: Auditing all 2,385 archived Phase 18/19 low-latitude stars...', flush=True)
    funnel_df, audit_3a = run_part3a_archival_funnel()
    funnel_df.to_csv(OUT_DIR / 'objective3a_bulge_survival_funnel.csv', index=False)

    print('[P39-O3] Part 3B: Re-auditing 448 Phase 22 bulge Ellis trials + 891 controls...', flush=True)
    strat_df, summary_3b = run_part3b_phase22_reaudit()
    strat_df.to_csv(OUT_DIR / 'objective3b_phase22_bulge_stratified.csv', index=False)

    print('[P39-O3] Part 3C: Selecting 18 archived Phase 18 bulge stars & running 144 frozen Detector v5 jobs...', flush=True)
    cohort, payloads = select_part3c_bulge_cohort(n_per_gbin=6)
    cohort.to_csv(OUT_DIR / 'objective3c_bulge_v5_cohort.csv', index=False)

    all_records = []
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_bulge_worker, initargs=(payloads,)) as ex:
        futs = [ex.submit(_run_bulge_star_trials, rec) for rec in cohort.to_dict('records')]
        for i, fut in enumerate(as_completed(futs), 1):
            all_records.extend(fut.result())
            if i % 6 == 0 or i == len(futs):
                el_d = [x for x in all_records if x['truth'] == 'ellis']
                pt_d = [x for x in all_records if x['truth'] == 'point']
                print(f'  [stars {i:2d}/{len(futs)}] elapsed={time.monotonic()-t_start:.1f}s | '
                      f'Ellis={sum(x["candidate"] for x in el_d)}/{len(el_d)} | '
                      f'Point FP={sum(x["candidate"] for x in pt_d)}/{len(pt_d)}', flush=True)

    df_3c = pd.DataFrame(all_records).sort_values(['g_stratum', 'arm', 'source_id', 'truth']).reset_index(drop=True)
    df_3c.to_csv(OUT_DIR / 'objective3c_bulge_v5_trials.csv', index=False)
    summary_3c = summarize_part3c(df_3c)

    full_summary = {
        'objective': 'Phase 39 Objective 3 — Archival Gaia DR4 + OGLE-IV/KMTNet Bulge Feasibility Audit & Detector v5 Transfer',
        'part3a_archival_funnel': audit_3a,
        'part3b_phase22_reaudit': summary_3b,
        'part3c_bulge_v5_transfer': summary_3c,
        'runtime_seconds': round(time.monotonic() - t_start, 2),
    }
    (OUT_DIR / 'objective3_summary.json').write_text(json.dumps(full_summary, indent=2) + '\n')

    print('\n[P39-O3] Part 3C Frozen Detector v5 Bulge Transfer Summary:')
    for arm, info in summary_3c['by_arm'].items():
        print(f"  {arm:18s}: Ellis {info['ellis_recovered']:2d}/{info['ellis_n']:2d} ({100*info['ellis_rate']:5.1f}%) | "
              f"Point FP={info['point_false_alarms']}/{info['point_n']}")
    for gs, info in summary_3c['by_g_stratum'].items():
        print(f"  {gs:18s}: a1M={info['a1M_recovered']}/{info['a1M_n']} ({100*info['a1M_rate']:5.1f}%), "
              f"a100k={info['a100k_recovered']}/{info['a100k_n']} ({100*info['a100k_rate']:5.1f}%), "
              f"AL_err={info['med_al_err_mas']:.3f} mas, fbl={info['med_fbl']:.2f}")
    print(f"[P39-O3] Errors: {summary_3c['n_errors']}, Point FP: {summary_3c['point_false_alarms']}/{summary_3c['point_total']}, "
          f"elapsed={full_summary['runtime_seconds']:.1f}s", flush=True)


if __name__ == '__main__':
    main()
