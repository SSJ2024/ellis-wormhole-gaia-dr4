"""Phase 39 Objective 2: Missing u0 in [0.35, 1.15] & realistic kinematics on held-out Phase 32 stars.

Uses 100% locally archived Phase 32 Gaia DR4 + ZTF DR light curves (`archives/v0.32.0/`),
locked Gaia DR4 EDSD distances (`03_validation/phase38/data/searched_stars_3234.csv`),
exact raw CSV injection (`phase35_prepare`), and frozen Detector v5 (`phase30_detector`).

Two arms on 16 held-out Phase 32 stars (8 G060p14 + 8 G040p14), every Ellis trial paired
1-to-1 with an identical-geometry ordinary point-lens control:
  - Arm 2A (Missing u0 gap at Phase 36 benchmark D_S=2, D_L=1 kpc, v=50 km/s):
      a100k_u0_035_075, a100k_u0_075_115, a1M_u0_035_075, a1M_u0_075_115
  - Arm 2B (Realistic Galactic population draws: real star D_S, rate-weighted D_L & Rice v_perp, u0 in [0.10, 1.85]):
      pop_halo_a1M, pop_halo_a100k, pop_disk_a100k
"""

from __future__ import annotations

import hashlib
import io
import json
import math
import os
import pathlib
import sys
import tempfile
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

import phase19_models as M19
import phase30_detector as D30
import phase32_real_search as R32
import phase35_prepare as P35
import phase36_physics as P36
import phase38_population as P38
import phase38_exposure as E38

NS_P39_O2 = 'ellis-p39-u0-kinematics-v1'
OUT_DIR = ROOT / '03_validation/phase39/results'
P32_GAIA_ZIP = ROOT / 'archives/v0.32.0/Phase32_Raw_StageB_Gaia_Receipts.zip'
P32_ZTF_ZIP = ROOT / 'archives/v0.32.0/Phase32_Raw_StageB_ZTF_Receipts.zip'
P32_FULL_SCORES = ROOT / '03_validation/phase32/results/real_search/real_full_band_scores.csv'
P32_COHORT_LOCK = ROOT / '03_validation/phase32/results/cohort_lock.csv'
P38_STARS_CSV = ROOT / '03_validation/phase38/data/searched_stars_3234.csv'

ARM_SPECS = (
    # Arm 2A: missing u0 interior gap at Phase 36 benchmark geometry
    {'arm': 'a100k_u0_035_075', 'group': 'arm2a_u0_gap', 'throat_km': 1.0e5, 'u0_lo': 0.35, 'u0_hi': 0.75, 'pop_model': None},
    {'arm': 'a100k_u0_075_115', 'group': 'arm2a_u0_gap', 'throat_km': 1.0e5, 'u0_lo': 0.75, 'u0_hi': 1.15, 'pop_model': None},
    {'arm': 'a1M_u0_035_075',   'group': 'arm2a_u0_gap', 'throat_km': 1.0e6, 'u0_lo': 0.35, 'u0_hi': 0.75, 'pop_model': None},
    {'arm': 'a1M_u0_075_115',   'group': 'arm2a_u0_gap', 'throat_km': 1.0e6, 'u0_lo': 0.75, 'u0_hi': 1.15, 'pop_model': None},
    # Arm 2B: realistic Galactic population draws (real D_S, rate-weighted D_L & Rice v_perp, u0 in [0.10, 1.85])
    {'arm': 'pop_halo_a1M',     'group': 'arm2b_realistic_pop', 'throat_km': 1.0e6, 'u0_lo': 0.10, 'u0_hi': 1.85, 'pop_model': 'halo_isothermal'},
    {'arm': 'pop_halo_a100k',   'group': 'arm2b_realistic_pop', 'throat_km': 1.0e5, 'u0_lo': 0.10, 'u0_hi': 1.85, 'pop_model': 'halo_isothermal'},
    {'arm': 'pop_disk_a100k',   'group': 'arm2b_realistic_pop', 'throat_km': 1.0e5, 'u0_lo': 0.10, 'u0_hi': 1.85, 'pop_model': 'galactic_disk'},
)


def clopper_pearson_95(k: int, n: int) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 1.0)
    lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
    return lo, hi


def _rng(tag: str) -> np.random.Generator:
    digest = hashlib.sha256(f'{NS_P39_O2}:{tag}'.encode('ascii')).digest()[:8]
    return np.random.default_rng(int.from_bytes(digest, 'big'))


def select_heldout_p32_cohort(n_per_field: int = 8) -> pd.DataFrame:
    """Deterministically select 16 held-out Phase 32 stars (8 G060p14 + 8 G040p14)."""
    full = pd.read_csv(P32_FULL_SCORES, dtype={'gaia_source_id': str, 'ztf_oid': str})
    coh = pd.read_csv(P32_COHORT_LOCK, dtype={'gaia_source_id': str})
    p38 = pd.read_csv(P38_STARS_CSV, dtype={'gaia_source_id': str})

    # Pick richest ZTF band per star (tie-break zr > zg > zi, then ztf_oid)
    band_rank = {'zr': 0, 'zg': 1, 'zi': 2}
    full = full[full['field'].isin(['G060p14', 'G040p14'])].copy()
    full['_band_rank'] = full['band'].map(lambda b: band_rank.get(str(b), 9))
    full = full.sort_values(['gaia_source_id', 'n_ground_used', '_band_rank', 'ztf_oid'],
                            ascending=[True, False, True, True])
    best = full.drop_duplicates('gaia_source_id', keep='first').copy()

    # Merge coordinates and locked Gaia DR4 distances
    merged = best.merge(
        coh[['gaia_source_id', 'gaia_ra', 'gaia_dec']],
        on='gaia_source_id', how='inner',
    ).merge(
        p38[['gaia_source_id', 'gaia_l', 'gaia_b', 'gaia_pmra', 'gaia_pmdec',
             'd_edsd_median_kpc', 'd_gspphot_kpc', 'n_t0_120']],
        on='gaia_source_id', how='inner',
    )

    picks = []
    for field in ('G060p14', 'G040p14'):
        sub = merged[merged['field'] == field].copy()
        sub['_sel_hash'] = sub['gaia_source_id'].map(
            lambda sid: hashlib.sha256(f'{NS_P39_O2}:{field}:{sid}'.encode('ascii')).hexdigest()
        )
        sub = sub.sort_values(['_sel_hash', 'gaia_source_id']).head(n_per_field).copy()
        sub['p39_rank'] = range(1, len(sub) + 1)
        picks.append(sub)
    out = pd.concat(picks, ignore_index=True).drop(columns=['_sel_hash', '_band_rank'])
    assert len(out) == 2 * n_per_field, f'Expected {2*n_per_field} stars, got {len(out)}'
    assert not out['gaia_source_id'].duplicated().any()
    return out


def sample_rate_weighted_kinematics(
    rng: np.random.Generator,
    model_name: str,
    throat_km: float,
    d_s_kpc: float,
    l_deg: float,
    b_deg: float,
    ra_deg: float,
    dec_deg: float,
    pmra: float,
    pmdec: float,
) -> dict:
    """Sample (D_L, v_perp) from exact Phase 38 differential microlensing rate d^2 Gamma / (dD_L dv_perp)."""
    model = P38.POPULATION_MODELS[model_name]
    n_dl = 64
    n_v = 64
    dl_grid = np.linspace(0.02 * d_s_kpc, 0.98 * d_s_kpc, n_dl)
    f_sp = P38.spatial_density_ratio(model, dl_grid, l_deg, b_deg)
    re_grid = P38.ellis_einstein_radius_km(throat_km, dl_grid, d_s_kpc)
    v_drift = P38.mean_transverse_drift_km_s(
        model, dl_grid, d_s_kpc, l_deg, b_deg,
        ra_deg=ra_deg, dec_deg=dec_deg, pmra_masyr=pmra, pmdec_masyr=pmdec,
    )
    sigma = model.sigma_1d_km_s
    v_max = float(np.max(v_drift) + 6.0 * sigma)
    v_grid = np.linspace(max(5.0, 0.01 * sigma), v_max, n_v)

    # Exact 2D rate weight w(D_L, v) proportional to f(D_L) * R_E(D_L) * v * p_Rice(v | v_drift, sigma)
    from scipy.special import i0e
    vd = v_drift[:, None]
    vg = v_grid[None, :]
    z = (vg * vd) / (sigma * sigma)
    p_v = (vg / (sigma * sigma)) * np.exp(-((vg - vd) ** 2) / (2.0 * sigma * sigma)) * i0e(z)
    w_2d = (f_sp * re_grid)[:, None] * vg * p_v
    w_flat = w_2d.ravel()
    w_flat = np.maximum(w_flat, 0.0)
    w_flat /= w_flat.sum()

    idx = int(rng.choice(w_flat.size, p=w_flat))
    i_dl, i_v = divmod(idx, n_v)
    # Add sub-bin uniform jitter within half-step for continuous draws
    ddl = dl_grid[1] - dl_grid[0]
    dv = v_grid[1] - v_grid[0]
    d_l = float(np.clip(dl_grid[i_dl] + rng.uniform(-0.5, 0.5) * ddl, 0.01 * d_s_kpc, 0.99 * d_s_kpc))
    v_perp = float(max(5.0, v_grid[i_v] + rng.uniform(-0.5, 0.5) * dv))

    re_km, th_mas, te_d, pi_e = P38.ellis_lensing_observables(throat_km, d_l, d_s_kpc, v_perp)
    return {
        'd_s_kpc': float(d_s_kpc),
        'd_l_kpc': d_l,
        'v_perp_km_s': v_perp,
        'theta_e_mas': float(th_mas),
        't_e_days': float(te_d),
        'pi_e': float(pi_e),
    }


def _resolve_zip_member(names: list[str], prefix: str) -> str:
    """Prefer _r1 retry receipt if present (matching phase32_common.resolve_receipt_path)."""
    cands = [n for n in names if prefix in n and n.endswith('.response')]
    if not cands:
        raise FileNotFoundError(f'Missing receipt for {prefix}')
    r1 = [n for n in cands if '_r1.response' in n]
    return sorted(r1)[0] if r1 else sorted(cands)[0]


def _extract_raw_receipts(cohort: pd.DataFrame) -> dict[str, dict[str, bytes]]:
    receipts: dict[str, dict[str, bytes]] = {}
    with zipfile.ZipFile(P32_GAIA_ZIP) as zg, zipfile.ZipFile(P32_ZTF_ZIP) as zz:
        g_names = zg.namelist()
        z_names = zz.namelist()
        for r in cohort.itertuples(index=False):
            sid = str(r.gaia_source_id)
            field = str(r.field)
            al_m = _resolve_zip_member(g_names, f'{field}_{sid}_gaia_al')
            gg_m = _resolve_zip_member(g_names, f'{field}_{sid}_gaia_g')
            zt_m = _resolve_zip_member(z_names, f'{field}_{sid}_ztf')
            receipts[sid] = {
                'al': zg.read(al_m),
                'g': zg.read(gg_m),
                'ztf': zz.read(zt_m),
            }
    return receipts


def build_trial_table(cohort: pd.DataFrame) -> pd.DataFrame:
    """Generate deterministic paired (ellis + matched ordinary point) trials across all 7 arms."""
    rows = []
    for spec in ARM_SPECS:
        arm = spec['arm']
        for r in cohort.itertuples(index=False):
            sid = str(r.gaia_source_id)
            field = str(r.field)
            rng = _rng(f'{arm}:{field}:{sid}')
            t0 = float(rng.uniform(3100.0, 3450.0))
            u0 = float(rng.uniform(spec['u0_lo'], spec['u0_hi']))
            sign = float(rng.choice([-1.0, 1.0]))
            phi = float(rng.uniform(0.0, 2.0 * math.pi))
            if spec['pop_model'] is None:
                geom = P36.physical_geometry(spec['throat_km'])
                d_s = 2.0
                d_l = 1.0
                v_p = 50.0
                th = float(geom['theta_e_mas'])
                te = float(geom['t_e_days'])
                pie = float(geom['pi_e'])
            else:
                kin = sample_rate_weighted_kinematics(
                    rng, spec['pop_model'], spec['throat_km'],
                    float(r.d_edsd_median_kpc), float(r.gaia_l), float(r.gaia_b),
                    float(r.gaia_ra), float(r.gaia_dec), float(r.gaia_pmra), float(r.gaia_pmdec),
                )
                d_s, d_l, v_p = kin['d_s_kpc'], kin['d_l_kpc'], kin['v_perp_km_s']
                th, te, pie = kin['theta_e_mas'], kin['t_e_days'], kin['pi_e']

            # Evaluate Phase 38 baseline model prediction for this exact trial
            p38_pred = float(E38._eval_ztf_efficiency(th, te, u0, E38.ZTF_EFF_PARAMS))
            pair_id = f'{arm}_{field}_{sid}'
            for truth in ('ellis', 'point'):
                rows.append({
                    'trial_id': f'{pair_id}_{truth}',
                    'pair_id': pair_id,
                    'arm': arm,
                    'group': spec['group'],
                    'truth': truth,
                    'pop_model': spec['pop_model'] or 'p36_benchmark',
                    'throat_radius_km': float(spec['throat_km']),
                    'field': field,
                    'gaia_source_id': sid,
                    'ztf_oid': str(r.ztf_oid),
                    'band': str(r.band),
                    'gaia_ra': float(r.gaia_ra),
                    'gaia_dec': float(r.gaia_dec),
                    'gaia_g_mag': float(r.gaia_g_mag),
                    'f_frac_16as': float(r.f_frac_16as),
                    'd_s_kpc': d_s,
                    'd_l_kpc': d_l,
                    'v_perp_km_s': v_p,
                    'true_t0': t0,
                    'true_tE': te,
                    'true_u0': u0,
                    'true_sign': sign,
                    'true_phi': phi,
                    'true_piE': pie,
                    'true_thetaE': th,
                    'p38_model_eff_pred': p38_pred if truth == 'ellis' else 0.0,
                })
    return pd.DataFrame(rows)


_W_CFG: dict | None = None
_W_RECEIPTS: dict[str, dict[str, bytes]] | None = None


def _init_worker(receipts: dict[str, dict[str, bytes]]) -> None:
    global _W_CFG, _W_RECEIPTS
    _W_CFG = json.loads(P35.P22_CFG.read_text())
    _W_RECEIPTS = receipts


def _run_one_trial(rec: dict) -> dict:
    ts = time.monotonic()
    sid = str(rec['gaia_source_id'])
    field = str(rec['field'])
    oid = str(rec['ztf_oid'])
    band = str(rec['band'])
    ra = float(rec['gaia_ra'])
    dec = float(rec['gaia_dec'])
    mk = str(rec['truth'])
    par = np.array([
        float(rec['true_t0']),
        math.log(float(rec['true_tE'])),
        math.log(float(rec['true_u0'])),
        float(rec['true_phi']),
        float(rec['true_piE']),
    ], dtype=float)
    try:
        raw = _W_RECEIPTS[sid]
        al_inj, al_stat = P35.inject_gaia_al_csv(
            raw['al'], ra, dec, par, sign=float(rec['true_sign']),
            thetaE=float(rec['true_thetaE']), model_key=mk,
        )
        g_inj, _ = P35.inject_gaia_g_csv(
            raw['g'], ra, dec, par, sign=float(rec['true_sign']), model_key=mk,
        )
        ztf_inj, _ = P35.inject_ztf_csv(
            raw['ztf'], ra, dec, [(oid, band)], par, sign=float(rec['true_sign']),
            fs_ground=1.0, model_key=mk,
        )
        with tempfile.TemporaryDirectory() as td:
            tdp = pathlib.Path(td)
            (tdp / f'{field}_{sid}_ztf.response').write_bytes(ztf_inj)
            od, _ = R32.load_ztf_real_band(tdp, field, sid, oid, band, ra, dec)
        aa = pd.read_csv(io.BytesIO(al_inj), dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(io.BytesIO(g_inj), dtype={'source_id': str, 'transit_id': str})
        ga, gp, ccd, e_agis, n_agis, gstats = D30.load_gaia_real_v5(aa, pp, ra, dec)
        jd = M19.build_joint_data(
            sid, f'P39_{rec["trial_id"]}', od, gp, ga,
            floor_f_gaia=R32.FLOOR_F_G, floor_a_gaia=R32.FLOOR_A_G,
            meta={
                'field': field,
                'band': band,
                'f_frac_16as': float(rec['f_frac_16as']),
                'ztf_oid': oid,
                'e_agis_mas': e_agis,
                'data_domain': 'PHASE39_OBJECTIVE2_U0_KINEMATICS',
            },
        )
        jd.streams[0].survey = 'ZTF_DR'
        jd.streams[0].band = band
        jd.ccd_df = ccd
        res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=_W_CFG)
        out = dict(rec)
        out.update({
            'status': 'evaluated',
            'candidate': bool(res.get('candidate', False)),
            'reject_stage': str(res.get('reject_stage', '')),
            'dchi2_joint_point': float(res.get('dchi2_joint_point', math.nan)),
            'dchi2_phot_null': float(res.get('dchi2_phot_null', math.nan)),
            'dchi2_al_null': float(res.get('dchi2_AL_null', math.nan)),
            'ellis_t0': float(res.get('ellis_t0', math.nan)),
            'ellis_tE': float(res.get('ellis_tE', math.nan)),
            'ellis_u0': float(res.get('ellis_u0', math.nan)),
            'ellis_thetaE': float(res.get('ellis_thetaE', math.nan)),
            'max_abs_al_shift_mas': float(al_stat.get('max_abs_shift_mas', math.nan)),
            'n_ground': int(len(od)),
            'n_gaia_al': int(len(ga)),
            'n_tr_dropped_v5': int(gstats.get('n_tr_dropped_v5_flags_or_single', 0)),
            'seconds': round(time.monotonic() - ts, 3),
            'error': '',
        })
        return out
    except Exception as exc:
        out = dict(rec)
        out.update({
            'status': 'error',
            'candidate': False,
            'reject_stage': 'error',
            'dchi2_joint_point': math.nan,
            'dchi2_phot_null': math.nan,
            'dchi2_al_null': math.nan,
            'ellis_t0': math.nan,
            'ellis_tE': math.nan,
            'ellis_u0': math.nan,
            'ellis_thetaE': math.nan,
            'max_abs_al_shift_mas': math.nan,
            'n_ground': 0,
            'n_gaia_al': 0,
            'n_tr_dropped_v5': 0,
            'seconds': round(time.monotonic() - ts, 3),
            'error': f'{type(exc).__name__}: {exc}',
        })
        return out


def summarize_results(trials: pd.DataFrame) -> dict:
    summary = {
        'objective': 'Phase 39 Objective 2 — Missing u0 in [0.35, 1.15] & realistic kinematics',
        'n_stars': int(trials['gaia_source_id'].nunique()),
        'n_trials_total': int(len(trials)),
        'n_errors': int((trials['status'] != 'evaluated').sum()),
        'ordinary_point_total': int((trials['truth'] == 'point').sum()),
        'ordinary_point_false_alarms': int(((trials['truth'] == 'point') & trials['candidate']).sum()),
        'arms': {},
    }
    for spec in ARM_SPECS:
        arm = spec['arm']
        el = trials[(trials['arm'] == arm) & (trials['truth'] == 'ellis')]
        pt = trials[(trials['arm'] == arm) & (trials['truth'] == 'point')]
        n_el = len(el)
        k_el = int(el['candidate'].sum())
        lo, hi = clopper_pearson_95(k_el, n_el)
        # Also check t0 recovery within 0.5*true_tE among passing candidates
        t0_ok = int((el['candidate'] & ((el['ellis_t0'] - el['true_t0']).abs() <= 0.5 * el['true_tE'])).sum())
        summary['arms'][arm] = {
            'group': spec['group'],
            'pop_model': spec['pop_model'] or 'p36_benchmark',
            'throat_radius_km': float(spec['throat_km']),
            'u0_range': [spec['u0_lo'], spec['u0_hi']],
            'ellis_n': n_el,
            'ellis_recovered': k_el,
            'ellis_rate': round(k_el / n_el, 4) if n_el else 0.0,
            'ellis_ci95': [round(lo, 4), round(hi, 4)],
            'ellis_recovered_t0_within_half_tE': t0_ok,
            'p38_model_mean_pred_rate': round(float(el['p38_model_eff_pred'].mean()), 4),
            'point_n': int(len(pt)),
            'point_false_alarms': int(pt['candidate'].sum()),
            'median_thetaE_mas': round(float(el['true_thetaE'].median()), 3),
            'median_tE_days': round(float(el['true_tE'].median()), 2),
            'median_v_perp_km_s': round(float(el['v_perp_km_s'].median()), 1),
            'ellis_reject_stages': el['reject_stage'].value_counts().to_dict(),
        }
    return summary


def main(workers: int = 4) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.monotonic()
    cohort = select_heldout_p32_cohort(n_per_field=8)
    cohort.to_csv(OUT_DIR / 'objective2_cohort.csv', index=False)
    print(f'[P39-O2] Selected {len(cohort)} held-out Phase 32 stars '
          f'(D_S median={cohort["d_edsd_median_kpc"].median():.2f} kpc, '
          f'range={cohort["d_edsd_median_kpc"].min():.2f}-{cohort["d_edsd_median_kpc"].max():.2f} kpc)', flush=True)

    receipts = _extract_raw_receipts(cohort)
    plan = build_trial_table(cohort)
    print(f'[P39-O2] Running {len(plan)} frozen Detector v5 jobs ({len(plan)//2} Ellis + {len(plan)//2} point) on {workers} workers...', flush=True)

    records = []
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(receipts,)) as ex:
        futs = [ex.submit(_run_one_trial, row) for row in plan.to_dict('records')]
        for i, fut in enumerate(as_completed(futs), 1):
            records.append(fut.result())
            if i % 28 == 0 or i == len(futs):
                el_done = [x for x in records if x['truth'] == 'ellis']
                pt_done = [x for x in records if x['truth'] == 'point']
                el_k = sum(x['candidate'] for x in el_done)
                pt_k = sum(x['candidate'] for x in pt_done)
                print(f'  [{i:3d}/{len(futs)}] elapsed={time.monotonic()-t_start:.1f}s | '
                      f'Ellis={el_k}/{len(el_done)} | Point FP={pt_k}/{len(pt_done)}', flush=True)

    df = pd.DataFrame(records).sort_values(['arm', 'field', 'gaia_source_id', 'truth']).reset_index(drop=True)
    df.to_csv(OUT_DIR / 'objective2_trials.csv', index=False)
    summary = summarize_results(df)
    summary['runtime_seconds'] = round(time.monotonic() - t_start, 2)
    (OUT_DIR / 'objective2_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

    print('\n[P39-O2] Summary:')
    for arm, info in summary['arms'].items():
        print(f"  {arm:18s}: Ellis {info['ellis_recovered']:2d}/{info['ellis_n']:2d} ({100*info['ellis_rate']:5.1f}%, "
              f"P38 pred={100*info['p38_model_mean_pred_rate']:5.1f}%) | Point FP={info['point_false_alarms']}/{info['point_n']}")
    print(f"[P39-O2] Total errors: {summary['n_errors']}, Point FP: {summary['ordinary_point_false_alarms']}/{summary['ordinary_point_total']}, "
          f"elapsed={summary['runtime_seconds']:.1f}s", flush=True)


if __name__ == '__main__':
    main()
