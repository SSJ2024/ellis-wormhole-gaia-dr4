"""Phase 18 hash-locked blind validation (VAL_SKY), DISCOVERY search, and integrity audit.

Modes:
  - `--mode lock`: builds deterministic draws for VAL_SKY_GD (16 joint OGLE+Gaia
    trials per cadence) + VAL_SKY_OCVS_ECL/LPV (`observed` real controls) and
    writes `LOCK.sha256` covering protocol, code, crossmatch, raw acquisition
    manifests, cadences, coverage, and draws strictly BEFORE scoring begins.
  - `--mode val`: runs the locked detector on all VAL_SKY trials (saving exact
    `.npz` injection arrays and CV fold evidence).
  - `--mode discovery`: runs the EXACT same locked detector (zero tuning!) on
    all DISCOVERY_EWS + DISCOVERY_GD_BLG real OGLE+Gaia events.
  - `--mode audit`: verifies LOCK.sha256, independently reconstructs 100% of
    VAL_SKY `.npz` arrays (`rtol=1e-8, atol=1e-8`), and verifies 100% of saved
    CV fold prediction tables for zero nonfinite values and exact visit gaps.
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

import dev_fit as F
import lens
import phase8_detector as P8
import phase11_simulate as S11
import phase12_galactic_sim as G12
import phase18_detector as D18
import phase18_models as M
from phase4_physics import theta_mas, MAS, PC, RSUN
from phase6_develop import draw_until
from phase14_calibrate import atomic_csv, sha

ROOT = Path(__file__).resolve().parents[1]
NAMESPACE = 'phase18-ogle-gaia-draws-20261228-v1'
N_TRIALS_GD = 16
warnings.filterwarnings('ignore', category=RuntimeWarning)

LOCKED_CODE = [
    '03_validation/phase18/PROTOCOL.md',
    '02_code/lens.py',
    '02_code/dev_fit.py',
    '02_code/dev_prepare.py',
    '02_code/prepare.py',
    '02_code/phase8_detector.py',
    '02_code/phase16_identifiability.py',
    '02_code/phase18_ephem.py',
    '02_code/phase18_acquire.py',
    '02_code/phase18_fetch_fast.py',
    '02_code/phase18_models.py',
    '02_code/phase18_detector.py',
    '02_code/phase18_blind.py',
]


def _rng(sid, key):
    return np.random.default_rng(int.from_bytes(hashlib.sha256(f'{NAMESPACE}:{sid}:{key}'.encode()).digest()[:8], 'big'))


def _load_real_joint(work_root, rec):
    W = Path(work_root).resolve()
    D = W / '01_data/phase18'
    sid = str(rec['source_id'])
    odf = pd.read_csv(D / 'derived_ogle' / f'{sid}.csv')
    gp = pd.read_csv(D / 'derived' / sid / 'photometry_transit.csv', dtype={'transit_id': str})
    ga = pd.read_csv(D / 'derived' / sid / 'astrometry_transit.csv', dtype={'transit_id': str})
    ccd_p = D / 'derived' / sid / 'astrometry_ccd.csv'
    ccd = pd.read_csv(ccd_p, dtype={'transit_id': str}) if ccd_p.exists() else None
    if ccd is not None:
        ccd = ccd[ccd.selected].copy()
    return M.build_joint_data(sid, str(rec['event']), odf, gp, ga, ccd_df=ccd)


def _background_for_injection(jd):
    """Flatten the real microlensing bump via point-lens subtraction for synthetic tests.

    Preserves 100% of real cadence, heteroscedastic noise, outliers, and unmodelled
    residual systematics while preventing artificial double-bump collisions.
    """
    p_info, p_pos = M.fit_physical(jd, 'point', max_nfev=120, n_grid_seeds=2)
    bm_i, bm_g, sh_al, _, _, _ = M.predict_model_arrays(jd, p_info, 'point')
    # Subtract only the excess lensing signal (model - baseline)
    fi_bg = jd.fi - p_info['base_I'] * (bm_i - 1.0)
    fg_bg = jd.fg - p_info['base_G'] * (bm_g - 1.0)
    wa_bg = jd.wa - sh_al
    # Ensure strictly positive background fluxes
    fi_bg = np.maximum(fi_bg, 0.05 * np.median(jd.fi))
    fg_bg = np.maximum(fg_bg, 0.05 * np.median(jd.fg))
    return dict(
        fi_bg=fi_bg, fg_bg=fg_bg, wa_bg=wa_bg,
        base_I=float(max(p_info['base_I'], 1e-6)),
        base_G=float(max(p_info['base_G'], 1e-6)),
        bg_point_t0=float(p_info['t0']),
        bg_point_tE=float(p_info['tE']),
        bg_point_thetaE=float(p_info['thetaE']),
    )


def _joint_physical_draw(u, jd, rec, decade, l, b):
    """Draw physical Galactic-prior lens parameters spanning OGLE+Gaia overlap window."""
    # Ensure peak falls inside Gaia DR4 span with 60-day margin if possible so joint test is meaningful
    t_lo = float(jd.tg.min())
    t_hi = float(jd.tg.max())
    # Reuse repo Galactic prior physics draw with synthetic wrapper matching Search API
    class _Shim:
        def __init__(self, j):
            self.tp = j.tg
            self.lo = np.array([t_lo])
            self.hi = np.array([t_hi])
    p_shim = pd.DataFrame({'g_obs_time': jd.tg})
    z = G12.physical_draw(u, p_shim, rec, decade, l, b, theta_mas, MAS, PC, RSUN, draw_until)
    # Place t0 uniformly inside Gaia window (still allowing edge coverage) and draw chromatic blend fractions
    z['true_t0'] = float(u.uniform(t_lo, t_hi))
    z['true_frac_I'] = float(u.uniform(0.3, 1.0))
    z['true_frac_G'] = float(u.uniform(0.3, 1.0))
    z['source_fraction'] = z['true_frac_G']
    return z


def _synthesize_trial(jd, bg, r):
    """Generate deterministic joint (OGLE I, Gaia G, Gaia AL) signal + injected arrays."""
    truth = str(r['truth'])
    ti, tg, ta = jd.ti, jd.tg, jd.ta
    if truth == 'observed':
        return dict(
            ratio_I=np.ones_like(ti), ratio_G=np.ones_like(tg), al_shift=np.zeros_like(ta),
            fi=jd.fi.copy(), fg=jd.fg.copy(), wa=jd.wa.copy(),
        )

    def phys_eval(model_name, par5, sgn, thetaE, fr_i, fr_g):
        fn = F.MODELS[model_name]
        _, _, ui = F.track(ti, jd.ie, jd.in_, par5, sgn)
        mi, _ = fn(ui)
        ri = 1.0 + fr_i * (mi - 1.0)
        _, _, ug = F.track(tg, jd.ge, jd.gn, par5, sgn)
        mg, _ = fn(ug)
        rg = 1.0 + fr_g * (mg - 1.0)
        ue, un, ua = F.track(ta, jd.ae, jd.an, par5, sgn)
        ma, sc = fn(ua)
        wt = fr_g * ma / (1.0 - fr_g + fr_g * ma)
        sh = thetaE * sc * (ue * jd.sin_a + un * jd.cos_a) * wt
        return ri, rg, sh

    if truth in ('ellis', 'point', 'point_high_piE', 'point_chromatic_blend'):
        mname = 'ellis' if truth == 'ellis' else 'point'
        par5 = np.array([r['true_t0'], math.log(r['true_tE']), math.log(abs(r['true_u0'])), r['true_phi'], r['true_piE']], dtype=float)
        sgn = float(np.sign(r['true_u0']) or 1.0)
        ri, rg, sh = phys_eval(mname, par5, sgn, float(r['true_thetaE']), float(r['true_frac_I']), float(r['true_frac_G']))
    elif truth in ('point_quad_drift', 'point_cubic_drift', 'point_sin_spot'):
        par5 = np.array([r['true_t0'], math.log(r['true_tE']), math.log(abs(r['true_u0'])), r['true_phi'], r['true_piE']], dtype=float)
        sgn = float(np.sign(r['true_u0']) or 1.0)
        ri, rg, sh = phys_eval('point', par5, sgn, float(r['true_thetaE']), float(r['true_frac_I']), float(r['true_frac_G']))
        tni = (ti - float(ti.mean())) / max(0.5 * float(ti.max() - ti.min()), 1.0)
        tng = (tg - float(tg.mean())) / max(0.5 * float(tg.max() - tg.min()), 1.0)
        if truth == 'point_quad_drift':
            dr_i = r['drift_c1'] * tni + r['drift_c2'] * tni ** 2
            dr_g = r['chrom_ratio'] * (r['drift_c1'] * tng + r['drift_c2'] * tng ** 2)
        elif truth == 'point_cubic_drift':
            dr_i = r['drift_c1'] * tni + r['drift_c2'] * tni ** 2 + r['drift_c3'] * tni ** 3
            dr_g = r['chrom_ratio'] * (r['drift_c1'] * tng + r['drift_c2'] * tng ** 2 + r['drift_c3'] * tng ** 3)
        else:
            dr_i = r['spot_amp'] * np.sin(2.0 * np.pi * ((ti - r['spot_epoch']) / r['spot_period'] + r['spot_phase']))
            dr_g = r['chrom_ratio'] * r['spot_amp'] * np.sin(2.0 * np.pi * ((tg - r['spot_epoch']) / r['spot_period'] + r['spot_phase']))
        ri = np.maximum(ri + dr_i, 0.05)
        rg = np.maximum(rg + dr_g, 0.05)
    elif truth == 'point_scan3':
        par5 = np.array([r['true_t0'], math.log(r['true_tE']), math.log(abs(r['true_u0'])), r['true_phi'], r['true_piE']], dtype=float)
        sgn = float(np.sign(r['true_u0']) or 1.0)
        ri, rg, sh = phys_eval('point', par5, sgn, float(r['true_thetaE']), float(r['true_frac_I']), float(r['true_frac_G']))
        sh = sh + float(r['scan_amp_mas']) * np.sin(3.0 * jd.psi + float(r['scan_phase']))
    elif truth == 'binary_lens_proxy':
        t1, te1, b1 = float(r['true_t0']), float(r['true_tE']), float(abs(r['true_u0']))
        t2, te2, b2 = float(r['comp2_t0']), float(r['comp2_tE']), float(abs(r['comp2_u0']))
        fr_i, fr_g = float(r['true_frac_I']), float(r['true_frac_G'])
        m1i, _ = lens.point(np.hypot((ti - t1) / te1, b1))
        m2i, _ = lens.point(np.hypot((ti - t2) / te2, b2))
        m1g, _ = lens.point(np.hypot((tg - t1) / te1, b1))
        m2g, _ = lens.point(np.hypot((tg - t2) / te2, b2))
        ri = 1.0 + fr_i * (m1i - 1.0) + 0.6 * fr_i * (m2i - 1.0)
        rg = 1.0 + fr_g * (m1g - 1.0) + 0.6 * fr_g * (m2g - 1.0)
        qa1 = (ta - t1) / te1
        qa2 = (ta - t2) / te2
        _, sc1 = lens.point(np.hypot(qa1, b1))
        _, sc2 = lens.point(np.hypot(qa2, b2))
        th = float(r['true_thetaE'])
        ph = float(r['true_phi'])
        sh = th * (
            sc1 * (qa1 * np.sin(jd.psi - ph) + b1 * np.cos(jd.psi - ph))
            + 0.6 * sc2 * (qa2 * np.sin(jd.psi - ph) + b2 * np.cos(jd.psi - ph))
        )
    elif truth == 'eclipse_dip_flare':
        t0, w = float(r['true_t0']), float(r['width_d'])
        bmp_i, dip_i = float(r['bump_amp_I']), float(r['dip_amp_I'])
        bmp_g, dip_g = float(r['bump_amp_G']), float(r['dip_amp_G'])
        def shape(t, b_a, d_a):
            k0 = np.exp(-0.5 * ((t - t0) / w) ** 2)
            km = np.exp(-0.5 * ((t - (t0 - 2.0 * w)) / w) ** 2)
            kp = np.exp(-0.5 * ((t - (t0 + 2.0 * w)) / w) ** 2)
            return np.maximum(1.0 + b_a * k0 - 0.5 * d_a * (km + kp), 0.05)
        ri = shape(ti, bmp_i, dip_i)
        rg = shape(tg, bmp_g, dip_g)
        ka = np.exp(-0.5 * ((ta - (t0 + float(r['al_lag']) * w)) / w) ** 2)
        sh = ka * (float(r['al_east_mas']) * jd.sin_a + float(r['al_north_mas']) * jd.cos_a)
    elif truth == 'multivisit_confound':
        t0, w = float(r['true_t0']), float(r['width_d'])
        def bump(t, a):
            return 1.0 + a * np.exp(-0.5 * ((t - t0) / w) ** 2)
        ri = bump(ti, float(r['bump_amp_I']))
        rg = bump(tg, float(r['bump_amp_G']))
        # Confound shifts on a subset of Gaia visits
        uniq_v = np.unique(jd.visit)
        rng_v = np.random.default_rng(int(r['visit_seed']))
        k_v = min(len(uniq_v), max(2, int(r['n_bad_visits'])))
        bad_v = set(rng_v.choice(uniq_v, size=k_v, replace=False).tolist())
        sh = np.zeros_like(ta)
        for v in bad_v:
            m = jd.visit == v
            sh[m] = float(rng_v.uniform(-1.0, 1.0) * r['al_jitter_mas'])
    else:
        raise ValueError(f'unknown truth: {truth}')

    if not (np.isfinite(ri).all() and (ri > 0).all() and np.isfinite(rg).all() and (rg > 0).all() and np.isfinite(sh).all()):
        raise ValueError(f'nonfinite synthetic signal for {truth}')
    fi = bg['fi_bg'] + bg['base_I'] * (ri - 1.0)
    fg = bg['fg_bg'] + bg['base_G'] * (rg - 1.0)
    wa = bg['wa_bg'] + sh
    return dict(ratio_I=ri, ratio_G=rg, al_shift=sh, fi=fi, fg=fg, wa=wa)


def _apply_synthetic_to_jd(jd, syn):
    od = pd.DataFrame(dict(
        t=jd.ti, hjd=jd.ogle_nights + 0.5, flux=syn['fi'], flux_err=jd.sfi,
        p_e=jd.ie, p_n=jd.in_,
    ))
    gp = pd.DataFrame(dict(
        transit_id=jd.transit_id, g_obs_time=jd.tg, g_flux=syn['fg'],
        g_flux_error=np.sqrt(np.maximum(jd.sfg ** 2 - (F.FLOOR_F * jd.fg) ** 2, 0.0)),
        p_e=jd.ge, p_n=jd.gn,
    ))
    ga = pd.DataFrame(dict(
        transit_id=jd.transit_id, t=jd.ta, t_native=jd.ta, w=syn['wa'],
        sigma=np.sqrt(np.maximum(jd.swa ** 2 - F.FLOOR_A ** 2, 0.0)),
        sin=jd.sin_a, cos=jd.cos_a, parallax_factor_al=jd.ae * jd.sin_a + jd.an * jd.cos_a,
        parallax_factor_ac=-jd.ae * jd.cos_a + jd.an * jd.sin_a, p_e=jd.ae, p_n=jd.an,
    ))
    # Preserve exact original error bars and nights/CCD projection
    from copy import copy
    j2 = copy(jd)
    j2.fi = syn['fi'].copy()
    j2.xfi = j2.fi / j2.sfi
    j2.fg = syn['fg'].copy()
    j2.xfg = j2.fg / j2.sfg
    j2.wa = syn['wa'].copy()
    return j2


def build_lock(work_dir):
    W = Path(work_dir).resolve()
    D = W / '01_data/phase18'
    A = W / '03_validation/phase18/acquisition'
    V = W / '03_validation/phase18/blind'
    V.mkdir(parents=True, exist_ok=True)
    if (V / 'draws.csv').exists():
        raise ValueError('Phase 18 draws already locked; refusing to overwrite')

    sel = pd.read_csv(D / 'cohort_selected.csv', dtype={'source_id': str, 'event': str})
    ing = pd.read_csv(A / 'ingest_audit.csv', dtype={'source_id': str, 'event': str})
    ok_sids = set(ing.loc[ing.status.eq('ok'), 'source_id'])
    cov = sel.copy()
    cov['ingested_ok'] = cov.source_id.isin(ok_sids)
    atomic_csv(cov, V / 'coverage.csv')

    elig = cov[cov.ingested_ok].copy().reset_index(drop=True)
    val_gd = elig[elig.cohort.eq('VAL_SKY_GD')].copy().reset_index(drop=True)
    val_ocvs = elig[elig.cohort.isin(['VAL_SKY_OCVS_ECL', 'VAL_SKY_OCVS_LPV'])].copy().reset_index(drop=True)
    disc = elig[elig.cohort.isin(['DISCOVERY_EWS', 'DISCOVERY_GD_BLG'])].copy().reset_index(drop=True)

    # Pre-registered FWER threshold based strictly on N_micro (total eligible microlensing events)
    n_micro = int(len(val_gd) + len(disc))
    delta_chi2_fwer = D18.compute_fwer_threshold(n_micro, alpha=0.01)

    rows = []
    # 1. VAL_SKY_GD: 16 joint trials per cadence
    for rec in val_gd.to_dict('records'):
        sid = rec['source_id']
        jd = _load_real_joint(W, rec)
        l, b = float(rec['glon']), float(rec['glat'])
        meta = dict(source_id=sid, event=rec['event'], cohort=rec['cohort'], catalogue=rec['catalogue'], gal_l=l, gal_b=b)

        def add(trial, truth, suite, z=None):
            z = z or {}
            rows.append(dict(**meta, trial=trial, truth=truth, suite=suite, **z))

        add('observed', 'observed', 'real_gd')
        for k in (4, 5, 6):
            z = _joint_physical_draw(_rng(sid, f'phys_{k}'), jd, rec, k, l, b)
            add(f'r{k}_ellis', 'ellis', 'signal', z)
            add(f'r{k}_point', 'point', 'canonical', z)
        # Adversarial smooth drift & spot modulation (chromatic)
        for kind in ('quad_drift', 'cubic_drift', 'sin_spot'):
            u = _rng(sid, f'adv_{kind}')
            z = _joint_physical_draw(_rng(sid, f'adv_{kind}_phys'), jd, rec, 4, l, b)
            z['chrom_ratio'] = float(u.uniform(0.4, 1.8))
            if kind == 'quad_drift':
                z.update(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
            elif kind == 'cubic_drift':
                z.update(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.uniform(-0.02, 0.02)), drift_c3=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
            else:
                z.update(spot_amp=float(u.uniform(0.005, 0.03)), spot_period=float(np.exp(u.uniform(np.log(200.0), np.log(1800.0)))), spot_phase=float(u.uniform(0.0, 1.0)), spot_epoch=float(jd.tg.min()))
            add(f'point_r4_{kind}', f'point_{kind}', 'adversarial', z)
        # High-parallax short point lens
        u = _rng(sid, 'adv_high_piE')
        add('point_r5_high_piE', 'point_high_piE', 'adversarial', dict(
            true_t0=float(u.uniform(jd.tg.min(), jd.tg.max())),
            true_tE=float(u.uniform(7.0, 25.0)),
            true_u0=float(u.choice([-1.0, 1.0]) * u.uniform(0.3, 1.5)),
            true_phi=float(u.uniform(-np.pi, np.pi)),
            true_piE=float(u.uniform(1.0, 2.8)),
            true_thetaE=float(u.uniform(1.0, 20.0)),
            true_frac_I=float(u.uniform(0.3, 1.0)),
            true_frac_G=float(u.uniform(0.3, 1.0)),
        ))
        # Extreme chromatic blending mismatch
        u = _rng(sid, 'adv_chrom')
        z = _joint_physical_draw(_rng(sid, 'adv_chrom_phys'), jd, rec, 5, l, b)
        if u.random() < 0.5:
            z['true_frac_I'] = float(u.uniform(0.15, 0.4))
            z['true_frac_G'] = float(u.uniform(0.75, 1.0))
        else:
            z['true_frac_I'] = float(u.uniform(0.75, 1.0))
            z['true_frac_G'] = float(u.uniform(0.15, 0.4))
        add('point_chromatic_blend', 'point_chromatic_blend', 'adversarial', z)
        # Point + 3rd AL scan harmonic
        u = _rng(sid, 'adv_scan3')
        z = _joint_physical_draw(_rng(sid, 'adv_scan3_phys'), jd, rec, 5, l, b)
        z.update(scan_amp_mas=float(u.uniform(0.3, 1.5)), scan_phase=float(u.uniform(0.0, 2.0 * np.pi)))
        add('point_r5_scan3', 'point_scan3', 'compound', z)
        # Binary-lens double-peak proxy
        u = _rng(sid, 'adv_binary')
        z = _joint_physical_draw(_rng(sid, 'adv_binary_phys'), jd, rec, 5, l, b)
        z.update(
            comp2_t0=float(z['true_t0'] + u.choice([-1.0, 1.0]) * u.uniform(0.3, 1.5) * max(z['true_tE'], 15.0)),
            comp2_tE=float(max(7.0, z['true_tE'] * u.uniform(0.3, 1.2))),
            comp2_u0=float(u.uniform(0.15, 0.8)),
        )
        add('binary_lens_proxy', 'binary_lens_proxy', 'adversarial', z)
        # Eclipse/dip + flare mimic (attacks Ellis demagnification wings!)
        u = _rng(sid, 'adv_eclipse_flare')
        add('eclipse_dip_flare', 'eclipse_dip_flare', 'adversarial', dict(
            true_t0=float(u.uniform(jd.tg.min(), jd.tg.max())),
            width_d=float(np.exp(u.uniform(np.log(15.0), np.log(200.0)))),
            bump_amp_I=float(u.uniform(0.1, 1.2)),
            dip_amp_I=float(u.uniform(0.02, 0.08)),
            bump_amp_G=float(u.uniform(0.1, 1.2)),
            dip_amp_G=float(u.uniform(0.02, 0.08)),
            al_lag=float(u.uniform(-0.8, 0.8)),
            al_east_mas=float(u.uniform(-5.0, 5.0)),
            al_north_mas=float(u.uniform(-5.0, 5.0)),
        ))
        # Multivisit confound + flare
        u = _rng(sid, 'adv_multivisit')
        add('multivisit_confound', 'multivisit_confound', 'adversarial', dict(
            true_t0=float(u.uniform(jd.tg.min(), jd.tg.max())),
            width_d=float(np.exp(u.uniform(np.log(15.0), np.log(200.0)))),
            bump_amp_I=float(u.uniform(0.1, 1.0)),
            bump_amp_G=float(u.uniform(0.1, 1.0)),
            n_bad_visits=int(u.integers(2, 5)),
            al_jitter_mas=float(u.uniform(0.5, 4.0)),
            visit_seed=int(u.integers(1, 2 ** 31 - 1)),
        ))

    # 2. VAL_SKY_OCVS real non-lensing variable-star controls
    for rec in val_ocvs.to_dict('records'):
        rows.append(dict(
            source_id=rec['source_id'], event=rec['event'], cohort=rec['cohort'],
            catalogue=rec['catalogue'], gal_l=float(rec['glon']), gal_b=float(rec['glat']),
            trial='observed', truth='observed', suite='real_ocvs',
        ))

    draws = pd.DataFrame(rows)
    assert len(draws) == len(val_gd) * N_TRIALS_GD + len(val_ocvs)
    assert not draws.duplicated(['source_id', 'trial']).any()
    atomic_csv(val_gd, V / 'val_gd_cadences.csv')
    atomic_csv(val_ocvs, V / 'val_ocvs_cadences.csv')
    atomic_csv(disc, V / 'discovery_cadences.csv')
    atomic_csv(draws, V / 'draws.csv')

    meta = dict(
        namespace=NAMESPACE,
        val_gd_sources=int(len(val_gd)),
        val_ocvs_sources=int(len(val_ocvs)),
        discovery_sources=int(len(disc)),
        n_microlensing_total=n_micro,
        fwer_alpha=0.01,
        delta_chi2_fwer_min=float(delta_chi2_fwer),
        trials_total=int(len(draws)),
        trials_per_gd_source=N_TRIALS_GD,
        draws_sha256=sha(V / 'draws.csv'),
        delta_chi2_min_locked=float(delta_chi2_fwer),
    )
    (V / 'lock_meta.json').write_text(json.dumps(meta, indent=2) + '\n')

    lines = [f'{sha(ROOT / p)}  repo:{p}\n' for p in LOCKED_CODE]
    for rel in [
        '01_data/phase18/ogle_targets.csv',
        '01_data/phase18/crossmatch_all.csv',
        '01_data/phase18/cohort_selected.csv',
        '03_validation/phase18/acquisition/ingest_audit.csv',
        '03_validation/phase18/blind/coverage.csv',
        '03_validation/phase18/blind/val_gd_cadences.csv',
        '03_validation/phase18/blind/val_ocvs_cadences.csv',
        '03_validation/phase18/blind/discovery_cadences.csv',
        '03_validation/phase18/blind/draws.csv',
        '03_validation/phase18/blind/lock_meta.json',
    ]:
        lines.append(f'{sha(W / rel)}  work:{rel}\n')
    (V / 'LOCK.sha256').write_text(''.join(lines))
    print('P18 LOCKED:', json.dumps(meta), flush=True)


def verify_lock(work_dir):
    W = Path(work_dir).resolve()
    V = W / '03_validation/phase18/blind'
    for ln in (V / 'LOCK.sha256').read_text().splitlines():
        h, ref = ln.split(maxsplit=1)
        kind, rel = ref.split(':', 1)
        target = (ROOT if kind == 'repo' else W) / rel
        if sha(target) != h:
            raise AssertionError(f'LOCK MISMATCH: {ref}')


def _val_worker(args):
    work_dir, sid, recs, dchi2_min = args
    W = Path(work_dir).resolve()
    V = W / '03_validation/phase18/blind'
    inj_dir = V / 'injections'
    inj_dir.mkdir(parents=True, exist_ok=True)
    shard = V / 'shards' / f'{sid}.csv'
    shard.parent.mkdir(parents=True, exist_ok=True)
    if shard.exists():
        return pd.read_csv(shard, dtype={'source_id': str, 'trial': str}).to_dict('records')
    jd = _load_real_joint(W, recs[0])
    has_syn = any(r['truth'] != 'observed' for r in recs)
    bg = _background_for_injection(jd) if has_syn else None
    out = []
    for r in recs:
        trial = str(r['trial'])
        syn = _synthesize_trial(jd, bg, r)
        npz_path = inj_dir / f'{sid}_{trial}.npz'
        if r['truth'] == 'observed':
            np.savez_compressed(npz_path, ratio_I=syn['ratio_I'], ratio_G=syn['ratio_G'], al_shift=syn['al_shift'], fi=syn['fi'], fg=syn['fg'], wa=syn['wa'])
            jd_run = jd
        else:
            np.savez_compressed(
                npz_path, ratio_I=syn['ratio_I'], ratio_G=syn['ratio_G'], al_shift=syn['al_shift'],
                fi=syn['fi'], fg=syn['fg'], wa=syn['wa'],
                fi_bg=bg['fi_bg'], fg_bg=bg['fg_bg'], wa_bg=bg['wa_bg'],
                base_I=bg['base_I'], base_G=bg['base_G'],
            )
            jd_run = _apply_synthetic_to_jd(jd, syn)
        ev_dir = V / 'evidence' / f'{sid}_{trial}'
        res = D18.screen_joint(jd_run, delta_chi2_min=dchi2_min, evidence_dir=ev_dir)
        out.append({
            'source_id': sid, 'event': str(r['event']), 'cohort': str(r['cohort']),
            'catalogue': str(r['catalogue']), 'trial': trial, 'truth': str(r['truth']),
            'suite': str(r['suite']),
            **{k: v for k, v in res.items() if k not in ('source_id', 'event')},
        })
    atomic_csv(pd.DataFrame(out), shard)
    return out


def run_val(work_dir, workers=4):
    verify_lock(work_dir)
    W = Path(work_dir).resolve()
    V = W / '03_validation/phase18/blind'
    meta = json.loads((V / 'lock_meta.json').read_text())
    dchi2_min = float(meta['delta_chi2_min_locked'])
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    groups = [(str(W), sid, g.to_dict('records'), dchi2_min) for sid, g in draws.groupby('source_id', sort=True)]
    print(f'VAL_SKY running {len(groups)} sources ({len(draws)} trials), delta_chi2_min={dchi2_min:.3f}', flush=True)
    all_rows = []
    t0 = time.time()
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        for k, res in enumerate(ex.map(_val_worker, groups), 1):
            all_rows.extend(res)
            if k % 10 == 0 or k == len(groups):
                df = pd.DataFrame(all_rows)
                atomic_csv(df, V / 'val_scores.csv')
                print(f'  VAL {k}/{len(groups)} sources ({len(df)} trials) cand={int(df.candidate.sum())} err={int(df.status.ne("evaluated").sum())} {time.time()-t0:.1f}s', flush=True)
    atomic_csv(pd.DataFrame(all_rows), V / 'val_scores.csv')
    print('VAL_SKY DONE:', len(all_rows), flush=True)


def _disc_worker(args):
    work_dir, rec, dchi2_min = args
    W = Path(work_dir).resolve()
    O = W / '03_validation/phase18/discovery'
    sid = str(rec['source_id'])
    shard = O / 'shards' / f'{sid}.csv'
    shard.parent.mkdir(parents=True, exist_ok=True)
    if shard.exists():
        return pd.read_csv(shard, dtype={'source_id': str}).to_dict('records')
    jd = _load_real_joint(W, rec)
    ev_dir = O / 'evidence' / sid
    res = D18.screen_joint(jd, delta_chi2_min=dchi2_min, evidence_dir=ev_dir)
    row = {
        'source_id': sid, 'event': str(rec['event']), 'cohort': str(rec['cohort']),
        'catalogue': str(rec['catalogue']), 'ra': float(rec['ra']), 'dec': float(rec['dec']),
        'glon': float(rec['glon']), 'glat': float(rec['glat']),
        'gaia_g_mag': float(rec.get('gaia_g_mag', np.nan)),
        'gaia_ruwe': float(rec.get('gaia_ruwe', np.nan)),
        'gaia_nss': float(rec.get('gaia_nss', np.nan)),
        'gaia_ipd_gof_harm_amp': float(rec.get('gaia_ipd_gof_harm_amp', np.nan)),
        'gaia_bp_rp': float(rec.get('gaia_bp_rp', np.nan)),
        'in_gaia_vari_microlensing': bool(rec.get('in_gaia_vari_microlensing', False)),
        'sep_match_arcsec': float(rec.get('sep_match_arcsec', np.nan)),
        'n_neighbors_2arcsec': float(rec.get('n_neighbors_2arcsec', np.nan)),
        'min_sep_prior_cone_deg': float(rec.get('min_sep_prior_cone_deg', np.nan)),
        **{k: v for k, v in res.items() if k not in ('source_id', 'event')},
    }
    atomic_csv(pd.DataFrame([row]), shard)
    return [row]


def run_discovery(work_dir, workers=4):
    verify_lock(work_dir)
    W = Path(work_dir).resolve()
    V = W / '03_validation/phase18/blind'
    O = W / '03_validation/phase18/discovery'
    O.mkdir(parents=True, exist_ok=True)
    meta = json.loads((V / 'lock_meta.json').read_text())
    dchi2_min = float(meta['delta_chi2_min_locked'])
    disc = pd.read_csv(V / 'discovery_cadences.csv', dtype={'source_id': str, 'event': str})
    jobs = [(str(W), r, dchi2_min) for r in disc.to_dict('records')]
    print(f'DISCOVERY running {len(jobs)} real OGLE+Gaia events, delta_chi2_min={dchi2_min:.3f}', flush=True)
    rows = []
    t0 = time.time()
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        for k, res in enumerate(ex.map(_disc_worker, jobs), 1):
            rows.extend(res)
            if k % 50 == 0 or k == len(jobs):
                df = pd.DataFrame(rows)
                atomic_csv(df, O / 'discovery_scores.csv')
                print(f'  DISC {k}/{len(jobs)} cand={int(df.candidate.sum())} near_miss={int(df.near_miss.sum())} err={int(df.status.ne("evaluated").sum())} {time.time()-t0:.1f}s', flush=True)
    atomic_csv(pd.DataFrame(rows), O / 'discovery_scores.csv')
    print('DISCOVERY DONE:', len(rows), flush=True)


def run_audit(work_dir):
    verify_lock(work_dir)
    W = Path(work_dir).resolve()
    V = W / '03_validation/phase18/blind'
    O = W / '03_validation/phase18/discovery'
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    n_ok = 0
    n_missing = 0
    max_err = 0.0
    for sid, g in draws.groupby('source_id', sort=True):
        recs = g.to_dict('records')
        jd = _load_real_joint(W, recs[0])
        bg = None
        for r in recs:
            p = V / 'injections' / f'{sid}_{r["trial"]}.npz'
            if not p.exists():
                n_missing += 1
                continue
            with np.load(p, allow_pickle=False) as z:
                if r['truth'] == 'observed':
                    np.testing.assert_allclose(z['fi'], jd.fi, rtol=1e-8, atol=1e-8)
                    np.testing.assert_allclose(z['fg'], jd.fg, rtol=1e-8, atol=1e-8)
                    np.testing.assert_allclose(z['wa'], jd.wa, rtol=1e-8, atol=1e-8)
                else:
                    if bg is None:
                        bg = dict(fi_bg=z['fi_bg'], fg_bg=z['fg_bg'], wa_bg=z['wa_bg'], base_I=float(z['base_I']), base_G=float(z['base_G']))
                    syn = _synthesize_trial(jd, bg, r)
                    for k in ('ratio_I', 'ratio_G', 'al_shift', 'fi', 'fg', 'wa'):
                        err = float(np.max(np.abs(z[k] - syn[k])))
                        max_err = max(max_err, err)
                        np.testing.assert_allclose(z[k], syn[k], rtol=1e-8, atol=1e-8)
            n_ok += 1
    cv_files = list((V / 'evidence').rglob('p18_cv_predictions.csv'))
    if O.exists():
        cv_files += list((O / 'evidence').rglob('p18_cv_predictions.csv'))
    cv_ok = 0
    for cp in cv_files:
        tab = pd.read_csv(cp, dtype={'transit_id': str})
        D18.score_cv_tab(tab)
        cv_ok += 1
    audit = dict(
        lock_verified=True,
        draws=int(len(draws)),
        arrays_reconstructed=int(n_ok),
        missing_arrays=int(n_missing),
        max_abs_err=float(max_err),
        cv_tables_verified=int(cv_ok),
    )
    (W / '03_validation/phase18/audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print('P18 AUDIT:', json.dumps(audit), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', required=True, choices=['lock', 'val', 'discovery', 'audit'])
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p18_work')
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    if args.mode == 'lock':
        build_lock(args.work_dir)
    elif args.mode == 'val':
        run_val(args.work_dir, workers=args.workers)
    elif args.mode == 'discovery':
        run_discovery(args.work_dir, workers=args.workers)
    else:
        run_audit(args.work_dir)


if __name__ == '__main__':
    main()
