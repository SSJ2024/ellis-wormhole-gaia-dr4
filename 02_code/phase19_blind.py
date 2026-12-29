"""Phase 19 DEV calibration, hash-locked BLIND validation, discovery search, and audit.

Modes:
  - `--mode dev`: runs calibration & diagnostic suite strictly on `split == 'DEV'`
    cadences (NEVER touches `BLIND` or `phase19_fresh_ocvs`!). Supports overriding
    a candidate JSON config via `--config` to verify sensitivity & FPR on DEV.
  - `--mode lock`: builds deterministic SHA-256-seeded draws on `split == 'BLIND'`
    (`bwsb_g18` microlensing cadences + Galactic-prior `r4/r5/r6`, guaranteed
    overlap `ov4/ov5/ov6`, sensitivity grid `sens_*`, adversarial negative
    controls, and ALL BLIND/fresh OCVS non-lensing controls) and writes
    `03_validation/phase19/blind/LOCK.sha256` covering protocol, frozen config,
    code, completeness ledger, KMTNet cross-calibration, and draws strictly
    BEFORE any BLIND scoring begins.
  - `--mode val`: verifies `LOCK.sha256`, then runs the frozen detector on all
    locked BLIND trials, saving exact `.npz` arrays and Stage-3 CV evidence.
  - `--mode discovery`: verifies `LOCK.sha256`, then runs the EXACT same frozen
    detector on all real eligible microlensing events (primary `bwsb_g18` plus
    extended `bwsb_g185` completeness stratum).
  - `--mode audit`: verifies `LOCK.sha256`, independently reconstructs 100% of
    saved `.npz` injection arrays (`rtol=1e-8, atol=1e-8`), and verifies 100% of
    saved Stage-3 CV tables (`score_cv_tab`, incl. exact discrete-sign mixture
    weight/NLL consistency).
"""
import argparse
import concurrent.futures as cf
from copy import copy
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
import phase12_galactic_sim as G12
import phase19_detector as D19
import phase19_models as M
from phase4_physics import theta_mas, MAS, PC, RSUN
from phase6_develop import draw_until
from phase14_calibrate import atomic_csv, sha

ROOT = Path(__file__).resolve().parents[1]
NAMESPACE = 'phase19-multisurvey-draws-20261228-v1'
warnings.filterwarnings('ignore', category=RuntimeWarning)

LOCKED_CODE = [
    '03_validation/phase19/PROTOCOL.md',
    '03_validation/phase19/phase19_config.json',
    '02_code/lens.py',
    '02_code/dev_fit.py',
    '02_code/dev_prepare.py',
    '02_code/prepare.py',
    '02_code/phase16_identifiability.py',
    '02_code/phase18_ephem.py',
    '02_code/phase19_ephem.py',
    '02_code/phase19_acquire.py',
    '02_code/phase19_models.py',
    '02_code/phase19_detector.py',
    '02_code/phase19_blind.py',
]

SENS_GRID_TE = [15.0, 30.0, 60.0, 120.0, 240.0, 480.0, 900.0]
SENS_GRID_U0 = [0.15, 0.35, 0.60, 0.90, 1.20]
SENS_GRID_THETA = [0.5, 1.5, 4.0, 10.0]


def _rng(sid, key):
    h = hashlib.sha256(f'{NAMESPACE}:{sid}:{key}'.encode()).digest()[:8]
    return np.random.default_rng(int.from_bytes(h, 'big'))


def _safe_key(name):
    return str(name).replace('-', '_').replace(' ', '_')


def load_real_joint(work_root, rec, include_kmtnet=True):
    """Load real multi-survey JointData (OGLE I + KMTNet I + Gaia G + Gaia AL)."""
    W = Path(work_root).resolve()
    D = W / '01_data/phase19'
    sid = str(rec['source_id'])
    odf = pd.read_csv(D / 'derived_ogle' / f'{sid}.csv')
    gp = pd.read_csv(D / 'derived_gaia' / sid / 'photometry_transit.csv', dtype={'transit_id': str})
    ga = pd.read_csv(D / 'derived_gaia' / sid / 'astrometry_transit.csv', dtype={'transit_id': str})
    ccd_p = D / 'derived_gaia' / sid / 'astrometry_ccd.csv'
    ccd = pd.read_csv(ccd_p, dtype={'transit_id': str}) if ccd_p.exists() else None
    if ccd is not None and 'selected' in ccd.columns:
        ccd = ccd[ccd.selected.astype(bool)].copy()
    kmt_streams = []
    if include_kmtnet:
        kd = D / 'derived_kmtnet' / sid
        if kd.exists():
            by_site = {}
            for kp in sorted(kd.glob('*.csv')):
                kdf = pd.read_csv(kp)
                if len(kdf) < 20:
                    continue
                site = kp.stem[:4]
                prev = by_site.get(site)
                if prev is None or len(kdf) > len(prev[1]):
                    by_site[site] = (kp.stem, kdf)
            for site in sorted(by_site):
                kmt_streams.append(by_site[site])
    # Do NOT pass catalog t0/tau into detector so real and injected trials are treated identically
    return M.build_joint_data(
        sid, str(rec['event']), odf, gp, ga,
        kmt_streams=kmt_streams or None, ccd_df=ccd,
        meta=dict(
            cohort=str(rec.get('cohort', '')),
            split=str(rec.get('split', '')),
            kmt_n_streams=len(kmt_streams),
        ),
    )


def _background_for_injection(jd):
    """Subtract best-fit point lens excess from every stream to yield clean real residual background."""
    p_info, _ = M.fit_physical(jd, 'point', max_nfev=120, n_grid_seeds=3)
    pr = M.predict_model_arrays(jd, p_info, 'point')
    f_bg = {}
    base = {}
    for s in jd.streams:
        co = p_info['stream_coeffs'][s.name]
        fs, fb = float(co[0]), float(co[1])
        m = M.F.MODELS['point'](pr['u_streams'][s.name])[0]
        excess = fs * (m - 1.0)
        b_arr = np.maximum(s.f - excess, 0.05 * float(np.median(s.f)))
        f_bg[s.name] = b_arr
        base[s.name] = float(max(fs + fb, 1e-6))
    wa_bg = jd.wa - pr['shift_al']
    return dict(
        f_bg=f_bg, base=base, wa_bg=wa_bg,
        bg_point_t0=float(p_info['t0']),
        bg_point_tE=float(p_info['tE']),
        bg_point_thetaE=float(p_info['thetaE']),
    )


def _physical_draw(u, jd, rec, decade, l, b, t_lo, t_hi, max_te=None):
    p_shim = pd.DataFrame({'g_obs_time': jd.gaia_stream.t})
    z = G12.physical_draw(u, p_shim, rec, decade, l, b, theta_mas, MAS, PC, RSUN, draw_until)
    z['true_t0'] = float(u.uniform(t_lo, t_hi))
    if max_te is not None and float(z['true_tE']) > float(max_te):
        z['true_tE'] = float(u.uniform(10.0, max_te))
    # Independent chromatic blending across OGLE I, KMTNet I, and Gaia G
    z['true_frac_I'] = float(u.uniform(0.3, 1.0))
    z['true_frac_K'] = float(u.uniform(0.3, 1.0))
    z['true_frac_G'] = float(u.uniform(0.3, 1.0))
    z['source_fraction'] = z['true_frac_G']
    return z


def _stream_frac_for_trial(s, r):
    if s.survey == 'OGLE':
        return float(r['true_frac_I'])
    if s.survey == 'KMTNet':
        fk = r.get('true_frac_K', np.nan)
        return float(fk if np.isfinite(fk) else r['true_frac_I'])
    return float(r['true_frac_G'])


def _synthesize_trial(jd, bg, r):
    """Synthesize multi-survey trial across OGLE, all KMTNet streams, Gaia G, and Gaia AL."""
    truth = str(r['truth'])
    if truth == 'observed':
        return dict(
            ratios={s.name: np.ones_like(s.f) for s in jd.streams},
            fluxes={s.name: s.f.copy() for s in jd.streams},
            al_shift=np.zeros_like(jd.wa),
            wa=jd.wa.copy(),
        )

    def phys_eval(model_name, par5, sgn, thetaE, fr_map=None):
        fn = F.MODELS[model_name]
        ratios = {}
        for s in jd.streams:
            _, _, u = F.track(s.t, s.p_e, s.p_n, par5, sgn)
            m, _ = fn(u)
            fr = float(fr_map[s.name]) if fr_map is not None else _stream_frac_for_trial(s, r)
            ratios[s.name] = 1.0 + fr * (m - 1.0)
        fr_g = float(r['true_frac_G']) if fr_map is None else float(fr_map[jd.gaia_stream.name])
        ue, un, ua = F.track(jd.ta, jd.ae, jd.an, par5, sgn)
        ma, sc = fn(ua)
        wt = fr_g * ma / (1.0 - fr_g + fr_g * ma)
        sh = float(thetaE) * sc * (ue * jd.sin_a + un * jd.cos_a) * wt
        return ratios, sh

    if truth in ('ellis', 'point', 'point_high_piE', 'point_chromatic_blend'):
        mname = 'ellis' if truth == 'ellis' else 'point'
        par5 = np.array([r['true_t0'], math.log(r['true_tE']), math.log(abs(r['true_u0'])), r['true_phi'], r['true_piE']], dtype=float)
        sgn = float(np.sign(r['true_u0']) or 1.0)
        ratios, sh = phys_eval(mname, par5, sgn, float(r['true_thetaE']))
    elif truth in ('point_quad_drift', 'point_cubic_drift', 'point_sin_spot'):
        par5 = np.array([r['true_t0'], math.log(r['true_tE']), math.log(abs(r['true_u0'])), r['true_phi'], r['true_piE']], dtype=float)
        sgn = float(np.sign(r['true_u0']) or 1.0)
        ratios, sh = phys_eval('point', par5, sgn, float(r['true_thetaE']))
        chrom = float(r['chrom_ratio'])
        for s in jd.streams:
            tn = (s.t - float(s.t.mean())) / max(0.5 * float(s.t.max() - s.t.min()), 1.0)
            scale = chrom if s.survey == 'Gaia' else 1.0
            if truth == 'point_quad_drift':
                dr = scale * (float(r['drift_c1']) * tn + float(r['drift_c2']) * tn ** 2)
            elif truth == 'point_cubic_drift':
                dr = scale * (float(r['drift_c1']) * tn + float(r['drift_c2']) * tn ** 2 + float(r['drift_c3']) * tn ** 3)
            else:
                dr = scale * float(r['spot_amp']) * np.sin(2.0 * np.pi * ((s.t - float(r['spot_epoch'])) / float(r['spot_period']) + float(r['spot_phase'])))
            ratios[s.name] = np.maximum(ratios[s.name] + dr, 0.05)
    elif truth == 'point_scan3':
        par5 = np.array([r['true_t0'], math.log(r['true_tE']), math.log(abs(r['true_u0'])), r['true_phi'], r['true_piE']], dtype=float)
        sgn = float(np.sign(r['true_u0']) or 1.0)
        ratios, sh = phys_eval('point', par5, sgn, float(r['true_thetaE']))
        sh = sh + float(r['scan_amp_mas']) * np.sin(3.0 * jd.psi + float(r['scan_phase']))
    elif truth == 'binary_lens_proxy':
        t1, te1, b1 = float(r['true_t0']), float(r['true_tE']), float(abs(r['true_u0']))
        t2, te2, b2 = float(r['comp2_t0']), float(r['comp2_tE']), float(abs(r['comp2_u0']))
        ratios = {}
        for s in jd.streams:
            fr = _stream_frac_for_trial(s, r)
            m1, _ = lens.point(np.hypot((s.t - t1) / te1, b1))
            m2, _ = lens.point(np.hypot((s.t - t2) / te2, b2))
            ratios[s.name] = 1.0 + fr * (m1 - 1.0) + 0.6 * fr * (m2 - 1.0)
        qa1 = (jd.ta - t1) / te1
        qa2 = (jd.ta - t2) / te2
        _, sc1 = lens.point(np.hypot(qa1, b1))
        _, sc2 = lens.point(np.hypot(qa2, b2))
        th, ph = float(r['true_thetaE']), float(r['true_phi'])
        sh = th * (
            sc1 * (qa1 * np.sin(jd.psi - ph) + b1 * np.cos(jd.psi - ph))
            + 0.6 * sc2 * (qa2 * np.sin(jd.psi - ph) + b2 * np.cos(jd.psi - ph))
        )
    elif truth == 'eclipse_dip_flare':
        t0, w = float(r['true_t0']), float(r['width_d'])
        ratios = {}
        for s in jd.streams:
            ba = float(r['bump_amp_G'] if s.survey == 'Gaia' else r['bump_amp_I'])
            da = float(r['dip_amp_G'] if s.survey == 'Gaia' else r['dip_amp_I'])
            k0 = np.exp(-0.5 * ((s.t - t0) / w) ** 2)
            km = np.exp(-0.5 * ((s.t - (t0 - 2.0 * w)) / w) ** 2)
            kp = np.exp(-0.5 * ((s.t - (t0 + 2.0 * w)) / w) ** 2)
            ratios[s.name] = np.maximum(1.0 + ba * k0 - 0.5 * da * (km + kp), 0.05)
        ka = np.exp(-0.5 * ((jd.ta - (t0 + float(r['al_lag']) * w)) / w) ** 2)
        sh = ka * (float(r['al_east_mas']) * jd.sin_a + float(r['al_north_mas']) * jd.cos_a)
    elif truth == 'multivisit_confound':
        t0, w = float(r['true_t0']), float(r['width_d'])
        ratios = {}
        for s in jd.streams:
            amp = float(r['bump_amp_G'] if s.survey == 'Gaia' else r['bump_amp_I'])
            ratios[s.name] = 1.0 + amp * np.exp(-0.5 * ((s.t - t0) / w) ** 2)
        uniq_v = np.unique(jd.visit)
        rng_v = np.random.default_rng(int(r['visit_seed']))
        k_v = min(len(uniq_v), max(2, int(r['n_bad_visits'])))
        bad_v = set(rng_v.choice(uniq_v, size=k_v, replace=False).tolist())
        sh = np.zeros_like(jd.ta)
        for v in bad_v:
            sh[jd.visit == v] = float(rng_v.uniform(-1.0, 1.0) * float(r['al_jitter_mas']))
    else:
        raise ValueError(f'unknown truth: {truth}')

    fluxes = {}
    for s in jd.streams:
        rat = ratios[s.name]
        if not (np.isfinite(rat).all() and (rat > 0).all()):
            raise ValueError(f'nonfinite synthetic flux ratio for {truth}/{s.name}')
        fluxes[s.name] = bg['f_bg'][s.name] + bg['base'][s.name] * (rat - 1.0)
    if not np.isfinite(sh).all():
        raise ValueError(f'nonfinite synthetic AL shift for {truth}')
    wa = bg['wa_bg'] + sh
    return dict(ratios=ratios, fluxes=fluxes, al_shift=sh, wa=wa)


def _apply_synthetic_to_jd(jd, syn):
    j2 = copy(jd)
    new_streams = []
    for s in jd.streams:
        sc = copy(s)
        f_new = syn['fluxes'][s.name].copy()
        sc.f = f_new
        sc.xf = f_new / sc.sf
        new_streams.append(sc)
    j2.streams = new_streams
    j2.wa = syn['wa'].copy()
    return j2


def _add_adv_draws(add, sid, jd, rec, l, b, t_lo, t_hi, max_te):
    for kind in ('quad_drift', 'cubic_drift', 'sin_spot'):
        u = _rng(sid, f'adv_{kind}')
        z = _physical_draw(_rng(sid, f'adv_{kind}_phys'), jd, rec, 4, l, b, t_lo, t_hi, max_te=max_te)
        z['chrom_ratio'] = float(u.uniform(0.4, 1.8))
        if kind == 'quad_drift':
            z.update(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
        elif kind == 'cubic_drift':
            z.update(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.uniform(-0.02, 0.02)), drift_c3=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
        else:
            z.update(spot_amp=float(u.uniform(0.005, 0.03)), spot_period=float(np.exp(u.uniform(np.log(200.0), np.log(1800.0)))), spot_phase=float(u.uniform(0.0, 1.0)), spot_epoch=float(jd.gaia_tmin))
        add(f'point_r4_{kind}', f'point_{kind}', 'adversarial', 'in_overlap', z)

    u = _rng(sid, 'adv_high_piE')
    add('point_r5_high_piE', 'point_high_piE', 'adversarial', 'in_overlap', dict(
        true_t0=float(u.uniform(t_lo, t_hi)),
        true_tE=float(u.uniform(7.0, 25.0)),
        true_u0=float(u.choice([-1.0, 1.0]) * u.uniform(0.3, 1.5)),
        true_phi=float(u.uniform(-np.pi, np.pi)),
        true_piE=float(u.uniform(1.0, 2.8)),
        true_thetaE=float(u.uniform(1.0, 20.0)),
        true_frac_I=float(u.uniform(0.3, 1.0)),
        true_frac_K=float(u.uniform(0.3, 1.0)),
        true_frac_G=float(u.uniform(0.3, 1.0)),
    ))
    u = _rng(sid, 'adv_chrom')
    z = _physical_draw(_rng(sid, 'adv_chrom_phys'), jd, rec, 5, l, b, t_lo, t_hi, max_te=max_te)
    if u.random() < 0.5:
        z['true_frac_I'], z['true_frac_K'], z['true_frac_G'] = float(u.uniform(0.15, 0.4)), float(u.uniform(0.15, 0.4)), float(u.uniform(0.75, 1.0))
    else:
        z['true_frac_I'], z['true_frac_K'], z['true_frac_G'] = float(u.uniform(0.75, 1.0)), float(u.uniform(0.75, 1.0)), float(u.uniform(0.15, 0.4))
    add('point_chromatic_blend', 'point_chromatic_blend', 'adversarial', 'in_overlap', z)

    u = _rng(sid, 'adv_scan3')
    z = _physical_draw(_rng(sid, 'adv_scan3_phys'), jd, rec, 5, l, b, t_lo, t_hi, max_te=max_te)
    z.update(scan_amp_mas=float(u.uniform(0.3, 1.5)), scan_phase=float(u.uniform(0.0, 2.0 * np.pi)))
    add('point_r5_scan3', 'point_scan3', 'compound', 'in_overlap', z)

    u = _rng(sid, 'adv_binary')
    z = _physical_draw(_rng(sid, 'adv_binary_phys'), jd, rec, 5, l, b, t_lo, t_hi, max_te=max_te)
    z.update(
        comp2_t0=float(z['true_t0'] + u.choice([-1.0, 1.0]) * u.uniform(0.3, 1.5) * max(z['true_tE'], 15.0)),
        comp2_tE=float(max(7.0, z['true_tE'] * u.uniform(0.3, 1.2))),
        comp2_u0=float(u.uniform(0.15, 0.8)),
    )
    add('binary_lens_proxy', 'binary_lens_proxy', 'adversarial', 'in_overlap', z)

    u = _rng(sid, 'adv_eclipse_flare')
    add('eclipse_dip_flare', 'eclipse_dip_flare', 'adversarial', 'in_overlap', dict(
        true_t0=float(u.uniform(t_lo, t_hi)),
        width_d=float(np.exp(u.uniform(np.log(15.0), np.log(200.0)))),
        bump_amp_I=float(u.uniform(0.1, 1.2)), dip_amp_I=float(u.uniform(0.02, 0.08)),
        bump_amp_G=float(u.uniform(0.1, 1.2)), dip_amp_G=float(u.uniform(0.02, 0.08)),
        al_lag=float(u.uniform(-0.8, 0.8)),
        al_east_mas=float(u.uniform(-5.0, 5.0)), al_north_mas=float(u.uniform(-5.0, 5.0)),
    ))
    u = _rng(sid, 'adv_multivisit')
    add('multivisit_confound', 'multivisit_confound', 'adversarial', 'in_overlap', dict(
        true_t0=float(u.uniform(t_lo, t_hi)),
        width_d=float(np.exp(u.uniform(np.log(15.0), np.log(200.0)))),
        bump_amp_I=float(u.uniform(0.1, 1.0)), bump_amp_G=float(u.uniform(0.1, 1.0)),
        n_bad_visits=int(u.integers(2, 5)),
        al_jitter_mas=float(u.uniform(0.5, 4.0)),
        visit_seed=int(u.integers(1, 2 ** 31 - 1)),
    ))


def _overlap_bounds(jd, margin_d=30.0):
    lo = max(jd.ground_tmin, jd.gaia_tmin) + margin_d
    hi = min(jd.ground_tmax, jd.gaia_tmax) - margin_d
    if hi <= lo + 60.0:
        lo = max(jd.ground_tmin, jd.gaia_tmin)
        hi = min(jd.ground_tmax, jd.gaia_tmax)
    if hi <= lo + 10.0:
        lo, hi = jd.gaia_tmin, jd.gaia_tmax
    return float(lo), float(hi)


def _deterministic_pick(df, n_max, salt):
    if len(df) <= n_max:
        return df.copy().reset_index(drop=True)
    # Deterministic SHA-256 ordering stratified to keep KMTNet-matched coverage well represented
    scores = [hashlib.sha256(f'{NAMESPACE}:{salt}:{s}'.encode()).hexdigest() for s in df.source_id.astype(str)]
    d = df.assign(_h=scores).sort_values('_h')
    return d.head(n_max).drop(columns=['_h']).reset_index(drop=True)


def _load_cfg(cfg_path=None):
    cfg = dict(D19.DEFAULT_CONFIG)
    if cfg_path:
        cfg.update(json.loads(Path(cfg_path).read_text()))
    return cfg


def build_draws_df(work_root, split_name, max_bwsb=120, max_sens=60):
    W = Path(work_root).resolve()
    ledger = pd.read_csv(W / '01_data/phase19/completeness_ledger.csv', dtype={'source_id': str, 'event': str})
    bwsb_all = ledger[ledger.bwsb_g18 & (~ledger.cohort.str.contains('OCVS', na=False)) & ledger.split.eq(split_name)].copy().reset_index(drop=True)
    ocvs_all = ledger[ledger.ocvs_eligible & ledger.split.eq(split_name)].copy().reset_index(drop=True)

    # Always include ALL VAL_SKY_GD BWSB cadences; sample EWS evenly across KMTNet vs OGLE-only
    gd = bwsb_all[bwsb_all.cohort.eq('VAL_SKY_GD')].copy()
    ews_kmt = bwsb_all[bwsb_all.cohort.eq('DISCOVERY_EWS') & (bwsb_all.kmt_n_streams > 0)].copy()
    ews_ok = bwsb_all[bwsb_all.cohort.eq('DISCOVERY_EWS') & (bwsb_all.kmt_n_streams == 0)].copy()
    n_rem = max(0, int(max_bwsb) - len(gd))
    n_kmt_take = min(len(ews_kmt), n_rem // 2 + 10)
    n_ok_take = min(len(ews_ok), max(0, n_rem - n_kmt_take))
    if n_kmt_take + n_ok_take < n_rem:
        n_kmt_take = min(len(ews_kmt), n_rem - n_ok_take)
    sel_bwsb = pd.concat([
        gd,
        _deterministic_pick(ews_kmt, n_kmt_take, f'{split_name}_kmt'),
        _deterministic_pick(ews_ok, n_ok_take, f'{split_name}_ok'),
    ], ignore_index=True).drop_duplicates('source_id').reset_index(drop=True)

    # Sensitivity-curve grid subsample (50% KMTNet-matched, 50% OGLE-only)
    sk = _deterministic_pick(sel_bwsb[sel_bwsb.kmt_n_streams > 0], max_sens // 2, f'{split_name}_sens_kmt')
    so = _deterministic_pick(sel_bwsb[sel_bwsb.kmt_n_streams == 0], max_sens - len(sk), f'{split_name}_sens_ok')
    sens_sids = set(pd.concat([sk, so]).source_id.astype(str))

    rows = []
    for rec in sel_bwsb.to_dict('records'):
        sid = str(rec['source_id'])
        jd = load_real_joint(W, rec, include_kmtnet=True)
        l, b = float(rec['glon']), float(rec['glat'])
        ga_span = float(jd.gaia_tmax - jd.gaia_tmin)
        ov_lo, ov_hi = _overlap_bounds(jd, margin_d=30.0)
        has_kmt = int(rec.get('kmt_n_streams', 0)) > 0
        meta = dict(
            source_id=sid, event=str(rec['event']), cohort=str(rec['cohort']),
            catalogue=str(rec['catalogue']), field=str(rec.get('field', '')),
            split=split_name, gaia_g_mag=float(rec['gaia_g_mag']),
            survey_mode='OGLE+KMTNet+Gaia' if has_kmt else 'OGLE+Gaia',
            gal_l=l, gal_b=b,
        )

        def add(trial, truth, suite, draw_regime, z=None):
            z = z or {}
            rows.append(dict(**meta, trial=trial, truth=truth, suite=suite, draw_regime=draw_regime, **z))

        # 1. Untouched real observation
        if rec['cohort'] == 'VAL_SKY_GD':
            add('observed', 'observed', 'real_gd', 'real')
        # 2. All-prior Galactic draws inside full Gaia span (direct Phase 18 comparison!)
        for k in (4, 5, 6):
            z = _physical_draw(_rng(sid, f'gp_all_{k}'), jd, rec, k, l, b, jd.gaia_tmin, jd.gaia_tmax, max_te=None)
            reg = 'in_overlap' if (ov_lo <= z['true_t0'] <= ov_hi and z['true_tE'] <= 0.5 * ga_span) else 'gaia_span_edge_or_long'
            add(f'r{k}_ellis', 'ellis', 'signal_all_prior', reg, z)
            add(f'r{k}_point', 'point', 'canonical_all_prior', reg, z)
        # 3. Guaranteed-overlap physical draws (decouples geometric sky-window misses from detector efficiency!)
        for k in (4, 5, 6):
            z = _physical_draw(_rng(sid, f'gp_ov_{k}'), jd, rec, k, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
            add(f'ov{k}_ellis', 'ellis', 'signal_in_overlap', 'in_overlap', z)
            add(f'ov{k}_point', 'point', 'canonical_in_overlap', 'in_overlap', z)
        # 4. Adversarial negative controls
        _add_adv_draws(add, sid, jd, rec, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
        # 5. Structured sensitivity-curve grid (clean Ellis wormholes across tE, |u0|, thetaE)
        if sid in sens_sids:
            u_s = _rng(sid, 'sens_grid')
            # 12 stratified grid draws per selected cadence covering full (tE, u0, thetaE) space
            for g_i in range(len(SENS_GRID_TE)):
                te_v = SENS_GRID_TE[g_i]
                u0_v = SENS_GRID_U0[int(u_s.integers(0, len(SENS_GRID_U0)))]
                th_v = SENS_GRID_THETA[int(u_s.integers(0, len(SENS_GRID_THETA)))]
                add(f'sens_te_{int(te_v)}_a', 'ellis', 'sensitivity_grid', 'in_overlap', dict(
                    true_t0=float(u_s.uniform(ov_lo, ov_hi)), true_tE=float(te_v),
                    true_u0=float(u_s.choice([-1.0, 1.0]) * u0_v),
                    true_phi=float(u_s.uniform(-np.pi, np.pi)),
                    true_piE=float(u_s.uniform(0.02, 0.4)),
                    true_thetaE=float(th_v),
                    true_frac_I=float(u_s.uniform(0.4, 1.0)),
                    true_frac_K=float(u_s.uniform(0.4, 1.0)),
                    true_frac_G=float(u_s.uniform(0.4, 1.0)),
                ))
            for u0_v in SENS_GRID_U0:
                th_v = SENS_GRID_THETA[int(u_s.integers(0, len(SENS_GRID_THETA)))]
                te_v = float(np.exp(u_s.uniform(np.log(40.0), np.log(350.0))))
                add(f'sens_u0_{int(round(u0_v * 100)):03d}', 'ellis', 'sensitivity_grid', 'in_overlap', dict(
                    true_t0=float(u_s.uniform(ov_lo, ov_hi)), true_tE=te_v,
                    true_u0=float(u_s.choice([-1.0, 1.0]) * u0_v),
                    true_phi=float(u_s.uniform(-np.pi, np.pi)),
                    true_piE=float(u_s.uniform(0.02, 0.4)),
                    true_thetaE=float(th_v),
                    true_frac_I=float(u_s.uniform(0.4, 1.0)),
                    true_frac_K=float(u_s.uniform(0.4, 1.0)),
                    true_frac_G=float(u_s.uniform(0.4, 1.0)),
                ))
            # High-visibility benchmark anchor (guaranteed strong Ellis across tE=120, u0=0.35, thetaE=4.0/10.0)
            for th_b in (4.0, 10.0):
                add(f'sens_bench_th{int(th_b)}', 'ellis', 'sensitivity_benchmark', 'in_overlap', dict(
                    true_t0=float(u_s.uniform(ov_lo, ov_hi)), true_tE=120.0,
                    true_u0=float(u_s.choice([-1.0, 1.0]) * 0.35),
                    true_phi=float(u_s.uniform(-np.pi, np.pi)),
                    true_piE=float(u_s.uniform(0.05, 0.25)),
                    true_thetaE=float(th_b),
                    true_frac_I=float(u_s.uniform(0.6, 1.0)),
                    true_frac_K=float(u_s.uniform(0.6, 1.0)),
                    true_frac_G=float(u_s.uniform(0.6, 1.0)),
                ))

    # 6. Untouched real OCVS negative controls
    for rec in ocvs_all.to_dict('records'):
        rows.append(dict(
            source_id=str(rec['source_id']), event=str(rec['event']),
            cohort=str(rec['cohort']), catalogue=str(rec['catalogue']),
            field=str(rec.get('field', '')), split=split_name,
            gaia_g_mag=float(rec.get('gaia_g_mag', np.nan)),
            survey_mode='OGLE+Gaia',
            gal_l=float(rec['glon']), gal_b=float(rec['glat']),
            trial='observed', truth='observed',
            suite='real_fresh_ocvs' if rec.get('source_origin') == 'phase19_fresh_ocvs' else 'real_ocvs',
            draw_regime='real',
        ))

    draws = pd.DataFrame(rows)
    assert not draws.duplicated(['source_id', 'trial']).any()
    return draws, sel_bwsb, ocvs_all, ledger


def _eval_source_worker(args):
    work_dir, sid, recs, dchi2_min, cfg, out_dir_str, save_npz, save_ev = args
    W = Path(work_dir).resolve()
    O = Path(out_dir_str)
    shard = O / 'shards' / f'{sid}.csv'
    shard.parent.mkdir(parents=True, exist_ok=True)
    if shard.exists():
        return pd.read_csv(shard, dtype={'source_id': str, 'trial': str}).to_dict('records')
    jd = load_real_joint(W, recs[0], include_kmtnet=True)
    has_syn = any(r['truth'] != 'observed' for r in recs)
    bg = _background_for_injection(jd) if has_syn else None
    inj_dir = O / 'injections'
    if save_npz:
        inj_dir.mkdir(parents=True, exist_ok=True)
    out = []
    for r in recs:
        trial = str(r['trial'])
        syn = _synthesize_trial(jd, bg, r)
        if save_npz:
            npz_path = inj_dir / f'{sid}_{trial}.npz'
            pack = dict(wa=syn['wa'], al_shift=syn['al_shift'])
            for s in jd.streams:
                sk = _safe_key(s.name)
                pack[f'ratio_{sk}'] = syn['ratios'][s.name]
                pack[f'f_{sk}'] = syn['fluxes'][s.name]
                if r['truth'] != 'observed':
                    pack[f'f_bg_{sk}'] = bg['f_bg'][s.name]
                    pack[f'base_{sk}'] = np.array(bg['base'][s.name], dtype=float)
            if r['truth'] != 'observed':
                pack['wa_bg'] = bg['wa_bg']
            pack['stream_names'] = np.array([s.name for s in jd.streams])
            np.savez_compressed(npz_path, **pack)
        jd_run = jd if r['truth'] == 'observed' else _apply_synthetic_to_jd(jd, syn)
        ev_dir = (O / 'evidence' / f'{sid}_{trial}') if save_ev else None
        res = D19.screen_joint(jd_run, delta_chi2_min=dchi2_min, cfg=cfg, evidence_dir=ev_dir)
        out.append({
            'source_id': sid, 'event': str(r['event']), 'cohort': str(r['cohort']),
            'catalogue': str(r['catalogue']), 'field': str(r.get('field', '')),
            'split': str(r.get('split', '')), 'survey_mode': str(r.get('survey_mode', '')),
            'gaia_g_mag': float(r.get('gaia_g_mag', np.nan)),
            'trial': trial, 'truth': str(r['truth']), 'suite': str(r['suite']),
            'draw_regime': str(r.get('draw_regime', '')),
            'true_t0': float(r.get('true_t0', np.nan)), 'true_tE': float(r.get('true_tE', np.nan)),
            'true_u0': float(r.get('true_u0', np.nan)), 'true_thetaE': float(r.get('true_thetaE', np.nan)),
            'true_piE': float(r.get('true_piE', np.nan)),
            'true_frac_I': float(r.get('true_frac_I', np.nan)),
            'true_frac_K': float(r.get('true_frac_K', np.nan)),
            'true_frac_G': float(r.get('true_frac_G', np.nan)),
            **{k: v for k, v in res.items() if k not in ('source_id', 'event')},
        })
    atomic_csv(pd.DataFrame(out), shard)
    return out


def run_dev(work_dir, cfg_path=None, tag='dev_run', workers=4, max_bwsb=40, max_sens=20):
    W = Path(work_dir).resolve()
    O = W / '03_validation/phase19/dev' / tag
    O.mkdir(parents=True, exist_ok=True)
    cfg = _load_cfg(cfg_path)
    # Strictly restrict DEV runs to split == 'DEV' (never touch BLIND or fresh OCVS!)
    draws, sel_bwsb, ocvs_dev, ledger = build_draws_df(W, 'DEV', max_bwsb=max_bwsb, max_sens=max_sens)
    assert draws.split.eq('DEV').all(), 'DEV leakage detected!'
    assert not draws.suite.eq('real_fresh_ocvs').any(), 'Fresh OCVS leaked into DEV!'
    n_micro_bwsb = int((ledger.bwsb_g18 & ~ledger.cohort.str.contains('OCVS', na=False)).sum())
    dchi2_min = D19.compute_fwer_threshold(n_micro_bwsb, alpha=float(cfg['fwer_alpha']), floor=float(cfg['fwer_floor']))
    atomic_csv(draws, O / 'dev_draws.csv')
    (O / 'dev_config.json').write_text(json.dumps(cfg, indent=2) + '\n')
    groups = [(str(W), sid, g.to_dict('records'), dchi2_min, cfg, str(O), False, True) for sid, g in draws.groupby('source_id', sort=True)]
    print(f'DEV [{tag}] running {len(groups)} sources ({len(draws)} trials), dchi2_min={dchi2_min:.3f}', flush=True)
    rows = []
    t0 = time.time()
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        for k, res in enumerate(ex.map(_eval_source_worker, groups), 1):
            rows.extend(res)
            if k % 10 == 0 or k == len(groups):
                df = pd.DataFrame(rows)
                atomic_csv(df, O / 'dev_scores.csv')
                print(f'  DEV {k}/{len(groups)} ({len(df)} trials) cand={int(df.candidate.sum())} err={int(df.status.ne("evaluated").sum())} {time.time()-t0:.1f}s', flush=True)
    df = pd.DataFrame(rows)
    atomic_csv(df, O / 'dev_scores.csv')
    summary = {}
    for sname, g in df.groupby('suite'):
        summary[sname] = dict(
            n=int(len(g)),
            cand=int(g.candidate.sum()),
            rate=float(g.candidate.mean()),
            err=int(g.status.ne('evaluated').sum()),
            top_rejects=g.reject_stage.value_counts().head(5).to_dict(),
        )
    (O / 'dev_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('DEV SUMMARY:', json.dumps(summary, indent=2), flush=True)


def build_lock(work_dir, max_bwsb=120, max_sens=60):
    W = Path(work_dir).resolve()
    V = W / '03_validation/phase19/blind'
    V.mkdir(parents=True, exist_ok=True)
    if (V / 'LOCK.sha256').exists():
        raise ValueError('Phase 19 LOCK.sha256 already exists; refusing to overwrite!')
    cfg_file = ROOT / '03_validation/phase19/phase19_config.json'
    proto_file = ROOT / '03_validation/phase19/PROTOCOL.md'
    if not cfg_file.exists() or not proto_file.exists():
        raise FileNotFoundError('Write 03_validation/phase19/PROTOCOL.md and phase19_config.json before locking!')
    cfg = _load_cfg(cfg_file)
    draws, sel_bwsb, ocvs_blind, ledger = build_draws_df(W, 'BLIND', max_bwsb=max_bwsb, max_sens=max_sens)
    assert draws.split.eq('BLIND').all(), 'BLIND draw split violation!'
    micro_all = ledger[ledger.status.eq('ok') & ~ledger.cohort.str.contains('OCVS', na=False)].copy()
    micro_bwsb = micro_all[micro_all.bwsb_g18].copy().reset_index(drop=True)
    micro_g185 = micro_all[micro_all.bwsb_g185].copy().reset_index(drop=True)
    dchi2_fwer = D19.compute_fwer_threshold(len(micro_bwsb), alpha=float(cfg['fwer_alpha']), floor=float(cfg['fwer_floor']))
    dchi2_fwer_g185 = D19.compute_fwer_threshold(len(micro_g185), alpha=float(cfg['fwer_alpha']), floor=float(cfg['fwer_floor']))

    atomic_csv(sel_bwsb, V / 'blind_bwsb_cadences.csv')
    atomic_csv(ocvs_blind, V / 'blind_ocvs_cadences.csv')
    atomic_csv(micro_bwsb, V / 'discovery_bwsb_g18_cadences.csv')
    atomic_csv(micro_g185, V / 'discovery_bwsb_g185_cadences.csv')
    atomic_csv(draws, V / 'draws.csv')

    meta = dict(
        namespace=NAMESPACE,
        blind_bwsb_sources=int(len(sel_bwsb)),
        blind_bwsb_with_kmtnet=int((sel_bwsb.kmt_n_streams > 0).sum()),
        blind_ocvs_sources=int(len(ocvs_blind)),
        blind_fresh_ocvs_sources=int(ocvs_blind.source_origin.eq('phase19_fresh_ocvs').sum()),
        discovery_bwsb_g18_sources=int(len(micro_bwsb)),
        discovery_bwsb_g185_sources=int(len(micro_g185)),
        fwer_alpha=float(cfg['fwer_alpha']),
        delta_chi2_fwer_bwsb_g18=float(dchi2_fwer),
        delta_chi2_fwer_bwsb_g185=float(dchi2_fwer_g185),
        delta_chi2_min_locked=float(max(dchi2_fwer, dchi2_fwer_g185)),
        trials_total=int(len(draws)),
        draws_by_suite=draws.suite.value_counts().to_dict(),
        draws_sha256=sha(V / 'draws.csv'),
        config_sha256=sha(cfg_file),
    )
    (V / 'lock_meta.json').write_text(json.dumps(meta, indent=2) + '\n')

    lines = [f'{sha(ROOT / p)}  repo:{p}\n' for p in LOCKED_CODE]
    for rel in [
        '01_data/phase19/completeness_ledger.csv',
        '03_validation/phase19/acquisition/completeness_summary.json',
        '03_validation/phase19/acquisition/moa_access_audit.json',
        '03_validation/phase19/acquisition/rubin_coverage_audit.json',
        '03_validation/phase19/acquisition/kmtnet_ogle_xcal.csv',
        '03_validation/phase19/blind/blind_bwsb_cadences.csv',
        '03_validation/phase19/blind/blind_ocvs_cadences.csv',
        '03_validation/phase19/blind/discovery_bwsb_g18_cadences.csv',
        '03_validation/phase19/blind/discovery_bwsb_g185_cadences.csv',
        '03_validation/phase19/blind/draws.csv',
        '03_validation/phase19/blind/lock_meta.json',
    ]:
        tp = W / rel
        if tp.exists():
            lines.append(f'{sha(tp)}  work:{rel}\n')
    (V / 'LOCK.sha256').write_text(''.join(lines))
    print('P19 LOCKED:', json.dumps(meta, indent=2), flush=True)


def verify_lock(work_dir, lock_dir=None):
    W = Path(work_dir).resolve()
    V = Path(lock_dir).resolve() if lock_dir else (W / '03_validation/phase19/blind')
    for ln in (V / 'LOCK.sha256').read_text().splitlines():
        h, ref = ln.split(maxsplit=1)
        kind, rel = ref.split(':', 1)
        target = (ROOT if kind == 'repo' else W) / rel
        if sha(target) != h:
            raise AssertionError(f'LOCK MISMATCH: {ref}')


def run_val(work_dir, workers=4, lock_dir=None):
    W = Path(work_dir).resolve()
    V = Path(lock_dir).resolve() if lock_dir else (W / '03_validation/phase19/blind')
    verify_lock(W, V)
    cfg = _load_cfg(ROOT / '03_validation/phase19/phase19_config.json')
    meta = json.loads((V / 'lock_meta.json').read_text())
    dchi2_min = float(meta['delta_chi2_min_locked'])
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    groups = [(str(W), sid, g.to_dict('records'), dchi2_min, cfg, str(V), True, True) for sid, g in draws.groupby('source_id', sort=True)]
    print(f'BLIND VAL running {len(groups)} sources ({len(draws)} trials), dchi2_min={dchi2_min:.3f}', flush=True)
    all_rows = []
    t0 = time.time()
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        for k, res in enumerate(ex.map(_eval_source_worker, groups), 1):
            all_rows.extend(res)
            if k % 10 == 0 or k == len(groups):
                df = pd.DataFrame(all_rows)
                atomic_csv(df, V / 'val_scores.csv')
                print(f'  VAL {k}/{len(groups)} ({len(df)} trials) cand={int(df.candidate.sum())} err={int(df.status.ne("evaluated").sum())} {time.time()-t0:.1f}s', flush=True)
    atomic_csv(pd.DataFrame(all_rows), V / 'val_scores.csv')
    print('BLIND VAL DONE:', len(all_rows), flush=True)


def _disc_worker(args):
    work_dir, rec, dchi2_min, cfg, out_dir_str = args
    W = Path(work_dir).resolve()
    O = Path(out_dir_str)
    sid = str(rec['source_id'])
    shard = O / 'shards' / f'{sid}.csv'
    shard.parent.mkdir(parents=True, exist_ok=True)
    if shard.exists():
        return pd.read_csv(shard, dtype={'source_id': str}).to_dict('records')
    jd = load_real_joint(W, rec, include_kmtnet=True)
    ev_dir = O / 'evidence' / sid
    res = D19.screen_joint(jd, delta_chi2_min=dchi2_min, cfg=cfg, evidence_dir=ev_dir)
    row = {
        'source_id': sid, 'event': str(rec['event']), 'cohort': str(rec['cohort']),
        'catalogue': str(rec['catalogue']), 'field': str(rec.get('field', '')),
        'split': str(rec.get('split', '')),
        'bwsb_g18': bool(rec.get('bwsb_g18', False)),
        'bwsb_g185': bool(rec.get('bwsb_g185', False)),
        'survey_mode': 'OGLE+KMTNet+Gaia' if int(rec.get('kmt_n_streams', 0)) > 0 else 'OGLE+Gaia',
        'kmt_event': str(rec.get('kmt_event', '')),
        'kmt_n_streams': int(rec.get('kmt_n_streams', 0)),
        'ra': float(rec['ra']), 'dec': float(rec['dec']),
        'glon': float(rec['glon']), 'glat': float(rec['glat']),
        'gaia_g_mag': float(rec.get('gaia_g_mag', np.nan)),
        'gaia_ruwe': float(rec.get('gaia_ruwe', np.nan)),
        'gaia_bp_rp': float(rec.get('gaia_bp_rp', np.nan)),
        'in_gaia_vari_microlensing': bool(rec.get('in_gaia_vari_microlensing', False)),
        **{k: v for k, v in res.items() if k not in ('source_id', 'event')},
    }
    atomic_csv(pd.DataFrame([row]), shard)
    return [row]


def run_discovery(work_dir, workers=4, lock_dir=None):
    W = Path(work_dir).resolve()
    V = Path(lock_dir).resolve() if lock_dir else (W / '03_validation/phase19/blind')
    verify_lock(W, V)
    O = W / '03_validation/phase19/discovery'
    O.mkdir(parents=True, exist_ok=True)
    cfg = _load_cfg(ROOT / '03_validation/phase19/phase19_config.json')
    meta = json.loads((V / 'lock_meta.json').read_text())
    dchi2_min = float(meta['delta_chi2_min_locked'])
    disc = pd.read_csv(V / 'discovery_bwsb_g185_cadences.csv', dtype={'source_id': str, 'event': str})
    jobs = [(str(W), r, dchi2_min, cfg, str(O)) for r in disc.to_dict('records')]
    print(f'DISCOVERY running {len(jobs)} real events (G<=18.5; primary BWSB G<=18 marked), dchi2_min={dchi2_min:.3f}', flush=True)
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


def run_audit(work_dir, lock_dir=None):
    W = Path(work_dir).resolve()
    V = Path(lock_dir).resolve() if lock_dir else (W / '03_validation/phase19/blind')
    verify_lock(W, V)
    cfg = _load_cfg(ROOT / '03_validation/phase19/phase19_config.json')
    O = W / '03_validation/phase19/discovery'
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    n_ok = 0
    n_missing = 0
    max_err = 0.0
    for sid, g in draws.groupby('source_id', sort=True):
        recs = g.to_dict('records')
        jd = load_real_joint(W, recs[0], include_kmtnet=True)
        bg = None
        for r in recs:
            p = V / 'injections' / f'{sid}_{r["trial"]}.npz'
            if not p.exists():
                n_missing += 1
                continue
            with np.load(p, allow_pickle=False) as z:
                assert np.isfinite(z['wa']).all(), f'nonfinite wa in {p}'
                if 'stream_names' in z.files:
                    assert list(z['stream_names'].astype(str)) == [s.name for s in jd.streams], f'stream mismatch in {p}'
                if r['truth'] == 'observed':
                    np.testing.assert_allclose(z['wa'], jd.wa, rtol=1e-8, atol=1e-8)
                    for s in jd.streams:
                        sk = _safe_key(s.name)
                        np.testing.assert_allclose(z[f'f_{sk}'], s.f, rtol=1e-8, atol=1e-8)
                else:
                    f_bg = {s.name: z[f'f_bg_{_safe_key(s.name)}'] for s in jd.streams}
                    base = {s.name: float(z[f'base_{_safe_key(s.name)}']) for s in jd.streams}
                    bg_r = dict(f_bg=f_bg, base=base, wa_bg=z['wa_bg'])
                    syn = _synthesize_trial(jd, bg_r, r)
                    err_wa = float(np.max(np.abs(z['wa'] - syn['wa'])))
                    err_sh = float(np.max(np.abs(z['al_shift'] - syn['al_shift'])))
                    max_err = max(max_err, err_wa, err_sh)
                    np.testing.assert_allclose(z['wa'], syn['wa'], rtol=1e-8, atol=1e-8)
                    np.testing.assert_allclose(z['al_shift'], syn['al_shift'], rtol=1e-8, atol=1e-8)
                    for s in jd.streams:
                        sk = _safe_key(s.name)
                        er_r = float(np.max(np.abs(z[f'ratio_{sk}'] - syn['ratios'][s.name])))
                        er_f = float(np.max(np.abs(z[f'f_{sk}'] - syn['fluxes'][s.name])))
                        max_err = max(max_err, er_r, er_f)
                        np.testing.assert_allclose(z[f'ratio_{sk}'], syn['ratios'][s.name], rtol=1e-8, atol=1e-8)
                        np.testing.assert_allclose(z[f'f_{sk}'], syn['fluxes'][s.name], rtol=1e-8, atol=1e-8)
            n_ok += 1
    cv_files = sorted((V / 'evidence').rglob('p19_cv_predictions.csv')) if (V / 'evidence').exists() else []
    if O.exists() and (O / 'evidence').exists():
        cv_files += sorted((O / 'evidence').rglob('p19_cv_predictions.csv'))
    cv_ok = 0
    cv_mode = str(cfg.get('cv_mode', 'bimodal'))
    for cp in cv_files:
        tab = pd.read_csv(cp, dtype={'transit_id': str})
        D19.score_cv_tab(tab, eps=float(cfg['cv_eps']), mode=cv_mode)
        cv_ok += 1
    audit = dict(
        lock_verified=True,
        draws=int(len(draws)),
        arrays_reconstructed=int(n_ok),
        missing_arrays=int(n_missing),
        max_abs_err=float(max_err),
        cv_tables_verified=int(cv_ok),
        cv_mode=cv_mode,
    )
    (W / '03_validation/phase19/audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print('P19 AUDIT:', json.dumps(audit), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', required=True, choices=['dev', 'lock', 'val', 'discovery', 'audit'])
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--lock-dir', default=None)
    ap.add_argument('--config', default=None)
    ap.add_argument('--tag', default='dev_run')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--max-bwsb', type=int, default=120)
    ap.add_argument('--max-sens', type=int, default=60)
    args = ap.parse_args()
    if args.mode == 'dev':
        run_dev(args.work_dir, cfg_path=args.config, tag=args.tag, workers=args.workers, max_bwsb=args.max_bwsb, max_sens=args.max_sens)
    elif args.mode == 'lock':
        build_lock(args.work_dir, max_bwsb=args.max_bwsb, max_sens=args.max_sens)
    elif args.mode == 'val':
        run_val(args.work_dir, workers=args.workers, lock_dir=args.lock_dir)
    elif args.mode == 'discovery':
        run_discovery(args.work_dir, workers=args.workers, lock_dir=args.lock_dir)
    else:
        run_audit(args.work_dir, lock_dir=args.lock_dir)


if __name__ == '__main__':
    main()
