"""Phase 21 runner: DEV calibration/ablation, hash-locked fresh blind validation,
explicit null, original-64 comparability benchmark, conditional discovery run, and audit.

Strictly excludes BOTH Phase 19's 60 blind cadences AND Phase 20's 48 blind cadences
from Phase 21's fresh untouched BLIND-split validation pool (308 remaining sources).
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
from pathlib import Path
import time
import warnings
import numpy as np
import pandas as pd

import phase14_calibrate as P14
import phase19_blind as B19
import phase21_detector as D21
import phase21_models as M21

ROOT = Path(__file__).resolve().parents[1]
NAMESPACE_P21 = 'phase21-fresh-blind-20261229-v3'
warnings.filterwarnings('ignore', category=RuntimeWarning)

LOCKED_CODE_P21 = [
    '03_validation/phase21/PREREGISTRATION.md',
    '03_validation/phase21/phase21_config.json',
    '02_code/lens.py',
    '02_code/dev_fit.py',
    '02_code/prepare.py',
    '02_code/phase16_identifiability.py',
    '02_code/phase18_ephem.py',
    '02_code/phase19_ephem.py',
    '02_code/phase19_models.py',
    '02_code/phase19_blind.py',
    '02_code/phase20_models.py',
    '02_code/phase20_detector.py',
    '02_code/phase21_models.py',
    '02_code/phase21_detector.py',
    '02_code/phase21_runner.py',
]

SENS_GRID_TE = [15.0, 30.0, 60.0, 120.0, 240.0, 480.0, 900.0]
SENS_GRID_U0 = [0.15, 0.35, 0.60, 0.90, 1.20]
SENS_GRID_THETA = [0.5, 1.5, 4.0, 10.0]


def _rng_p21(sid, key):
    h = hashlib.sha256(f'{NAMESPACE_P21}:{sid}:{key}'.encode()).digest()[:8]
    return np.random.default_rng(int.from_bytes(h, 'big'))


def _load_cfg(cfg_path=None):
    cfg = dict(D21.DEFAULT_CONFIG_V3)
    if cfg_path:
        cfg.update(json.loads(Path(cfg_path).read_text()))
    return cfg


def _pick_det(df, n_max, salt):
    if len(df) <= n_max:
        return df.copy().reset_index(drop=True)
    scores = [hashlib.sha256(f'{NAMESPACE_P21}:{salt}:{s}'.encode()).hexdigest() for s in df.source_id.astype(str)]
    return df.assign(_h=scores).sort_values('_h').head(n_max).drop(columns=['_h']).reset_index(drop=True)


def _synth_p21_trial(jd, bg, r):
    truth = str(r['truth'])
    if truth == 'pure_null_bg':
        return dict(
            ratios={s.name: np.ones_like(s.f) for s in jd.streams},
            fluxes={s.name: bg['f_bg'][s.name].copy() for s in jd.streams},
            al_shift=np.zeros_like(jd.wa),
            wa=bg['wa_bg'].copy(),
        )
    if truth == 'pure_null_white':
        u = _rng_p21(str(r['source_id']), f"wn_{r['trial']}")
        fluxes = {}
        for s in jd.streams:
            med = float(bg['base'][s.name])
            fluxes[s.name] = med + u.normal(0.0, s.sf)
        pos0 = np.linalg.lstsq(jd.Xw, bg['wa_bg'] / jd.swa, rcond=None)[0]
        wa = jd.X @ pos0 + u.normal(0.0, jd.swa)
        return dict(
            ratios={s.name: np.ones_like(s.f) for s in jd.streams},
            fluxes=fluxes,
            al_shift=np.zeros_like(jd.wa),
            wa=wa,
        )
    return B19._synthesize_trial(jd, bg, r)


def build_p21_draws(work_dir, p20_lock_dir='/home/antigravity/ellis_p20_work/blind', max_fresh=64):
    W = Path(work_dir).resolve()
    led = pd.read_csv(W / '01_data/phase19/completeness_ledger.csv', dtype={'source_id': str, 'event': str})
    p19_blind = pd.read_csv(W / '03_validation/phase19/blind/blind_bwsb_cadences.csv', dtype={'source_id': str})
    p19_draws = pd.read_csv(W / '03_validation/phase19/blind/draws.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    p19_ocvs = pd.read_csv(W / '03_validation/phase19/blind/blind_ocvs_cadences.csv', dtype={'source_id': str, 'event': str})
    p20_fresh = pd.read_csv(Path(p20_lock_dir) / 'fresh_blind_cadences.csv', dtype={'source_id': str})

    used_prev = set(p19_blind.source_id.astype(str)) | set(p20_fresh.source_id.astype(str))
    untouched = led[
        led.bwsb_g18
        & ~led.cohort.str.contains('OCVS', na=False)
        & led.split.eq('BLIND')
        & ~led.source_id.isin(used_prev)
    ].copy().reset_index(drop=True)
    sk = _pick_det(untouched[untouched.kmt_n_streams > 0], max_fresh // 2, 'fresh_kmt')
    so = _pick_det(untouched[untouched.kmt_n_streams == 0], max_fresh - len(sk), 'fresh_ogle')
    fresh_df = pd.concat([sk, so], ignore_index=True).reset_index(drop=True)
    assert len(set(fresh_df.source_id) & used_prev) == 0, 'Fresh P21 BLIND overlaps P19/P20!'

    rows = []
    for rec in fresh_df.to_dict('records'):
        sid = str(rec['source_id'])
        jd = B19.load_real_joint(W, rec, include_kmtnet=True)
        l, b = float(rec['glon']), float(rec['glat'])
        ga_span = float(jd.gaia_tmax - jd.gaia_tmin)
        ov_lo, ov_hi = B19._overlap_bounds(jd, margin_d=30.0)
        has_kmt = int(rec.get('kmt_n_streams', 0)) > 0
        meta = dict(
            source_id=sid, event=str(rec['event']), cohort=str(rec['cohort']),
            catalogue=str(rec['catalogue']), field=str(rec.get('field', '')),
            split='BLIND_FRESH_P21', gaia_g_mag=float(rec['gaia_g_mag']),
            survey_mode='OGLE+KMTNet+Gaia' if has_kmt else 'OGLE+Gaia',
            gal_l=l, gal_b=b,
        )

        def add(trial, truth, suite, draw_regime, z=None):
            z = z or {}
            rows.append(dict(**meta, trial=trial, truth=truth, suite=suite, draw_regime=draw_regime, **z))

        # (a1) Fresh benchmark (2/source)
        u_s = _rng_p21(sid, 'fresh_bench')
        for th_b in (4.0, 10.0):
            add(f'p21_bench_th{int(th_b)}', 'ellis', 'fresh_benchmark', 'in_overlap', dict(
                true_t0=float(u_s.uniform(ov_lo, ov_hi)), true_tE=120.0,
                true_u0=float(u_s.choice([-1.0, 1.0]) * 0.35),
                true_phi=float(u_s.uniform(-np.pi, np.pi)),
                true_piE=float(u_s.uniform(0.05, 0.25)),
                true_thetaE=float(th_b),
                true_frac_I=float(u_s.uniform(0.6, 1.0)),
                true_frac_K=float(u_s.uniform(0.6, 1.0)),
                true_frac_G=float(u_s.uniform(0.6, 1.0)),
            ))

        # (a2) Fresh sensitivity grid (4/source)
        u_g = _rng_p21(sid, 'fresh_grid')
        for g_i in range(4):
            te_v = SENS_GRID_TE[int(u_g.integers(0, len(SENS_GRID_TE)))]
            u0_v = SENS_GRID_U0[int(u_g.integers(0, len(SENS_GRID_U0)))]
            th_v = SENS_GRID_THETA[int(u_g.integers(0, len(SENS_GRID_THETA)))]
            add(f'p21_grid_{g_i}', 'ellis', 'fresh_sensitivity_grid', 'in_overlap', dict(
                true_t0=float(u_g.uniform(ov_lo, ov_hi)), true_tE=float(te_v),
                true_u0=float(u_g.choice([-1.0, 1.0]) * u0_v),
                true_phi=float(u_g.uniform(-np.pi, np.pi)),
                true_piE=float(u_g.uniform(0.02, 0.40)),
                true_thetaE=float(th_v),
                true_frac_I=float(u_g.uniform(0.4, 1.0)),
                true_frac_K=float(u_g.uniform(0.4, 1.0)),
                true_frac_G=float(u_g.uniform(0.4, 1.0)),
            ))

        # (a3) Fresh Galactic prior in_overlap (2/source) + matched canonical point-lens nulls
        for k in (5, 6):
            z = B19._physical_draw(_rng_p21(sid, f'p21_ov_{k}'), jd, rec, k, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
            add(f'p21_ov{k}_ellis', 'ellis', 'fresh_signal_in_overlap', 'in_overlap', z)
            add(f'p21_ov{k}_point', 'point', 'explicit_null_canonical', 'in_overlap', z)

        # (b) Explicit adversarial + pure nulls (10/source)
        for kind in ('quad_drift', 'cubic_drift', 'sin_spot'):
            u = _rng_p21(sid, f'adv_{kind}')
            z = B19._physical_draw(_rng_p21(sid, f'adv_{kind}_phys'), jd, rec, 4, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
            z['chrom_ratio'] = float(u.uniform(0.4, 1.8))
            if kind == 'quad_drift':
                z.update(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
            elif kind == 'cubic_drift':
                z.update(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.uniform(-0.02, 0.02)), drift_c3=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
            else:
                z.update(spot_amp=float(u.uniform(0.005, 0.03)), spot_period=float(np.exp(u.uniform(np.log(200.0), np.log(1800.0)))), spot_phase=float(u.uniform(0.0, 1.0)), spot_epoch=float(jd.gaia_tmin))
            add(f'p21_adv_{kind}', f'point_{kind}', 'explicit_null_adversarial', 'in_overlap', z)
        u = _rng_p21(sid, 'adv_high_piE')
        add('p21_adv_high_piE', 'point_high_piE', 'explicit_null_adversarial', 'in_overlap', dict(
            true_t0=float(u.uniform(ov_lo, ov_hi)), true_tE=float(u.uniform(7.0, 25.0)),
            true_u0=float(u.choice([-1.0, 1.0]) * u.uniform(0.3, 1.5)), true_phi=float(u.uniform(-np.pi, np.pi)),
            true_piE=float(u.uniform(1.0, 2.8)), true_thetaE=float(u.uniform(1.0, 20.0)),
            true_frac_I=float(u.uniform(0.3, 1.0)), true_frac_K=float(u.uniform(0.3, 1.0)), true_frac_G=float(u.uniform(0.3, 1.0)),
        ))
        u = _rng_p21(sid, 'adv_chrom')
        z = B19._physical_draw(_rng_p21(sid, 'adv_chrom_phys'), jd, rec, 5, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
        if u.random() < 0.5:
            z['true_frac_I'], z['true_frac_K'], z['true_frac_G'] = float(u.uniform(0.15, 0.4)), float(u.uniform(0.15, 0.4)), float(u.uniform(0.75, 1.0))
        else:
            z['true_frac_I'], z['true_frac_K'], z['true_frac_G'] = float(u.uniform(0.75, 1.0)), float(u.uniform(0.75, 1.0)), float(u.uniform(0.15, 0.4))
        add('p21_adv_chrom', 'point_chromatic_blend', 'explicit_null_adversarial', 'in_overlap', z)
        u = _rng_p21(sid, 'adv_binary')
        z = B19._physical_draw(_rng_p21(sid, 'adv_binary_phys'), jd, rec, 5, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
        z.update(
            comp2_t0=float(z['true_t0'] + u.choice([-1.0, 1.0]) * u.uniform(0.3, 1.5) * max(z['true_tE'], 15.0)),
            comp2_tE=float(max(7.0, z['true_tE'] * u.uniform(0.3, 1.2))), comp2_u0=float(u.uniform(0.15, 0.8)),
        )
        add('p21_adv_binary', 'binary_lens_proxy', 'explicit_null_adversarial', 'in_overlap', z)
        u = _rng_p21(sid, 'adv_eclipse')
        add('p21_adv_eclipse', 'eclipse_dip_flare', 'explicit_null_adversarial', 'in_overlap', dict(
            true_t0=float(u.uniform(ov_lo, ov_hi)), width_d=float(np.exp(u.uniform(np.log(15.0), np.log(200.0)))),
            bump_amp_I=float(u.uniform(0.1, 1.2)), dip_amp_I=float(u.uniform(0.02, 0.08)),
            bump_amp_G=float(u.uniform(0.1, 1.2)), dip_amp_G=float(u.uniform(0.02, 0.08)),
            al_lag=float(u.uniform(-0.8, 0.8)), al_east_mas=float(u.uniform(-5.0, 5.0)), al_north_mas=float(u.uniform(-5.0, 5.0)),
        ))
        u = _rng_p21(sid, 'adv_multivisit')
        add('p21_adv_multivisit', 'multivisit_confound', 'explicit_null_adversarial', 'in_overlap', dict(
            true_t0=float(u.uniform(ov_lo, ov_hi)), width_d=float(np.exp(u.uniform(np.log(15.0), np.log(200.0)))),
            bump_amp_I=float(u.uniform(0.1, 1.0)), bump_amp_G=float(u.uniform(0.1, 1.0)),
            n_bad_visits=int(u.integers(2, 5)), al_jitter_mas=float(u.uniform(0.5, 4.0)),
            visit_seed=int(u.integers(1, 2 ** 31 - 1)),
        ))
        add('p21_null_bg', 'pure_null_bg', 'explicit_null_pure', 'null')
        add('p21_null_white', 'pure_null_white', 'explicit_null_pure', 'null')

    # (b2) Real BLIND OCVS variable-star controls (all 219!)
    for rec in p19_ocvs.to_dict('records'):
        rows.append(dict(
            source_id=str(rec['source_id']), event=str(rec['event']),
            cohort=str(rec['cohort']), catalogue=str(rec['catalogue']),
            field=str(rec.get('field', '')), split='BLIND_OCVS',
            gaia_g_mag=float(rec.get('gaia_g_mag', np.nan)), survey_mode='OGLE+Gaia',
            gal_l=float(rec['glon']), gal_b=float(rec['glat']),
            trial='observed', truth='observed',
            suite='explicit_null_ocvs', draw_regime='real',
        ))

    # (c) Original 64 Phase 19 sensitivity_benchmark injections verbatim
    orig64 = p19_draws[p19_draws.suite.eq('sensitivity_benchmark')].copy()
    orig64['suite'] = 'orig_p19_benchmark_64'
    orig64['split'] = 'ORIG_P19_BLIND'
    draws_df = pd.concat([pd.DataFrame(rows), orig64], ignore_index=True)
    assert not draws_df.duplicated(['source_id', 'trial']).any()
    return draws_df, fresh_df, p19_ocvs, led


def _eval_worker(args):
    work_dir, sid, recs, dchi2_min, cfg, out_dir_str, save_npz, save_ev = args
    W = Path(work_dir).resolve()
    O = Path(out_dir_str)
    shard = O / 'shards' / f'{sid}.csv'
    shard.parent.mkdir(parents=True, exist_ok=True)
    if shard.exists():
        return pd.read_csv(shard, dtype={'source_id': str, 'trial': str}).to_dict('records')
    jd = B19.load_real_joint(W, recs[0], include_kmtnet=True)
    need_bg = any(r['truth'] != 'observed' and r['suite'] != 'orig_p19_benchmark_64' for r in recs)
    bg = B19._background_for_injection(jd) if need_bg else None
    p19_inj_dir = W / '03_validation/phase19/blind/injections'
    inj_dir = O / 'injections'
    if save_npz:
        inj_dir.mkdir(parents=True, exist_ok=True)

    out = []
    for r in recs:
        trial = str(r['trial'])
        if str(r['suite']) == 'orig_p19_benchmark_64':
            with np.load(p19_inj_dir / f'{sid}_{trial}.npz', allow_pickle=False) as z:
                pack = {k: z[k].copy() for k in z.files}
            syn = dict(
                ratios={s.name: pack[f'ratio_{B19._safe_key(s.name)}'] for s in jd.streams},
                fluxes={s.name: pack[f'f_{B19._safe_key(s.name)}'] for s in jd.streams},
                al_shift=pack['al_shift'],
                wa=pack['wa'],
            )
            bg_r = dict(
                f_bg={s.name: pack[f'f_bg_{B19._safe_key(s.name)}'] for s in jd.streams},
                base={s.name: float(pack[f'base_{B19._safe_key(s.name)}']) for s in jd.streams},
                wa_bg=pack['wa_bg'],
            )
        else:
            syn = _synth_p21_trial(jd, bg, r)
            bg_r = bg

        if save_npz:
            npz_path = inj_dir / f'{sid}_{trial}.npz'
            pack_out = dict(wa=syn['wa'], al_shift=syn['al_shift'])
            for s in jd.streams:
                sk = B19._safe_key(s.name)
                pack_out[f'ratio_{sk}'] = syn['ratios'][s.name]
                pack_out[f'f_{sk}'] = syn['fluxes'][s.name]
                if r['truth'] != 'observed':
                    pack_out[f'f_bg_{sk}'] = bg_r['f_bg'][s.name]
                    pack_out[f'base_{sk}'] = np.array(bg_r['base'][s.name], dtype=float)
            if r['truth'] != 'observed':
                pack_out['wa_bg'] = bg_r['wa_bg']
            pack_out['stream_names'] = np.array([s.name for s in jd.streams])
            np.savez_compressed(npz_path, **pack_out)

        jd_run = jd if r['truth'] == 'observed' else B19._apply_synthetic_to_jd(jd, syn)
        ev_dir = (O / 'evidence' / f'{sid}_{trial}') if save_ev else None
        res = D21.screen_joint_v3(jd_run, delta_chi2_min=dchi2_min, cfg=cfg, evidence_dir=ev_dir)
        out.append({
            'source_id': sid, 'event': str(r['event']), 'cohort': str(r['cohort']),
            'catalogue': str(r['catalogue']), 'field': str(r.get('field', '')),
            'split': str(r.get('split', '')), 'survey_mode': str(r.get('survey_mode', '')),
            'gaia_g_mag': float(r.get('gaia_g_mag', np.nan)),
            'trial': trial, 'truth': str(r['truth']), 'suite': str(r['suite']),
            'draw_regime': str(r.get('draw_regime', '')),
            'true_t0': float(r.get('true_t0', np.nan)), 'true_tE': float(r.get('true_tE', np.nan)),
            'true_u0': float(r.get('true_u0', np.nan)), 'true_thetaE': float(r.get('true_thetaE', np.nan)),
            'true_piE': float(r.get('true_piE', np.nan)), 'true_phi': float(r.get('true_phi', np.nan)),
            'true_frac_I': float(r.get('true_frac_I', np.nan)),
            'true_frac_K': float(r.get('true_frac_K', np.nan)),
            'true_frac_G': float(r.get('true_frac_G', np.nan)),
            **{k: v for k, v in res.items() if k not in ('source_id', 'event')},
        })
    P14.atomic_csv(pd.DataFrame(out), shard)
    return out


def _run_sharded_pool(pending_groups, worker_fn, out_csv, existing_rows, label, workers=4, max_wall_s=3600.0, log_every=5):
    rows = list(existing_rows)
    t0 = time.time()
    n_done_new = 0
    if not pending_groups:
        df = pd.DataFrame(rows)
        P14.atomic_csv(df, out_csv)
        print(f'{label}: ALL ALREADY COMPLETE ({len(df)} trials)', flush=True)
        return df, True
    it = iter(pending_groups)
    in_flight = {}
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        for _ in range(min(workers, len(pending_groups))):
            gr = next(it, None)
            if gr is not None:
                in_flight[ex.submit(worker_fn, gr)] = True
        while in_flight:
            done, _ = cf.wait(in_flight.keys(), return_when=cf.FIRST_COMPLETED)
            for fu in done:
                in_flight.pop(fu)
                rows.extend(fu.result())
                n_done_new += 1
                if n_done_new % log_every == 0 or (len(in_flight) == 0):
                    df = pd.DataFrame(rows)
                    P14.atomic_csv(df, out_csv)
                    print(f'  {label} +{n_done_new}/{len(pending_groups)} (total_rows={len(df)}) cand={int(df.candidate.sum())} err={int(df.status.ne("evaluated").sum())} {time.time()-t0:.1f}s', flush=True)
            if (time.time() - t0) < float(max_wall_s):
                while len(in_flight) < workers:
                    gr = next(it, None)
                    if gr is None:
                        break
                    in_flight[ex.submit(worker_fn, gr)] = True
    complete = (n_done_new == len(pending_groups))
    df = pd.DataFrame(rows)
    P14.atomic_csv(df, out_csv)
    if not complete:
        print(f'  {label} PAUSED cleanly at {time.time()-t0:.1f}s ({len(pending_groups)-n_done_new} shards remaining)', flush=True)
    return df, complete


def _load_existing_shards(out_dir):
    sd = Path(out_dir) / 'shards'
    if not sd.exists():
        return set(), []
    done_sids, rows = set(), []
    for p in sorted(sd.glob('*.csv')):
        done_sids.add(p.stem)
        rows.extend(pd.read_csv(p, dtype={'source_id': str, 'trial': str}).to_dict('records'))
    return done_sids, rows


def run_dev(work_dir, cfg_path=None, tag='dev_v3', workers=4, max_bwsb=16, max_wall_s=600.0):
    W = Path(work_dir).resolve()
    O = ROOT / '03_validation/phase21/dev' / tag
    O.mkdir(parents=True, exist_ok=True)
    cfg = _load_cfg(cfg_path)
    draws, _, _, _ = B19.build_draws_df(W, 'DEV', max_bwsb=max_bwsb, max_sens=min(16, max_bwsb))
    assert draws.split.eq('DEV').all()
    assert not draws.suite.eq('real_fresh_ocvs').any()
    keep_suites = ['sensitivity_benchmark', 'sensitivity_grid', 'signal_in_overlap', 'canonical_in_overlap', 'adversarial', 'compound', 'real_ocvs']
    draws = draws[draws.suite.isin(keep_suites)].copy().reset_index(drop=True)
    dchi2_min = D21.compute_fwer_threshold(884, alpha=float(cfg['fwer_alpha']), floor=float(cfg['fwer_floor']))
    P14.atomic_csv(draws, O / 'dev_draws.csv')
    (O / 'dev_config.json').write_text(json.dumps(cfg, indent=2) + '\n')

    done_sids, ex_rows = _load_existing_shards(O)
    pending = [(str(W), sid, g.to_dict('records'), dchi2_min, cfg, str(O), False, False)
               for sid, g in draws.groupby('source_id', sort=True) if sid not in done_sids]
    print(f'DEV [{tag}] done={len(done_sids)} pending={len(pending)} ({len(draws)} total trials), dchi2_min={dchi2_min:.3f}', flush=True)
    df, complete = _run_sharded_pool(pending, _eval_worker, O / 'dev_scores.csv', ex_rows, f'DEV[{tag}]', workers=workers, max_wall_s=max_wall_s, log_every=5)
    summary = {}
    for sname, g in df.groupby('suite'):
        summary[sname] = dict(
            n=int(len(g)), cand=int(g.candidate.sum()), rate=float(g.candidate.mean()),
            err=int(g.status.ne('evaluated').sum()),
            top_rejects=g.reject_stage.value_counts().head(6).to_dict(),
        )
    (O / 'dev_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(f'DEV [{tag}] COMPLETE={complete} SUMMARY:', json.dumps(summary, indent=2), flush=True)


def build_lock(work_dir, p20_lock_dir='/home/antigravity/ellis_p20_work/blind', out_dir=None, max_fresh=64):
    W = Path(work_dir).resolve()
    V = Path(out_dir).resolve() if out_dir else Path('/home/antigravity/ellis_p21_work/blind')
    V.mkdir(parents=True, exist_ok=True)
    if (V / 'LOCK.sha256').exists():
        raise ValueError('Phase 21 LOCK.sha256 already exists; refusing to overwrite!')
    cfg_file = ROOT / '03_validation/phase21/phase21_config.json'
    proto_file = ROOT / '03_validation/phase21/PREREGISTRATION.md'
    if not cfg_file.exists() or not proto_file.exists():
        raise FileNotFoundError('Write PREREGISTRATION.md and phase21_config.json before locking!')
    cfg = _load_cfg(cfg_file)
    draws, fresh_df, ocvs_df, _ = build_p21_draws(W, p20_lock_dir=p20_lock_dir, max_fresh=max_fresh)
    disc_g185 = pd.read_csv(W / '03_validation/phase19/blind/discovery_bwsb_g185_cadences.csv', dtype={'source_id': str, 'event': str})
    disc_g18 = pd.read_csv(W / '03_validation/phase19/blind/discovery_bwsb_g18_cadences.csv', dtype={'source_id': str, 'event': str})
    dchi2_fwer = D21.compute_fwer_threshold(len(disc_g185), alpha=float(cfg['fwer_alpha']), floor=float(cfg['fwer_floor']))

    P14.atomic_csv(fresh_df, V / 'fresh_blind_cadences.csv')
    P14.atomic_csv(draws, V / 'draws.csv')
    n_null = int(draws.suite.str.startswith('explicit_null_').sum())
    meta = dict(
        namespace=NAMESPACE_P21,
        fresh_blind_sources=int(len(fresh_df)),
        fresh_blind_with_kmtnet=int((fresh_df.kmt_n_streams > 0).sum()),
        ocvs_blind_sources=int(len(ocvs_df)),
        explicit_null_total=n_null,
        orig_p19_benchmark_trials=int(draws.suite.eq('orig_p19_benchmark_64').sum()),
        fresh_ellis_trials=int(draws.suite.str.startswith('fresh_').sum()),
        trials_total=int(len(draws)),
        draws_by_suite=draws.suite.value_counts().to_dict(),
        discovery_bwsb_g18_sources=int(len(disc_g18)),
        discovery_bwsb_g185_sources=int(len(disc_g185)),
        fwer_alpha=float(cfg['fwer_alpha']),
        delta_chi2_min_locked=float(dchi2_fwer),
        draws_sha256=P14.sha(V / 'draws.csv'),
        config_sha256=P14.sha(cfg_file),
        prereg_sha256=P14.sha(proto_file),
    )
    (V / 'lock_meta.json').write_text(json.dumps(meta, indent=2) + '\n')
    lines = [f'{P14.sha(ROOT / p)}  repo:{p}\n' for p in LOCKED_CODE_P21]
    for fn in ('fresh_blind_cadences.csv', 'draws.csv', 'lock_meta.json'):
        lines.append(f'{P14.sha(V / fn)}  lock:{fn}\n')
    (V / 'LOCK.sha256').write_text(''.join(lines))
    print('P21 LOCKED:', json.dumps(meta, indent=2), flush=True)


def verify_lock(lock_dir):
    V = Path(lock_dir).resolve()
    for ln in (V / 'LOCK.sha256').read_text().splitlines():
        h, ref = ln.split(maxsplit=1)
        kind, rel = ref.split(':', 1)
        target = (ROOT if kind == 'repo' else V) / rel
        if P14.sha(target) != h:
            raise AssertionError(f'LOCK MISMATCH: {ref}')


def run_val(work_dir, lock_dir, workers=4, max_wall_s=3600.0):
    W = Path(work_dir).resolve()
    V = Path(lock_dir).resolve()
    verify_lock(V)
    cfg = _load_cfg(ROOT / '03_validation/phase21/phase21_config.json')
    meta = json.loads((V / 'lock_meta.json').read_text())
    dchi2_min = float(meta['delta_chi2_min_locked'])
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    done_sids, ex_rows = _load_existing_shards(V)
    pending = [(str(W), sid, g.to_dict('records'), dchi2_min, cfg, str(V), True, True)
               for sid, g in draws.groupby('source_id', sort=True) if sid not in done_sids]
    print(f'P21 BLIND VAL: done={len(done_sids)} pending={len(pending)} ({len(draws)} total trials), dchi2_min={dchi2_min:.3f}', flush=True)
    df, complete = _run_sharded_pool(pending, _eval_worker, V / 'val_scores.csv', ex_rows, 'VAL', workers=workers, max_wall_s=max_wall_s, log_every=10)
    print(f'P21 BLIND VAL COMPLETE={complete} rows={len(df)}', flush=True)


def _disc_worker(args):
    work_dir, rec, dchi2_min, cfg, out_dir_str, p19_nm_set = args
    W = Path(work_dir).resolve()
    O = Path(out_dir_str)
    sid = str(rec['source_id'])
    shard = O / 'shards' / f'{sid}.csv'
    shard.parent.mkdir(parents=True, exist_ok=True)
    if shard.exists():
        return pd.read_csv(shard, dtype={'source_id': str}).to_dict('records')
    jd = B19.load_real_joint(W, rec, include_kmtnet=True)
    ev_dir = O / 'evidence' / sid
    res = D21.screen_joint_v3(jd, delta_chi2_min=dchi2_min, cfg=cfg, evidence_dir=ev_dir)
    row = {
        'source_id': sid, 'event': str(rec['event']), 'cohort': str(rec['cohort']),
        'catalogue': str(rec['catalogue']), 'field': str(rec.get('field', '')),
        'split': str(rec.get('split', '')),
        'bwsb_g18': bool(rec.get('bwsb_g18', False)),
        'bwsb_g185': bool(rec.get('bwsb_g185', False)),
        'p19_top10_nearmiss': bool(sid in p19_nm_set),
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
    P14.atomic_csv(pd.DataFrame([row]), shard)
    return [row]


def run_discovery(work_dir, lock_dir, out_dir, workers=4, force=False, max_wall_s=3600.0):
    W = Path(work_dir).resolve()
    V = Path(lock_dir).resolve()
    O = Path(out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)
    verify_lock(V)
    val_res_p = V / 'validation_gate.json'
    if not force:
        if not val_res_p.exists():
            raise RuntimeError('validation_gate.json missing; run gate evaluation before discovery!')
        vg = json.loads(val_res_p.read_text())
        if not vg.get('gate_pass', False):
            raise RuntimeError(f'Detector v3 FAILED pre-registered validation gate; refusing discovery run: {vg}')

    cfg = _load_cfg(ROOT / '03_validation/phase21/phase21_config.json')
    meta = json.loads((V / 'lock_meta.json').read_text())
    dchi2_min = float(meta['delta_chi2_min_locked'])
    disc = pd.read_csv(W / '03_validation/phase19/blind/discovery_bwsb_g185_cadences.csv', dtype={'source_id': str, 'event': str})
    p19_d = pd.read_csv(ROOT / 'archives/v0.19.0/phase19_discovery_scores.csv', dtype={'source_id': str})
    p19_top10 = set(p19_d[p19_d.bwsb_g18 & p19_d.near_miss].sort_values('dchi2_joint_point', ascending=False).head(10).source_id.astype(str))

    done_sids, ex_rows = _load_existing_shards(O)
    pending = [(str(W), r, dchi2_min, cfg, str(O), p19_top10)
               for r in disc.to_dict('records') if str(r['source_id']) not in done_sids]
    print(f'P21 DISCOVERY: done={len(done_sids)} pending={len(pending)} ({len(disc)} total), dchi2_min={dchi2_min:.3f}', flush=True)
    df, complete = _run_sharded_pool(pending, _disc_worker, O / 'discovery_scores.csv', ex_rows, 'DISC', workers=workers, max_wall_s=max_wall_s, log_every=40)
    if complete:
        df['p_bonferroni_g185'] = np.minimum(1.0, df['p_raw_joint_point'].fillna(1.0) * len(df))
        order = np.argsort(df['p_raw_joint_point'].fillna(1.0).to_numpy())
        p_sorted = df['p_raw_joint_point'].fillna(1.0).to_numpy()[order]
        q_sorted = np.minimum.accumulate((p_sorted * len(df) / np.arange(1, len(df) + 1))[::-1])[::-1]
        q_all = np.empty(len(df), dtype=float)
        q_all[order] = np.minimum(1.0, q_sorted)
        df['q_bh_fdr_g185'] = q_all
        P14.atomic_csv(df, O / 'discovery_scores.csv')
    print(f'P21 DISCOVERY COMPLETE={complete} rows={len(df)} candidates={int(df.candidate.sum())}', flush=True)


def run_audit(work_dir, lock_dir, disc_dir=None):
    W = Path(work_dir).resolve()
    V = Path(lock_dir).resolve()
    verify_lock(V)
    cfg = _load_cfg(ROOT / '03_validation/phase21/phase21_config.json')
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    n_ok = n_missing = 0
    max_err = 0.0
    p19_inj_dir = W / '03_validation/phase19/blind/injections'
    for sid, g in draws.groupby('source_id', sort=True):
        recs = g.to_dict('records')
        jd = B19.load_real_joint(W, recs[0], include_kmtnet=True)
        for r in recs:
            p = V / 'injections' / f'{sid}_{r["trial"]}.npz'
            if not p.exists():
                n_missing += 1
                continue
            with np.load(p, allow_pickle=False) as z:
                assert np.isfinite(z['wa']).all()
                if r['suite'] == 'orig_p19_benchmark_64':
                    with np.load(p19_inj_dir / f'{sid}_{r["trial"]}.npz', allow_pickle=False) as z19:
                        for k in z19.files:
                            if k == 'stream_names':
                                assert list(z[k].astype(str)) == list(z19[k].astype(str))
                            else:
                                er = float(np.max(np.abs(z[k] - z19[k])))
                                max_err = max(max_err, er)
                                np.testing.assert_allclose(z[k], z19[k], rtol=1e-8, atol=1e-8)
                elif r['truth'] == 'observed':
                    np.testing.assert_allclose(z['wa'], jd.wa, rtol=1e-8, atol=1e-8)
                    for s in jd.streams:
                        sk = B19._safe_key(s.name)
                        np.testing.assert_allclose(z[f'f_{sk}'], s.f, rtol=1e-8, atol=1e-8)
                else:
                    f_bg = {s.name: z[f'f_bg_{B19._safe_key(s.name)}'] for s in jd.streams}
                    base = {s.name: float(z[f'base_{B19._safe_key(s.name)}']) for s in jd.streams}
                    bg_r = dict(f_bg=f_bg, base=base, wa_bg=z['wa_bg'])
                    syn = _synth_p21_trial(jd, bg_r, r)
                    max_err = max(max_err, float(np.max(np.abs(z['wa'] - syn['wa']))), float(np.max(np.abs(z['al_shift'] - syn['al_shift']))))
                    np.testing.assert_allclose(z['wa'], syn['wa'], rtol=1e-8, atol=1e-8)
                    np.testing.assert_allclose(z['al_shift'], syn['al_shift'], rtol=1e-8, atol=1e-8)
                    for s in jd.streams:
                        sk = B19._safe_key(s.name)
                        max_err = max(max_err, float(np.max(np.abs(z[f'f_{sk}'] - syn['fluxes'][s.name]))))
                        np.testing.assert_allclose(z[f'f_{sk}'], syn['fluxes'][s.name], rtol=1e-8, atol=1e-8)
            n_ok += 1

    cv_files = sorted((V / 'evidence').rglob('p21_cv_predictions.csv')) if (V / 'evidence').exists() else []
    if disc_dir and (Path(disc_dir) / 'evidence').exists():
        cv_files += sorted((Path(disc_dir) / 'evidence').rglob('p21_cv_predictions.csv'))
    cv_ok = 0
    for cp in cv_files:
        tab = pd.read_csv(cp, dtype={'transit_id': str})
        D21.score_cv_tab(tab, eps=float(cfg['cv_eps']), mode=str(cfg['cv_mode']))
        cv_ok += 1
    audit = dict(
        lock_verified=True,
        draws=int(len(draws)),
        arrays_reconstructed=int(n_ok),
        missing_arrays=int(n_missing),
        max_abs_err=float(max_err),
        cv_tables_verified=int(cv_ok),
    )
    (V / 'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print('P21 AUDIT:', json.dumps(audit), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', required=True, choices=['dev', 'lock', 'val', 'discovery', 'audit'])
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--p20-lock-dir', default='/home/antigravity/ellis_p20_work/blind')
    ap.add_argument('--lock-dir', default='/home/antigravity/ellis_p21_work/blind')
    ap.add_argument('--disc-dir', default='/home/antigravity/ellis_p21_work/discovery')
    ap.add_argument('--config', default=None)
    ap.add_argument('--tag', default='dev_v3')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--max-bwsb', type=int, default=16)
    ap.add_argument('--max-fresh', type=int, default=64)
    ap.add_argument('--max-wall-s', type=float, default=3600.0)
    ap.add_argument('--force', action='store_true')
    args = ap.parse_args()
    if args.mode == 'dev':
        run_dev(args.work_dir, cfg_path=args.config, tag=args.tag, workers=args.workers, max_bwsb=args.max_bwsb, max_wall_s=args.max_wall_s)
    elif args.mode == 'lock':
        build_lock(args.work_dir, p20_lock_dir=args.p20_lock_dir, out_dir=args.lock_dir, max_fresh=args.max_fresh)
    elif args.mode == 'val':
        run_val(args.work_dir, lock_dir=args.lock_dir, workers=args.workers, max_wall_s=args.max_wall_s)
    elif args.mode == 'discovery':
        run_discovery(args.work_dir, lock_dir=args.lock_dir, out_dir=args.disc_dir, workers=args.workers, force=args.force, max_wall_s=args.max_wall_s)
    else:
        run_audit(args.work_dir, lock_dir=args.lock_dir, disc_dir=args.disc_dir)


if __name__ == '__main__':
    main()
