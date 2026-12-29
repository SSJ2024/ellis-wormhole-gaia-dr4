"""Fresh P22 randomized injection draws, held out from P19/P20/P21.
Source IDs selected only from the immutable ledger and historical cadence lists."""
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import phase19_blind as B19
import phase22_inputs as I
from phase21_runner import SENS_GRID_TE, SENS_GRID_U0, SENS_GRID_THETA

def rng(sid,key):
    return np.random.default_rng(int.from_bytes(hashlib.sha256(f"{I.NS}:{sid}:{key}".encode()).digest()[:8],"big"))

def build_draws(work_dir):
    W = Path(work_dir).resolve()
    fresh_df = I.select_fresh()
    p19_draws = I.read(I.pfile(19, "draws"))
    p19_ocvs = I.read(I.pfile(19, "blind_ocvs_cadences"))
    led = I.ledger()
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
            split='BLIND_FRESH_P22', gaia_g_mag=float(rec['gaia_g_mag']),
            survey_mode='OGLE+KMTNet+Gaia' if has_kmt else 'OGLE+Gaia',
            gal_l=l, gal_b=b,
        )

        def add(trial, truth, suite, draw_regime, z=None):
            z = z or {}
            rows.append(dict(**meta, trial=trial, truth=truth, suite=suite, draw_regime=draw_regime, **z))

        # (a1) Fresh benchmark (2/source)
        u_s = rng(sid, 'fresh_bench')
        for th_b in (4.0, 10.0):
            add(f'p22_bench_th{int(th_b)}', 'ellis', 'fresh_benchmark', 'in_overlap', dict(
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
        u_g = rng(sid, 'fresh_grid')
        for g_i in range(4):
            te_v = SENS_GRID_TE[int(u_g.integers(0, len(SENS_GRID_TE)))]
            u0_v = SENS_GRID_U0[int(u_g.integers(0, len(SENS_GRID_U0)))]
            th_v = SENS_GRID_THETA[int(u_g.integers(0, len(SENS_GRID_THETA)))]
            add(f'p22_grid_{g_i}', 'ellis', 'fresh_sensitivity_grid', 'in_overlap', dict(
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
            z = B19._physical_draw(rng(sid, f'p22_ov_{k}'), jd, rec, k, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
            add(f'p22_ov{k}_ellis', 'ellis', 'fresh_signal_in_overlap', 'in_overlap', z)
            add(f'p22_ov{k}_point', 'point', 'explicit_null_canonical', 'in_overlap', z)

        # (b) Explicit adversarial + pure nulls (10/source)
        for kind in ('quad_drift', 'cubic_drift', 'sin_spot'):
            u = rng(sid, f'adv_{kind}')
            z = B19._physical_draw(rng(sid, f'adv_{kind}_phys'), jd, rec, 4, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
            z['chrom_ratio'] = float(u.uniform(0.4, 1.8))
            if kind == 'quad_drift':
                z.update(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
            elif kind == 'cubic_drift':
                z.update(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.uniform(-0.02, 0.02)), drift_c3=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
            else:
                z.update(spot_amp=float(u.uniform(0.005, 0.03)), spot_period=float(np.exp(u.uniform(np.log(200.0), np.log(1800.0)))), spot_phase=float(u.uniform(0.0, 1.0)), spot_epoch=float(jd.gaia_tmin))
            add(f'p22_adv_{kind}', f'point_{kind}', 'explicit_null_adversarial', 'in_overlap', z)
        u = rng(sid, 'adv_high_piE')
        add('p22_adv_high_piE', 'point_high_piE', 'explicit_null_adversarial', 'in_overlap', dict(
            true_t0=float(u.uniform(ov_lo, ov_hi)), true_tE=float(u.uniform(7.0, 25.0)),
            true_u0=float(u.choice([-1.0, 1.0]) * u.uniform(0.3, 1.5)), true_phi=float(u.uniform(-np.pi, np.pi)),
            true_piE=float(u.uniform(1.0, 2.8)), true_thetaE=float(u.uniform(1.0, 20.0)),
            true_frac_I=float(u.uniform(0.3, 1.0)), true_frac_K=float(u.uniform(0.3, 1.0)), true_frac_G=float(u.uniform(0.3, 1.0)),
        ))
        u = rng(sid, 'adv_chrom')
        z = B19._physical_draw(rng(sid, 'adv_chrom_phys'), jd, rec, 5, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
        if u.random() < 0.5:
            z['true_frac_I'], z['true_frac_K'], z['true_frac_G'] = float(u.uniform(0.15, 0.4)), float(u.uniform(0.15, 0.4)), float(u.uniform(0.75, 1.0))
        else:
            z['true_frac_I'], z['true_frac_K'], z['true_frac_G'] = float(u.uniform(0.75, 1.0)), float(u.uniform(0.75, 1.0)), float(u.uniform(0.15, 0.4))
        add('p22_adv_chrom', 'point_chromatic_blend', 'explicit_null_adversarial', 'in_overlap', z)
        u = rng(sid, 'adv_binary')
        z = B19._physical_draw(rng(sid, 'adv_binary_phys'), jd, rec, 5, l, b, ov_lo, ov_hi, max_te=0.5 * ga_span)
        z.update(
            comp2_t0=float(z['true_t0'] + u.choice([-1.0, 1.0]) * u.uniform(0.3, 1.5) * max(z['true_tE'], 15.0)),
            comp2_tE=float(max(7.0, z['true_tE'] * u.uniform(0.3, 1.2))), comp2_u0=float(u.uniform(0.15, 0.8)),
        )
        add('p22_adv_binary', 'binary_lens_proxy', 'explicit_null_adversarial', 'in_overlap', z)
        u = rng(sid, 'adv_eclipse')
        add('p22_adv_eclipse', 'eclipse_dip_flare', 'explicit_null_adversarial', 'in_overlap', dict(
            true_t0=float(u.uniform(ov_lo, ov_hi)), width_d=float(np.exp(u.uniform(np.log(15.0), np.log(200.0)))),
            bump_amp_I=float(u.uniform(0.1, 1.2)), dip_amp_I=float(u.uniform(0.02, 0.08)),
            bump_amp_G=float(u.uniform(0.1, 1.2)), dip_amp_G=float(u.uniform(0.02, 0.08)),
            al_lag=float(u.uniform(-0.8, 0.8)), al_east_mas=float(u.uniform(-5.0, 5.0)), al_north_mas=float(u.uniform(-5.0, 5.0)),
        ))
        u = rng(sid, 'adv_multivisit')
        add('p22_adv_multivisit', 'multivisit_confound', 'explicit_null_adversarial', 'in_overlap', dict(
            true_t0=float(u.uniform(ov_lo, ov_hi)), width_d=float(np.exp(u.uniform(np.log(15.0), np.log(200.0)))),
            bump_amp_I=float(u.uniform(0.1, 1.0)), bump_amp_G=float(u.uniform(0.1, 1.0)),
            n_bad_visits=int(u.integers(2, 5)), al_jitter_mas=float(u.uniform(0.5, 4.0)),
            visit_seed=int(u.integers(1, 2 ** 31 - 1)),
        ))
        # Independent compound point+scan-angle nuisance; additionally combine
        # a chromatic quadratic drift with the scan perturbation in a separate trial.
        for compound_kind in ("scan3", "scan3_drift"):
            u = rng(sid, f"compound_{compound_kind}")
            z = B19._physical_draw(rng(sid,f"compound_{compound_kind}_phys"),jd,rec,5,l,b,ov_lo,ov_hi,max_te=0.5*ga_span)
            z.update(scan_amp_mas=float(u.uniform(0.3,1.5)),scan_phase=float(u.uniform(0,2*np.pi)),drift_c1=float(u.uniform(-.02,.02)),drift_c2=float(u.choice([-1.,1.])*u.uniform(.005,.03)),chrom_ratio=float(u.uniform(.4,1.8)))
            add(f"p22_compound_{compound_kind}",f"point_{compound_kind}","explicit_null_compound","in_overlap",z)
        add('p22_null_bg', 'pure_null_bg', 'explicit_null_pure', 'null')
        add('p22_null_white', 'pure_null_white', 'explicit_null_pure', 'null')

    # (b2) Real BLIND OCVS variable-star controls (all 219!)
    for rec in p19_ocvs.to_dict('records'):
        rows.append(dict(
            source_id=str(rec['source_id']), event=str(rec['event']),
            cohort=str(rec['cohort']), catalogue=str(rec['catalogue']),
            field=str(rec.get('field', '')), split='REPLAY_OCVS_CONTROL',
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


