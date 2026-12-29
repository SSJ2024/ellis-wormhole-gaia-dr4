"""Phase 28 Information-Limit Simulation & Alternative/Null Validation (ZERO real flux/centroid access).

Builds 100% synthetic light curves and AL astrometry on the actual timestamps, error bars,
scan angles, and parallax factors of 1 best-covered witness from each of b310, b295, b296.
Real VIRAC2 'mag' was never downloaded; real Gaia 'centroid_pos_al' and 'g_flux' are NEVER parsed
(explicitly ignored on CSV read via usecols).

All synthetic .npz arrays are hash-locked BEFORE scoring with frozen Detector v4 (phase22_detector.screen_joint_v4).
This is an information-limit diagnostic ONLY: because Stage C failed the pre-registered 6/2/2/10
Gaia coverage gate (0/1,050 joint-rich windows), the real-data search remains NOT RUN.
"""
import argparse, csv, hashlib, json, math, os, pathlib, platform, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
import scipy

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import dev_fit as F
import phase8_detector as P8
import phase19_ephem as E19
import phase19_models as M19
import phase22_detector as D22
from prepare import arr, DAY_NS

NS = 'phase28-info-limit-sim-20261229'
G_ZP_APPROX = 25.6873668671  # Gaia DR3/DR4 G Vega zero point (no g_flux read!)
FLOOR_F_IR = 0.005
FLOOR_F_G = 0.005
FLOOR_A_G = 0.15

# STRICT information-only usecols (centroid_pos_al and g_flux are EXCLUDED from read_csv!)
AA_SAFE = ['source_id', 'transit_id', 'obs_time_tcb', 'obs_time_bary_corr', 'scan_pos_angle',
           'centroid_pos_error_al', 'ccd_proc_flags', 'used_by_agis_al', 'transit_proc_flags',
           'multipeak', 'blended', 'parallax_factor_al', 'parallax_factor_ac', 'agis_source_excess_noise']
PP_SAFE = ['source_id', 'transit_id', 'g_obs_time', 'g_flux_error', 'g_n_obs']

def rng(tag):
    seed = int.from_bytes(hashlib.sha256(f'{NS}:{tag}'.encode()).digest()[:8], 'big')
    return np.random.default_rng(seed)

def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()

def sha_file(path):
    return sha_bytes(pathlib.Path(path).read_bytes())

def pick_witnesses(results_dir):
    jw = pd.read_csv(results_dir / 'joint_windows.csv', dtype={'gaia_source_id': str, 'virac_sourceid': str})
    enr = pd.read_csv(results_dir / 'cohort_lock.csv', dtype={'gaia_source_id': str, 'virac_sourceid': str})
    w120 = jw[(jw['t0_tcb'] == 2000) & (jw['tE_days'] == 120)].copy()
    chosen = []
    for tile in ('b310', 'b295', 'b296'):
        sub = w120[w120['tile'] == tile].sort_values(
            ['al_inside', 'inside_same_tile', 'al_median_sigma_mas', 'gaia_source_id'],
            ascending=[False, False, True, True],
        )
        top = sub.iloc[0]
        meta = enr[enr['gaia_source_id'] == top['gaia_source_id']].iloc[0]
        chosen.append(dict(
            tile=tile,
            source_id=str(top['gaia_source_id']),
            virac_sourceid=str(top['virac_sourceid']),
            ra=float(meta['gaia_ra']),
            dec=float(meta['gaia_dec']),
            gaia_g_mag=float(meta['gaia_g_mag']),
            ir_inside_2000_120=int(top['inside_same_tile']),
            al_inside_2000_120=int(top['al_inside']),
            al_med_sigma=float(top['al_median_sigma_mas']),
        ))
    return chosen

def build_synthetic_base_jd(results_dir, wit):
    """Construct a zero-leakage synthetic baseline JointData using ONLY timings, errors, scan angles, and parallax factors."""
    sid = wit['source_id']; tile = wit['tile']; ra = wit['ra']; dec = wit['dec']; gmag = wit['gaia_g_mag']
    # 1. VIRAC2 Ks timestamps & emag (mag was never downloaded!)
    it = pd.read_csv(results_dir / 'ir_times.csv', dtype={'gaia_source_id': str})
    ir = it[(it['gaia_source_id'] == sid) & (it['in_nominated_tile'] == True)].sort_values('mjdobs').reset_index(drop=True)
    # Deduplicate same exact timestamp (keep smallest emag)
    ir = ir.sort_values(['mjdobs', 'emag']).drop_duplicates(subset=['mjdobs'], keep='first').sort_values('mjdobs').reset_index(drop=True)
    t_ir = ir['mjdobs'].to_numpy(float) - 55197.0
    emag = ir['emag'].to_numpy(float)
    sf_ir = np.hypot(E19.LN10_OVER_2P5 * emag, FLOOR_F_IR)
    pe_ir, pn_ir = E19.earth_parallax_en(ir['mjdobs'].to_numpy(float) + 2400000.5, ra, dec, observer_au_scale=1.0)
    od = pd.DataFrame(dict(
        hjd=ir['mjdobs'].to_numpy(float) + 2400000.5,
        t=t_ir,
        flux=np.ones(len(t_ir), dtype=float),
        flux_err=sf_ir,
        p_e=pe_ir,
        p_n=pn_ir,
    ))

    # 2. Gaia DR4 timing/error/scan/parallax ONLY (explicit usecols drops centroid_pos_al and g_flux!)
    aa_path = results_dir / 'raw_gaia' / f'{tile}_{sid}_gaia_al.response'
    pp_path = results_dir / 'raw_gaia' / f'{tile}_{sid}_gaia_g.response'
    aa = pd.read_csv(aa_path, usecols=AA_SAFE, dtype={'source_id': str, 'transit_id': str})
    pp = pd.read_csv(pp_path, usecols=PP_SAFE, dtype={'source_id': str, 'transit_id': str})

    al_rows = []
    for r in aa.itertuples(index=False):
        tf = int(r.transit_proc_flags) & 65535
        corr = float(r.obs_time_bary_corr)
        en = float(r.agis_source_excess_noise)
        if (tf & 32768) or ((tf >> 4) & 7) == 0 or bool(r.multipeak) or bool(r.blended) or not np.isfinite([corr, en]).all() or en < 0:
            continue
        t = arr(r.obs_time_tcb) / DAY_NS + corr / DAY_NS
        phi = np.deg2rad(arr(r.scan_pos_angle))
        sig = arr(r.centroid_pos_error_al)
        fl = arr(r.ccd_proc_flags)
        sel = []
        for i in range(1, 10):
            if not np.isfinite([t[i], phi[i], sig[i], fl[i]]).all() or sig[i] <= 0:
                continue
            cf = int(fl[i]) & 65535
            if (cf & 15) not in (0, 4, 9) or (cf & (32 | 1024)):
                continue
            sel.append((t[i], phi[i], 1.0 / sig[i] ** 2))
        if not sel:
            continue
        wt = sum(x[2] for x in sel)
        tbar = sum(x[0] * x[2] for x in sel) / wt
        ang = math.atan2(sum(math.sin(x[1]) * x[2] for x in sel), sum(math.cos(x[1]) * x[2] for x in sel))
        # Store pure formal error; excess noise stored in meta['e_agis_mas'] for calibrate_joint_noise_v3
        al_rows.append(dict(
            transit_id=str(r.transit_id),
            t=tbar,
            t_native=tbar - corr / DAY_NS,
            w=0.0,  # ZERO synthetic baseline! Real centroid_pos_al never read!
            sigma=math.sqrt(1.0 / wt),
            sin=math.sin(ang),
            cos=math.cos(ang),
            parallax_factor_al=float(r.parallax_factor_al),
            parallax_factor_ac=float(r.parallax_factor_ac),
            agis_source_excess_noise=en,
        ))
    ga = pd.DataFrame(al_rows)
    e_agis = float(np.median(ga['agis_source_excess_noise'])) if len(ga) else 0.0
    gp_map = pp.set_index(pp['transit_id'].astype(str))
    keep = []
    g_rows = []
    f0_approx = 10.0 ** (-0.4 * (gmag - G_ZP_APPROX))
    for r in ga.itertuples(index=False):
        if r.transit_id not in gp_map.index:
            continue
        gr = gp_map.loc[r.transit_id]
        gt = float(gr['g_obs_time']); ge = float(gr['g_flux_error']); gn = int(gr['g_n_obs'])
        if not np.isfinite([gt, ge]).all() or ge <= 0 or gn <= 0 or abs(r.t - gt) * 86400 >= 90:
            continue
        keep.append(True)
        g_rows.append(dict(
            transit_id=r.transit_id,
            g_obs_time=gt,
            g_flux=1.0,  # Synthetic unit baseline! Real g_flux never read!
            g_flux_error=ge / f0_approx,
        ))
    ga = ga.iloc[[i for i, k in enumerate(ga['transit_id'].isin({x['transit_id'] for x in g_rows})) if k]].sort_values('t').reset_index(drop=True)
    gp = pd.DataFrame(g_rows).sort_values('g_obs_time').reset_index(drop=True)
    assert len(ga) == len(gp) and len(ga) >= 20
    # Add Earth parallax vectors for Gaia at L2 (1.01 AU)
    pe_ga, pn_ga = E19.earth_parallax_en(ga['t'].to_numpy(float) + E19.JD_GAIA_EPOCH, ra, dec, observer_au_scale=1.01)
    pe_gp, pn_gp = E19.earth_parallax_en(gp['g_obs_time'].to_numpy(float) + E19.JD_GAIA_EPOCH, ra, dec, observer_au_scale=1.01)
    ga['p_e'] = pe_ga; ga['p_n'] = pn_ga
    gp['p_e'] = pe_gp; gp['p_n'] = pn_gp
    # Build JointData, renaming OGLE_I stream metadata cleanly to VIRAC2_Ks (is_ground=True, allow_trend=True)
    jd = M19.build_joint_data(
        sid, f'SIM_{tile}', od, gp, ga,
        floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
        meta=dict(tile=tile, agis_source_excess_noise_mas=e_agis, e_agis_mas=e_agis, data_domain='SYNTHETIC_ON_REAL_TIMING_ONLY'),
    )
    # Frozen Phase 21/22 model code keys primary ground stream by 'OGLE_I'; tag survey='VIRAC2', band='Ks'.
    jd.streams[0].survey = 'VIRAC2'
    jd.streams[0].band = 'Ks'
    # Provide transit-level metadata-only ccd_df so calibrate_joint_noise_v3 & smooth_bump_dip_tied run cleanly (no centroids read!)
    jd.ccd_df = pd.DataFrame({
        'transit_id': ga['transit_id'].astype(str).to_numpy(),
        't': ga['t'].to_numpy(float),
        'sigma': ga['sigma'].to_numpy(float),
        'sin': ga['sin'].to_numpy(float),
        'cos': ga['cos'].to_numpy(float),
        'selected': np.ones(len(ga), dtype=bool),
        'agis': np.ones(len(ga), dtype=bool),
        'excess_noise': np.full(len(ga), e_agis, dtype=float),
    })
    return jd, e_agis

def synthesize(jd, e_agis, row):
    u = rng(f"{row['source_id']}_{row['trial']}")
    kind = row['truth']
    sgn = float(row['sign']) if np.isfinite(row['sign']) else 1.0
    t0 = float(row['true_t0']); tE = float(row['true_tE']); u0 = float(row['true_u0'])
    phi = float(row['true_phi']); piE = float(row['true_piE']); th = float(row['true_thetaE'])
    par = np.array([t0, math.log(tE), math.log(abs(u0)), phi, piE], dtype=float)
    swa_eff = np.hypot(jd.swa, e_agis)

    ratios = {}
    fluxes = {}
    if kind in ('ellis_bright', 'ellis_dim', 'point'):
        model_key = 'point' if kind == 'point' else 'ellis'
        sign_flux = -1.0 if kind == 'ellis_dim' else 1.0
        for s in jd.streams:
            _, _, uu = F.track(s.t, s.p_e, s.p_n, par, sgn)
            m, _ = F.MODELS[model_key](uu)
            if kind == 'ellis_dim':
                # Positive-flux dimming analog: mirror magnification excursion downward (capped >= 0.15)
                rat = np.maximum(1.0 - (m - 1.0), 0.15)
            else:
                rat = m
            ratios[s.name] = rat
            fluxes[s.name] = rat + u.normal(0.0, s.sf)
        ue, un, ua = F.track(jd.ta, jd.ae, jd.an, par, sgn)
        _, sc = F.MODELS[model_key](ua)
        al_shift = th * sc * (ue * jd.sin_a + un * jd.cos_a)
        wa = al_shift + u.normal(0.0, swa_eff)
    elif kind == 'pure_null':
        for s in jd.streams:
            ratios[s.name] = np.ones_like(s.t)
            fluxes[s.name] = 1.0 + u.normal(0.0, s.sf)
        al_shift = np.zeros_like(jd.ta)
        wa = u.normal(0.0, swa_eff)
    elif kind == 'smooth_bump':
        amp = float(row['amp'])
        for s in jd.streams:
            rat = 1.0 + amp * np.exp(-0.5 * ((s.t - t0) / (0.6 * tE)) ** 2)
            ratios[s.name] = rat
            fluxes[s.name] = rat + u.normal(0.0, s.sf)
        al_shift = np.zeros_like(jd.ta)
        wa = u.normal(0.0, swa_eff)
    elif kind == 'compound_point_scan_drift':
        for s in jd.streams:
            _, _, uu = F.track(s.t, s.p_e, s.p_n, par, sgn)
            m, _ = F.MODELS['point'](uu)
            tn = (s.t - s.t.mean()) / max(0.5 * np.ptp(s.t), 1.0)
            chrom = 1.6 if not s.is_ground else 1.0
            rat = np.maximum(m + chrom * (0.04 * tn + 0.05 * tn ** 2), 0.1)
            ratios[s.name] = rat
            fluxes[s.name] = rat + u.normal(0.0, s.sf)
        ue, un, ua = F.track(jd.ta, jd.ae, jd.an, par, sgn)
        _, sc = F.MODELS['point'](ua)
        al_shift = th * sc * (ue * jd.sin_a + un * jd.cos_a) + 0.45 * np.sin(3.0 * jd.psi) - 0.30 * np.cos(3.0 * jd.psi)
        wa = al_shift + u.normal(0.0, swa_eff)
    else:
        raise ValueError(kind)
    return dict(ratios=ratios, fluxes=fluxes, wa=wa, al_shift=al_shift)

def build_draws(witnesses):
    rows = []
    for w in witnesses:
        sid = w['source_id']; tile = w['tile']
        u = rng(f'draws_{sid}')
        # Window 1: best locked window (t0=2000, tE=120, IR=41-45n, Gaia=5d)
        for th in (1.0, 2.0, 4.0, 10.0):
            for rep in range(2):
                for kind in ('ellis_bright', 'ellis_dim'):
                    rows.append(dict(
                        tile=tile, source_id=sid, window_tag='locked_2000_120',
                        trial=f'w2000_{kind}_th{int(th)}_{rep}',
                        suite=f'sim_{kind}', truth=kind,
                        true_t0=float(2000.0 + u.uniform(-8, 8)), true_tE=120.0,
                        true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2*math.pi)),
                        true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=th,
                        sign=1.0 if rep == 0 else -1.0, amp=0.0,
                    ))
        for rep in range(2):
            rows.append(dict(
                tile=tile, source_id=sid, window_tag='locked_2000_120',
                trial=f'w2000_pure_null_{rep}', suite='null_pure', truth='pure_null',
                true_t0=2000.0, true_tE=120.0, true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0, sign=1.0, amp=0.0,
            ))
            rows.append(dict(
                tile=tile, source_id=sid, window_tag='locked_2000_120',
                trial=f'w2000_point_{rep}', suite='alt_point', truth='point',
                true_t0=float(2000.0 + u.uniform(-8, 8)), true_tE=120.0,
                true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2*math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=float(u.choice([4.0, 10.0])),
                sign=1.0 if rep == 0 else -1.0, amp=0.0,
            ))
            rows.append(dict(
                tile=tile, source_id=sid, window_tag='locked_2000_120',
                trial=f'w2000_smooth_{rep}', suite='alt_smooth_bump', truth='smooth_bump',
                true_t0=float(2000.0 + u.uniform(-8, 8)), true_tE=120.0,
                true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0, sign=1.0,
                amp=float(0.8 if rep == 0 else -0.4),
            ))
            rows.append(dict(
                tile=tile, source_id=sid, window_tag='locked_2000_120',
                trial=f'w2000_compound_{rep}', suite='alt_compound', truth='compound_point_scan_drift',
                true_t0=float(2000.0 + u.uniform(-8, 8)), true_tE=120.0,
                true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2*math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=float(u.choice([4.0, 10.0])),
                sign=1.0 if rep == 0 else -1.0, amp=0.0,
            ))
        # Window 2: exploratory Gaia peak (t0=2760, tE=120, IR=0-2n, Gaia=7-10d)
        for th in (4.0, 10.0):
            for kind in ('ellis_bright', 'ellis_dim'):
                rows.append(dict(
                    tile=tile, source_id=sid, window_tag='expl_gaia_peak_2760_120',
                    trial=f'w2760_{kind}_th{int(th)}', suite=f'expl_2760_{kind}', truth=kind,
                    true_t0=float(2760.0 + u.uniform(-8, 8)), true_tE=120.0,
                    true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2*math.pi)),
                    true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=th, sign=1.0, amp=0.0,
                ))
        rows.append(dict(
            tile=tile, source_id=sid, window_tag='expl_gaia_peak_2760_120',
            trial='w2760_pure_null', suite='expl_2760_null', truth='pure_null',
            true_t0=2760.0, true_tE=120.0, true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0, sign=1.0, amp=0.0,
        ))
        rows.append(dict(
            tile=tile, source_id=sid, window_tag='expl_gaia_peak_2760_120',
            trial='w2760_point', suite='expl_2760_point', truth='point',
            true_t0=float(2760.0 + u.uniform(-8, 8)), true_tE=120.0,
            true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2*math.pi)),
            true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=10.0, sign=1.0, amp=0.0,
        ))
    return pd.DataFrame(rows)

def score_one(args):
    sim_dir, row, wit = args
    sim_dir = pathlib.Path(sim_dir)
    key = f"{row['source_id']}_{row['trial']}"
    results_dir = sim_dir.parent
    jd0, e_agis = build_synthetic_base_jd(results_dir, wit)
    with np.load(sim_dir / 'injections' / f'{key}.npz', allow_pickle=False) as z:
        wa = z['wa'].copy()
        fluxes = {'OGLE_I': z['f_VIRAC2_Ks'].copy(), 'Gaia_G': z['f_Gaia_G'].copy()}
    import phase19_blind as B19
    syn = dict(wa=wa, fluxes=fluxes)
    jd = B19._apply_synthetic_to_jd(jd0, syn)
    for s in jd.streams:
        assert np.allclose(s.xf, s.f / s.sf), f'xf/f mismatch on {s.name}'
    jd.event = row['trial']
    cfg = json.loads(pathlib.Path('03_validation/phase22/phase22_config.json').read_text())
    t0 = time.monotonic()
    res = D22.screen_joint_v4(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=sim_dir / 'fits' / f'{key}.npz')
    out = {**row, **res, 'runner_seconds': round(time.monotonic() - t0, 3), 'data_domain': 'SYNTHETIC_ON_REAL_TIMING_ONLY'}
    return out

def run(results_dir, workers=4):
    rd = pathlib.Path(results_dir)
    sim_dir = rd / 'info_limit_sim'
    (sim_dir / 'injections').mkdir(parents=True, exist_ok=True)
    (sim_dir / 'fits').mkdir(parents=True, exist_ok=True)

    witnesses = pick_witnesses(rd)
    (sim_dir / 'witnesses.json').write_text(json.dumps(witnesses, indent=2) + '\n')
    draws = build_draws(witnesses)
    draws.to_csv(sim_dir / 'draws.csv', index=False)

    # Pre-synthesize and hash-lock ALL .npz arrays BEFORE scoring (Phase 22 preventive fix!)
    wmap = {w['source_id']: w for w in witnesses}
    base_cache = {}
    lock_lines = []
    for w in witnesses:
        base_cache[w['source_id']] = build_synthetic_base_jd(rd, w)
    for row in draws.to_dict('records'):
        jd0, e_agis = base_cache[row['source_id']]
        syn = synthesize(jd0, e_agis, row)
        key = f"{row['source_id']}_{row['trial']}"
        p_npz = sim_dir / 'injections' / f'{key}.npz'
        np.savez_compressed(
            p_npz,
            wa=syn['wa'], al_shift=syn['al_shift'],
            f_VIRAC2_Ks=syn['fluxes']['OGLE_I'], ratio_VIRAC2_Ks=syn['ratios']['OGLE_I'],
            f_Gaia_G=syn['fluxes']['Gaia_G'], ratio_Gaia_G=syn['ratios']['Gaia_G'],
        )
        lock_lines.append(f'{sha_file(p_npz)}  injections/{key}.npz\n')
    lock_lines.append(f'{sha_file(sim_dir / "draws.csv")}  draws.csv\n')
    (sim_dir / 'SIM_LOCK.sha256').write_text(''.join(lock_lines))
    print(f'[SIM] Hash-locked {len(draws)} synthetic trials before scoring (0 real fluxes/centroids read).', flush=True)

    jobs = [(str(sim_dir), r, wmap[r['source_id']]) for r in draws.to_dict('records')]
    records = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(score_one, j) for j in jobs]
        for i, f in enumerate(as_completed(futs), 1):
            rec = f.result()
            records.append(rec)
            if i % 12 == 0 or i == len(jobs):
                print(f'[SIM] Scored {i}/{len(jobs)}', flush=True)

    df = pd.DataFrame(records).sort_values(['window_tag', 'tile', 'trial']).reset_index(drop=True)
    df.to_csv(sim_dir / 'scores.csv', index=False)

    # Summarize cleanly by window & suite
    summ_rows = []
    for (wtag, suite), g in df.groupby(['window_tag', 'suite']):
        n = len(g); flags = int(g['candidate'].sum()); errs = int(g['status'].ne('evaluated').sum())
        summ_rows.append(dict(
            window_tag=wtag, suite=suite, n=n, flags=flags, rate=round(flags / n, 4), errors=errs,
            top_reject=g['reject_stage'].value_counts().index[0] if len(g) else '',
        ))
    summ_df = pd.DataFrame(summ_rows)
    summ_df.to_csv(sim_dir / 'summary.csv', index=False)

    l2000 = df[df['window_tag'] == 'locked_2000_120']
    pos_2000 = l2000[l2000['truth'].isin(['ellis_bright', 'ellis_dim'])]
    neg_2000 = l2000[~l2000['truth'].isin(['ellis_bright', 'ellis_dim'])]
    pos_410 = pos_2000[pos_2000['true_thetaE'].isin([4.0, 10.0])]
    pos_4 = pos_2000[pos_2000['true_thetaE'].eq(4.0)]

    meta = dict(
        data_domain='INFORMATION_LIMIT_SIMULATION_ONLY_ZERO_REAL_FLUX_OR_CENTROID_READ',
        pre_registered_coverage_gate='FAIL (0/1,050 joint-rich windows; 0/75 sources)',
        real_data_search='NOT_RUN (blocked by Stage C coverage gate)',
        environment=dict(
            python=platform.python_version(), platform=platform.platform(),
            numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
            openblas_num_threads=os.environ.get('OPENBLAS_NUM_THREADS', ''),
            omp_num_threads=os.environ.get('OMP_NUM_THREADS', ''),
        ),
        detector='phase22_detector.screen_joint_v4 (frozen phase22_config.json)',
        total_trials=int(len(df)),
        errors=int(df['status'].ne('evaluated').sum()),
        locked_2000_120=dict(
            ellis_all=f"{int(pos_2000['candidate'].sum())}/{len(pos_2000)}",
            ellis_th4_th10=f"{int(pos_410['candidate'].sum())}/{len(pos_410)}",
            ellis_th4=f"{int(pos_4['candidate'].sum())}/{len(pos_4)}",
            ellis_bright=f"{int(pos_2000[pos_2000['truth']=='ellis_bright']['candidate'].sum())}/{int((pos_2000['truth']=='ellis_bright').sum())}",
            ellis_dim=f"{int(pos_2000[pos_2000['truth']=='ellis_dim']['candidate'].sum())}/{int((pos_2000['truth']=='ellis_dim').sum())}",
            all_nulls_and_alts_fp=f"{int(neg_2000['candidate'].sum())}/{len(neg_2000)}",
            sim_benchmark_gate_would_pass=bool(
                df['status'].eq('evaluated').all()
                and neg_2000['candidate'].sum() == 0
                and pos_410['candidate'].sum() / max(len(pos_410), 1) >= 0.5
                and pos_4['candidate'].sum() / max(len(pos_4), 1) >= 0.3
            ),
        ),
        witnesses=witnesses,
    )
    e2760 = df[df['window_tag'] == 'expl_gaia_peak_2760_120']
    pos_2760 = e2760[e2760['truth'].isin(['ellis_bright', 'ellis_dim'])]
    neg_2760 = e2760[~e2760['truth'].isin(['ellis_bright', 'ellis_dim'])]
    meta['expl_gaia_peak_2760_120'] = dict(
        ellis_th4_th10=f"{int(pos_2760['candidate'].sum())}/{len(pos_2760)}",
        all_nulls_and_alts_fp=f"{int(neg_2760['candidate'].sum())}/{len(neg_2760)}",
    )
    (sim_dir / 'summary.json').write_text(json.dumps(meta, indent=2) + '\n')
    print('\n=== PHASE 28 INFO-LIMIT SIMULATION COMPLETE ===', flush=True)
    print(summ_df.to_string(index=False), flush=True)
    print(json.dumps(meta, indent=2), flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', type=pathlib.Path, default=pathlib.Path('03_validation/phase28/results'))
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    run(args.results, args.workers)
