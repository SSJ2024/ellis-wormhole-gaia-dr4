"""Phase 29 Stage C: Hash-locked synthetic validation & information-limit gate (ZERO real flux/centroid access).

Constructs 100% synthetic ASAS-SN V3 + Gaia DR4 light curves and AL astrometry on:
  - real ASAS-SN V3 timestamps & empirical mag_err from asassn_times.csv (mag, flux, limit never parsed),
  - real Gaia DR4 timestamps, formal errors, scan angles, parallax factors, and AGIS excess noise
    read strictly via usecols=AA_SAFE/PP_SAFE from archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip
    (centroid_pos_al and g_flux are NEVER parsed!),
  - realistic Gaia DR4 16" aperture flux dilution f_frac_16as applied ONLY to the ground ASAS-SN stream
    (Gaia DR4 resolution keeps Gaia G & AL unblended at 1:1 isolated witnesses).

Also includes a high-SNR ideal-cadence sanity control proving frozen Detector v4 (phase22_detector.screen_joint_v4)
recovers genuine Ellis lenses when SNR/cadence suffice and still rejects pure nulls and point lenses.

All synthetic .npz arrays are hash-locked (SIM_LOCK.sha256) strictly BEFORE scoring.
"""
import argparse, hashlib, io, json, math, os, pathlib, platform, sys, time, zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
import scipy

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dev_fit as F
import phase19_ephem as E19
import phase19_models as M19
import phase19_blind as B19
import phase22_detector as D22
import phase28_stage_b as B28
from prepare import arr, DAY_NS

NS = 'phase29-asassn-sim-gate-20261229'
G_ZP_APPROX = 25.6873668671
FLOOR_F_OPT = 0.005
FLOOR_F_G = 0.005
FLOOR_A_G = 0.15
P28_RAW_ZIP = pathlib.Path('archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip')
P28_COHORT = pathlib.Path('03_validation/phase28/results/cohort_lock.csv')
P22_CFG = pathlib.Path('03_validation/phase22/phase22_config.json')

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
    """Deterministically select up to 6 joint-rich witnesses (2/tile: most isolated + brightest remaining)."""
    jq = pd.read_csv(results_dir / 'joint_qualified_windows.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})
    if jq.empty:
        return []
    cohort = pd.read_csv(P28_COHORT, dtype={'gaia_source_id': str})
    cmap = cohort.set_index('gaia_source_id')
    chosen = []
    used_sids = set()

    # Prefer t0=2760, tE=120 V-band when available, else tE=120, else longest tE
    jq = jq.copy()
    jq['pref_2760'] = (jq['t0_tcb'] == 2760) & (jq['tE_days'] == 120) & (jq['best_band'] == 'V')
    jq['pref_120'] = jq['tE_days'] == 120

    for tile in ('b310', 'b295', 'b296'):
        sub = jq[jq['tile'] == tile]
        if sub.empty:
            continue
        # Witness 1: highest f_frac_16as (most isolated)
        s1 = sub.sort_values(
            ['pref_2760', 'pref_120', 'f_frac_16as', 'gaia_g_mag', 'gaia_source_id'],
            ascending=[False, False, False, True, True],
        )
        r1 = s1.iloc[0]
        sid1 = str(r1['gaia_source_id'])
        if sid1 not in used_sids:
            m = cmap.loc[sid1]
            chosen.append(dict(
                witness_type='real_timing', tile=tile, source_id=sid1,
                asassn_star_id=str(r1['asassn_star_id']),
                ra=float(m['gaia_ra']), dec=float(m['gaia_dec']),
                gaia_g_mag=float(m['gaia_g_mag']),
                f_frac_16as=float(r1['f_frac_16as']),
                t0_tcb=int(r1['t0_tcb']), tE_days=int(r1['tE_days']),
                band=str(r1['best_band']),
                role='most_isolated',
            ))
            used_sids.add(sid1)
        # Witness 2: brightest distinct remaining star
        s2 = sub[~sub['gaia_source_id'].isin(used_sids)].sort_values(
            ['pref_2760', 'pref_120', 'gaia_g_mag', 'f_frac_16as', 'gaia_source_id'],
            ascending=[False, False, True, False, True],
        )
        if not s2.empty:
            r2 = s2.iloc[0]
            sid2 = str(r2['gaia_source_id'])
            m = cmap.loc[sid2]
            chosen.append(dict(
                witness_type='real_timing', tile=tile, source_id=sid2,
                asassn_star_id=str(r2['asassn_star_id']),
                ra=float(m['gaia_ra']), dec=float(m['gaia_dec']),
                gaia_g_mag=float(m['gaia_g_mag']),
                f_frac_16as=float(r2['f_frac_16as']),
                t0_tcb=int(r2['t0_tcb']), tE_days=int(r2['tE_days']),
                band=str(r2['best_band']),
                role='brightest_distinct',
            ))
            used_sids.add(sid2)

    return chosen


def build_ideal_control_jd():
    """Construct a purely synthetic ideal high-SNR witness proving Detector v4 passes when information suffices."""
    ra, dec = 272.19, -24.09
    t0 = 2760.0
    # Dense ground baseline + event (every 2 days over 700 days = 350 epochs, sigma=0.005)
    t_grd = np.linspace(t0 - 350.0, t0 + 350.0, 351)
    mjd_grd = t_grd + 55197.0
    pe_o, pn_o = E19.earth_parallax_en(t_grd, ra, dec, observer_au_scale=1.0)
    od = pd.DataFrame(dict(
        hjd=mjd_grd + 2400000.5, t=t_grd, flux=np.ones(len(t_grd)),
        flux_err=np.full(len(t_grd), 0.005), p_e=pe_o, p_n=pn_o,
    ))
    # 50 Gaia transits spanning 1800..3600 with 12 well-spaced days inside [2640, 2880] and diverse scan angles
    t_in = np.linspace(t0 - 110.0, t0 + 110.0, 12)
    t_out_lo = np.linspace(1800.0, t0 - 160.0, 19)
    t_out_hi = np.linspace(t0 + 160.0, 3560.0, 19)
    t_ga = np.concatenate([t_out_lo, t_in, t_out_hi])
    n = len(t_ga)
    # Alternating scan angles so AL measures both RA and Dec cleanly
    ang = np.deg2rad(np.array([(15.0 + 75.0 * (i % 2) + 17.0 * (i // 2)) % 180.0 for i in range(n)]))
    pe_g, pn_g = E19.earth_parallax_en(t_ga, ra, dec, observer_au_scale=1.01)
    tids = [f'ideal_{i:03d}' for i in range(n)]
    ga = pd.DataFrame(dict(
        transit_id=tids, t=t_ga, t_native=t_ga, w=np.zeros(n),
        sigma=np.full(n, 0.05), sin=np.sin(ang), cos=np.cos(ang),
        parallax_factor_al=0.8 * np.sin(2.0 * math.pi * t_ga / 365.25),
        parallax_factor_ac=0.8 * np.cos(2.0 * math.pi * t_ga / 365.25),
        agis_source_excess_noise=np.zeros(n),
        p_e=pe_g, p_n=pn_g,
    ))
    gp = pd.DataFrame(dict(
        transit_id=tids, g_obs_time=t_ga, g_flux=np.ones(n),
        g_flux_error=np.full(n, 0.005), p_e=pe_g, p_n=pn_g,
    ))
    jd = M19.build_joint_data(
        'IDEAL_CTRL_0', 'SYNTH_IDEAL', od, gp, ga,
        floor_f_gaia=FLOOR_F_G, floor_a_gaia=0.02,
        meta=dict(tile='ideal', agis_source_excess_noise_mas=0.0, e_agis_mas=0.0,
                  data_domain='PURE_SYNTHETIC_HIGH_SNR_CONTROL'),
    )
    jd.streams[0].survey = 'IDEAL_OPT'
    jd.streams[0].band = 'V'
    jd.ccd_df = pd.DataFrame(dict(
        transit_id=ga['transit_id'].to_numpy(), t=t_ga, sigma=ga['sigma'].to_numpy(),
        sin=ga['sin'].to_numpy(), cos=ga['cos'].to_numpy(),
        selected=np.ones(n, dtype=bool), agis=np.ones(n, dtype=bool),
        excess_noise=np.zeros(n),
    ))
    return jd, 0.0


def build_synthetic_base_jd(results_dir, wit):
    """Build zero-leakage synthetic JointData using ONLY timing, error bars, scan angles, and parallax factors."""
    if wit.get('witness_type') == 'ideal_control':
        return build_ideal_control_jd()

    sid = wit['source_id']; tile = wit['tile']; ra = wit['ra']; dec = wit['dec']
    gmag = wit['gaia_g_mag']; band = wit['band']

    # 1. ASAS-SN V3 timing & empirical mag_err ONLY (asassn_times.csv has no mag, flux, or limit!)
    at = pd.read_csv(results_dir / 'asassn_times.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})
    sub = at[(at['gaia_source_id'] == sid) & (at['band'] == band)].copy()
    assert len(sub) >= 20, f'Too few ASAS-SN {band} epochs for {sid}: {len(sub)}'
    # Keep single dominant curve/aperture if multiple exist, or bin 0.5-day inverse-variance timestamps
    sub = sub.sort_values(['mjd', 'mag_err']).drop_duplicates(subset=['mjd'], keep='first').sort_values('mjd').reset_index(drop=True)
    # 0.5-day inverse-variance timestamp binning (keeps same-night burst visits realistic without duplicating timestamps)
    mjd_raw = sub['mjd'].to_numpy(float)
    sf_raw = np.hypot(E19.LN10_OVER_2P5 * sub['mag_err'].to_numpy(float), FLOOR_F_OPT)
    bins = np.floor(mjd_raw * 2.0).astype(np.int64)
    t_list, sf_list = [], []
    for b_id in np.unique(bins):
        mask = bins == b_id
        w = 1.0 / (sf_raw[mask] ** 2)
        t_list.append(float(np.sum(mjd_raw[mask] * w) / np.sum(w)))
        sf_list.append(float(np.sqrt(1.0 / np.sum(w))))
    mjd_arr = np.asarray(t_list, dtype=float)
    sf_opt = np.asarray(sf_list, dtype=float)
    t_opt = mjd_arr - 55197.0
    pe_o, pn_o = E19.earth_parallax_en(t_opt, ra, dec, observer_au_scale=1.0)
    od = pd.DataFrame(dict(
        hjd=mjd_arr + 2400000.5, t=t_opt, flux=np.ones(len(t_opt)),
        flux_err=sf_opt, p_e=pe_o, p_n=pn_o,
    ))

    # 2. Gaia DR4 timing/errors/scan/parallax ONLY via strict usecols from P28 archived zip
    with zipfile.ZipFile(P28_RAW_ZIP) as zf:
        with zf.open(f'raw_gaia/{tile}_{sid}_gaia_al.response') as f:
            aa = pd.read_csv(f, usecols=AA_SAFE, dtype={'source_id': str, 'transit_id': str})
        with zf.open(f'raw_gaia/{tile}_{sid}_gaia_g.response') as f:
            pp = pd.read_csv(f, usecols=PP_SAFE, dtype={'source_id': str, 'transit_id': str})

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
        al_rows.append(dict(
            transit_id=str(r.transit_id), t=tbar, t_native=tbar - corr / DAY_NS,
            w=0.0, sigma=math.sqrt(1.0 / wt), sin=math.sin(ang), cos=math.cos(ang),
            parallax_factor_al=float(r.parallax_factor_al), parallax_factor_ac=float(r.parallax_factor_ac),
            agis_source_excess_noise=en,
        ))
    ga = pd.DataFrame(al_rows)
    e_agis = float(np.median(ga['agis_source_excess_noise'])) if len(ga) else 0.0
    gp_map = pp.set_index(pp['transit_id'].astype(str))
    f0_approx = 10.0 ** (-0.4 * (gmag - G_ZP_APPROX))
    g_rows = []
    keep_tids = set()
    for r in ga.itertuples(index=False):
        if r.transit_id not in gp_map.index:
            continue
        gr = gp_map.loc[r.transit_id]
        gt = float(gr['g_obs_time']); ge = float(gr['g_flux_error']); gn = int(gr['g_n_obs'])
        if not np.isfinite([gt, ge]).all() or ge <= 0 or gn <= 0 or abs(r.t - gt) * 86400 >= 90:
            continue
        keep_tids.add(r.transit_id)
        g_rows.append(dict(transit_id=r.transit_id, g_obs_time=gt, g_flux=1.0, g_flux_error=ge / f0_approx))
    ga = ga[ga['transit_id'].isin(keep_tids)].sort_values('t').reset_index(drop=True)
    gp = pd.DataFrame(g_rows).sort_values('g_obs_time').reset_index(drop=True)
    assert len(ga) == len(gp) and len(ga) >= 20
    pe_ga, pn_ga = E19.earth_parallax_en(ga['t'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    pe_gp, pn_gp = E19.earth_parallax_en(gp['g_obs_time'].to_numpy(float), ra, dec, observer_au_scale=1.01)
    ga['p_e'] = pe_ga; ga['p_n'] = pn_ga
    gp['p_e'] = pe_gp; gp['p_n'] = pn_gp

    jd = M19.build_joint_data(
        sid, f'SIM_{tile}', od, gp, ga,
        floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
        meta=dict(tile=tile, agis_source_excess_noise_mas=e_agis, e_agis_mas=e_agis,
                  data_domain='SYNTHETIC_ON_REAL_ASASSN_GAIA_TIMING_ONLY'),
    )
    jd.streams[0].survey = 'ASASSN_V3'
    jd.streams[0].band = band
    jd.ccd_df = pd.DataFrame(dict(
        transit_id=ga['transit_id'].astype(str).to_numpy(),
        t=ga['t'].to_numpy(float), sigma=ga['sigma'].to_numpy(float),
        sin=ga['sin'].to_numpy(float), cos=ga['cos'].to_numpy(float),
        selected=np.ones(len(ga), dtype=bool), agis=np.ones(len(ga), dtype=bool),
        excess_noise=np.full(len(ga), e_agis, dtype=float),
    ))
    return jd, e_agis


def synthesize(jd, e_agis, row):
    u = rng(f"{row['source_id']}_{row['trial']}")
    kind = row['truth']
    sgn = float(row['sign'])
    t0 = float(row['true_t0']); tE = float(row['true_tE']); u0 = float(row['true_u0'])
    phi = float(row['true_phi']); piE = float(row['true_piE']); th = float(row['true_thetaE'])
    fs_grd = float(row['fs_ground'])
    par = np.array([t0, math.log(tE), math.log(abs(u0)), phi, piE], dtype=float)
    swa_eff = np.hypot(jd.swa, e_agis)

    ratios, fluxes = {}, {}
    if kind in ('ellis_bright', 'ellis_crowded', 'ellis_dim_wing', 'point'):
        model_key = 'point' if kind == 'point' else 'ellis'
        for s in jd.streams:
            _, _, uu = F.track(s.t, s.p_e, s.p_n, par, sgn)
            m, _ = F.MODELS[model_key](uu)
            # Only the ground ASAS-SN stream carries aperture blending dilution fs_ground; Gaia stays resolved
            fs = fs_grd if s.is_ground else 1.0
            rat = 1.0 + fs * (m - 1.0)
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
            fs = fs_grd if s.is_ground else 1.0
            rat = 1.0 + fs * amp * np.exp(-0.5 * ((s.t - t0) / (0.6 * tE)) ** 2)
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
        sid = w['source_id']; tile = w['tile']; t0c = float(w['t0_tcb']); te = float(w['tE_days'])
        fs_c = float(w['f_frac_16as'])
        u = rng(f'draws_{sid}')
        # 1. Unblended physical Ellis wormhole benchmark (f_s = 1.0)
        for th in (1.0, 2.0, 4.0, 10.0):
            for rep in range(2):
                rows.append(dict(
                    tile=tile, source_id=sid, witness_role=w['role'], band=w['band'],
                    f_frac_16as=fs_c, fs_ground=1.0,
                    trial=f'ellis_bright_th{int(th)}_{rep}', suite='sim_ellis_bright', truth='ellis_bright',
                    true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                    true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2 * math.pi)),
                    true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=th,
                    sign=1.0 if rep == 0 else -1.0, amp=0.0,
                ))
        # 2. Crowding-diluted physical Ellis wormhole (f_s_ground = actual Gaia 16" flux fraction)
        for th in (4.0, 10.0):
            rows.append(dict(
                tile=tile, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=fs_c,
                trial=f'ellis_crowded_th{int(th)}', suite='sim_ellis_crowded', truth='ellis_crowded',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2 * math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=th,
                sign=1.0, amp=0.0,
            ))
        # 3. Physical Ellis demagnification-wing regime (true lens.ellis with |u0| in [1.15, 1.85], mu < 1!)
        for th in (4.0, 10.0):
            rows.append(dict(
                tile=tile, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'ellis_dim_wing_th{int(th)}', suite='sim_ellis_dim_wing', truth='ellis_dim_wing',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=float(u.uniform(1.15, 1.85)), true_phi=float(u.uniform(0, 2 * math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=th,
                sign=1.0, amp=0.0,
            ))
        # 4. Null & astrophysical/instrumental negative controls
        for rep in range(2):
            rows.append(dict(
                tile=tile, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'pure_null_{rep}', suite='null_pure', truth='pure_null',
                true_t0=t0c, true_tE=te, true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0,
                sign=1.0, amp=0.0,
            ))
            rows.append(dict(
                tile=tile, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'point_{rep}', suite='alt_point', truth='point',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2 * math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=float(u.choice([4.0, 10.0])),
                sign=1.0 if rep == 0 else -1.0, amp=0.0,
            ))
            rows.append(dict(
                tile=tile, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'smooth_{rep}', suite='alt_smooth_bump', truth='smooth_bump',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0,
                sign=1.0, amp=float(0.8 if rep == 0 else -0.4),
            ))
            rows.append(dict(
                tile=tile, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'compound_{rep}', suite='alt_compound', truth='compound_point_scan_drift',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2 * math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=float(u.choice([4.0, 10.0])),
                sign=1.0 if rep == 0 else -1.0, amp=0.0,
            ))

    # 5. Pure synthetic ideal high-SNR positive & negative sanity control
    ui = rng('ideal_ctrl_draws')
    for th in (4.0, 10.0):
        for rep in range(2):
            rows.append(dict(
                tile='ideal', source_id='IDEAL_CTRL_0', witness_role='ideal_control', band='V',
                f_frac_16as=1.0, fs_ground=1.0,
                trial=f'ideal_ellis_th{int(th)}_{rep}', suite='sanity_ideal_ellis', truth='ellis_bright',
                true_t0=float(2760.0 + ui.uniform(-5, 5)), true_tE=120.0,
                true_u0=float(ui.uniform(0.12, 0.30)), true_phi=float(ui.uniform(0, 2 * math.pi)),
                true_piE=float(ui.uniform(0.05, 0.25)), true_thetaE=th,
                sign=1.0 if rep == 0 else -1.0, amp=0.0,
            ))
    for rep in range(2):
        rows.append(dict(
            tile='ideal', source_id='IDEAL_CTRL_0', witness_role='ideal_control', band='V',
            f_frac_16as=1.0, fs_ground=1.0,
            trial=f'ideal_null_{rep}', suite='sanity_ideal_null', truth='pure_null',
            true_t0=2760.0, true_tE=120.0, true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0,
            sign=1.0, amp=0.0,
        ))
        rows.append(dict(
            tile='ideal', source_id='IDEAL_CTRL_0', witness_role='ideal_control', band='V',
            f_frac_16as=1.0, fs_ground=1.0,
            trial=f'ideal_point_{rep}', suite='sanity_ideal_point', truth='point',
            true_t0=float(2760.0 + ui.uniform(-5, 5)), true_tE=120.0,
            true_u0=float(ui.uniform(0.12, 0.30)), true_phi=float(ui.uniform(0, 2 * math.pi)),
            true_piE=float(ui.uniform(0.05, 0.25)), true_thetaE=4.0 if rep == 0 else 10.0,
            sign=1.0 if rep == 0 else -1.0, amp=0.0,
        ))
    return pd.DataFrame(rows)


def score_one(args):
    sim_dir, row, wit = args
    sim_dir = pathlib.Path(sim_dir)
    key = f"{row['source_id']}_{row['trial']}"
    results_dir = sim_dir.parent
    jd0, _ = build_synthetic_base_jd(results_dir, wit)
    with np.load(sim_dir / 'injections' / f'{key}.npz', allow_pickle=False) as z:
        wa = z['wa'].copy()
        fluxes = {'OGLE_I': z['f_ASASSN'].copy(), 'Gaia_G': z['f_Gaia_G'].copy()}
    jd = B19._apply_synthetic_to_jd(jd0, dict(wa=wa, fluxes=fluxes))
    for s in jd.streams:
        assert np.allclose(s.xf, s.f / s.sf), f'xf/f mismatch on {s.name}'
    jd.event = row['trial']
    cfg = json.loads(P22_CFG.read_text())
    t0 = time.monotonic()
    res = D22.screen_joint_v4(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=sim_dir / 'fits' / f'{key}.npz')
    return {**row, **res, 'runner_seconds': round(time.monotonic() - t0, 3), 'data_domain': 'SYNTHETIC_ONLY'}


def run(results_dir, workers=4):
    rd = pathlib.Path(results_dir)
    B28.verify_sha_lock(rd, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(rd, 'STAGE_B_LOCK.sha256')

    sim_dir = rd / 'sim_gate'
    (sim_dir / 'injections').mkdir(parents=True, exist_ok=True)
    (sim_dir / 'fits').mkdir(parents=True, exist_ok=True)

    witnesses = pick_witnesses(rd)
    assert len(witnesses) >= 1, 'Expected at least 1 joint-rich witness for Stage C'
    ideal_wit = dict(witness_type='ideal_control', tile='ideal', source_id='IDEAL_CTRL_0', role='ideal_control', band='V', f_frac_16as=1.0, t0_tcb=2760, tE_days=120)
    (sim_dir / 'witnesses.json').write_text(json.dumps(witnesses + [ideal_wit], indent=2) + '\n')

    draws = build_draws(witnesses)
    draws.to_csv(sim_dir / 'draws.csv', index=False)

    wmap = {w['source_id']: w for w in witnesses}
    wmap['IDEAL_CTRL_0'] = ideal_wit

    base_cache = {sid: build_synthetic_base_jd(rd, w) for sid, w in wmap.items()}
    lock_lines = []
    for row in draws.to_dict('records'):
        jd0, e_agis = base_cache[row['source_id']]
        syn = synthesize(jd0, e_agis, row)
        key = f"{row['source_id']}_{row['trial']}"
        p_npz = sim_dir / 'injections' / f'{key}.npz'
        np.savez_compressed(
            p_npz,
            wa=syn['wa'], al_shift=syn['al_shift'],
            f_ASASSN=syn['fluxes']['OGLE_I'], ratio_ASASSN=syn['ratios']['OGLE_I'],
            f_Gaia_G=syn['fluxes']['Gaia_G'], ratio_Gaia_G=syn['ratios']['Gaia_G'],
        )
        lock_lines.append(f'{sha_file(p_npz)}  injections/{key}.npz\n')
    lock_lines.append(f'{sha_file(sim_dir / "draws.csv")}  draws.csv\n')
    (sim_dir / 'SIM_LOCK.sha256').write_text(''.join(lock_lines))
    print(f'[SIM] Hash-locked {len(draws)} synthetic trials on {len(witnesses)} real-timing witnesses + 1 ideal control.', flush=True)

    jobs = [(str(sim_dir), r, wmap[r['source_id']]) for r in draws.to_dict('records')]
    records = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(score_one, j) for j in jobs]
        for i, f in enumerate(as_completed(futs), 1):
            rec = f.result()
            records.append(rec)
            if i % 16 == 0 or i == len(jobs):
                print(f'[SIM] Scored {i}/{len(jobs)}', flush=True)

    df = pd.DataFrame(records).sort_values(['tile', 'source_id', 'suite', 'trial']).reset_index(drop=True)
    df.to_csv(sim_dir / 'scores.csv', index=False)

    summ_rows = []
    for suite, g in df.groupby('suite'):
        n = len(g); flags = int(g['candidate'].sum()); errs = int(g['status'].ne('evaluated').sum())
        summ_rows.append(dict(
            suite=suite, n=n, flags=flags, rate=round(flags / n, 4), errors=errs,
            top_reject=g['reject_stage'].value_counts().index[0] if len(g) else '',
        ))
    summ_df = pd.DataFrame(summ_rows)
    summ_df.to_csv(sim_dir / 'summary.csv', index=False)

    real_df = df[df['tile'] != 'ideal']
    ideal_df = df[df['tile'] == 'ideal']
    eb = real_df[real_df['suite'] == 'sim_ellis_bright']
    eb_410 = eb[eb['true_thetaE'].isin([4.0, 10.0])]
    eb_4 = eb[eb['true_thetaE'].eq(4.0)]
    ec = real_df[real_df['suite'] == 'sim_ellis_crowded']
    ec_iso = ec[ec['f_frac_16as'] >= 0.50]
    edw = real_df[real_df['suite'] == 'sim_ellis_dim_wing']
    neg_real = real_df[real_df['suite'].isin(['null_pure', 'alt_point', 'alt_smooth_bump', 'alt_compound'])]
    neg_ideal = ideal_df[ideal_df['suite'].isin(['sanity_ideal_null', 'sanity_ideal_point'])]
    pos_ideal = ideal_df[ideal_df['suite'] == 'sanity_ideal_ellis']

    all_errors = int(df['status'].ne('evaluated').sum())
    all_fp = int(neg_real['candidate'].sum()) + int(neg_ideal['candidate'].sum())
    eb_410_rate = float(eb_410['candidate'].sum()) / max(len(eb_410), 1)
    eb_4_rate = float(eb_4['candidate'].sum()) / max(len(eb_4), 1)
    ec_iso_rate = float(ec_iso['candidate'].sum()) / len(ec_iso) if len(ec_iso) else 0.0

    unblended_gate_pass = bool(all_errors == 0 and all_fp == 0 and eb_410_rate >= 0.50 and eb_4_rate >= 0.30)
    crowded_iso_gate_pass = bool(len(ec_iso) > 0 and all_errors == 0 and all_fp == 0 and ec_iso_rate >= 0.50)
    real_data_unseal_allowed = bool(unblended_gate_pass and crowded_iso_gate_pass)

    meta = dict(
        data_domain='SYNTHETIC_VALIDATION_ON_REAL_ASASSN_V3_AND_GAIA_DR4_TIMING_ONLY_ZERO_REAL_FLUX_OR_CENTROID_READ',
        environment=dict(
            python=platform.python_version(), platform=platform.platform(),
            numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
            openblas_num_threads=os.environ.get('OPENBLAS_NUM_THREADS', ''),
            omp_num_threads=os.environ.get('OMP_NUM_THREADS', ''),
        ),
        detector='phase22_detector.screen_joint_v4 (frozen phase22_config.json)',
        total_trials=int(len(df)),
        errors=all_errors,
        n_real_timing_witnesses=len(witnesses),
        witnesses=witnesses,
        sim_ellis_bright_all=f"{int(eb['candidate'].sum())}/{len(eb)}",
        sim_ellis_bright_th4_th10=f"{int(eb_410['candidate'].sum())}/{len(eb_410)}",
        sim_ellis_bright_th4=f"{int(eb_4['candidate'].sum())}/{len(eb_4)}",
        sim_ellis_crowded_all=f"{int(ec['candidate'].sum())}/{len(ec)}",
        sim_ellis_crowded_f16_ge_0p50=f"{int(ec_iso['candidate'].sum())}/{len(ec_iso)}",
        sim_ellis_dim_wing=f"{int(edw['candidate'].sum())}/{len(edw)}",
        real_timing_neg_controls_fp=f"{int(neg_real['candidate'].sum())}/{len(neg_real)}",
        ideal_sanity_ellis=f"{int(pos_ideal['candidate'].sum())}/{len(pos_ideal)}",
        ideal_sanity_neg_fp=f"{int(neg_ideal['candidate'].sum())}/{len(neg_ideal)}",
        unblended_gate_pass=unblended_gate_pass,
        crowded_iso_gate_pass=crowded_iso_gate_pass,
        real_data_unseal_allowed=real_data_unseal_allowed,
        real_data_search='PENDING_UNSEAL' if real_data_unseal_allowed else 'NOT_RUN (blocked by Stage C validation gate)',
    )
    (sim_dir / 'summary.json').write_text(json.dumps(meta, indent=2) + '\n')
    print('\n=== PHASE 29 STAGE C SYNTHETIC VALIDATION COMPLETE ===', flush=True)
    print(summ_df.to_string(index=False), flush=True)
    print(json.dumps(meta, indent=2), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', type=pathlib.Path, default=pathlib.Path('03_validation/phase29/results'))
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    run(args.results, workers=args.workers)
