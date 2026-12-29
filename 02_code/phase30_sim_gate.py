"""Phase 30 Stage C: Hash-locked synthetic validation & information-limit gate for Detector v5.

ZERO real flux/mag/limit/centroid values are read:
  - ASAS-SN timing & empirical mag_err come strictly from signal-blind asassn_times.csv.
  - Gaia DR4 timing, errors, scan angles, parallax factors, and AGIS excess noise are read
    strictly via usecols=AA_SAFE/PP_SAFE from raw_gaia/ (excluding centroid_pos_al and g_flux).
  - Includes new negative control suite `alt_single_nonagis_glitch` mimicking Phase 29's
    transit 117411436704600158 (ccd_proc_flags=(512,8192,528,...), used_by_agis_al=all False,
    +15 mas AL spike, -3.5% G dip), scored under both Detector v5 (primary) and legacy v4 (diagnostic).

All synthetic .npz arrays are hash-locked in SIM_LOCK.sha256 strictly BEFORE scoring.
"""
import argparse, hashlib, json, math, os, pathlib, platform, sys, time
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
import phase29_sim_gate as S29
import phase30_detector as D30
from prepare import arr, DAY_NS

NS = 'phase30-isolated-bright-v5-sim-20261229'
G_ZP_APPROX = S29.G_ZP_APPROX
FLOOR_F_OPT = S29.FLOOR_F_OPT
FLOOR_F_G = S29.FLOOR_F_G
FLOOR_A_G = S29.FLOOR_A_G
P22_CFG = S29.P22_CFG
FIELDS = ('G010p14', 'G010m14', 'G350p14', 'G350m14')

AA_SAFE = S29.AA_SAFE
PP_SAFE = S29.PP_SAFE
assert 'centroid_pos_al' not in AA_SAFE and 'g_flux' not in PP_SAFE


def rng(tag):
    seed = int.from_bytes(hashlib.sha256(f'{NS}:{tag}'.encode()).digest()[:8], 'big')
    return np.random.default_rng(seed)


def pick_witnesses(results_dir):
    jq = pd.read_csv(results_dir / 'joint_qualified_windows.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})
    if jq.empty:
        return []
    cohort = pd.read_csv(results_dir / 'cohort_lock.csv', dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    jq = jq.copy()
    jq = jq[jq['f_frac_16as'] >= 0.80]
    jq['pref_2760'] = (jq['t0_tcb'] == 2760) & (jq['tE_days'] == 120) & (jq['best_band'] == 'V')
    jq['pref_120'] = jq['tE_days'] == 120
    chosen = []
    used = set()
    for field in FIELDS:
        sub = jq[jq['field'] == field]
        if sub.empty:
            continue
        # Witness 1: most isolated (highest f_frac_16as, tie-break brightest G)
        r1 = sub.sort_values(
            ['pref_2760', 'pref_120', 'f_frac_16as', 'gaia_g_mag', 'gaia_source_id'],
            ascending=[False, False, False, True, True],
        ).iloc[0]
        sid1 = str(r1['gaia_source_id'])
        if sid1 not in used:
            m = cohort.loc[sid1]
            chosen.append(dict(
                witness_type='real_timing', field=field, source_id=sid1,
                asassn_star_id=str(r1['asassn_star_id']),
                ra=float(m['gaia_ra']), dec=float(m['gaia_dec']),
                gaia_g_mag=float(m['gaia_g_mag']), f_frac_16as=float(r1['f_frac_16as']),
                t0_tcb=int(r1['t0_tcb']), tE_days=int(r1['tE_days']), band=str(r1['best_band']),
                role='most_isolated',
            ))
            used.add(sid1)
        # Witness 2: brightest distinct remaining star
        s2 = sub[~sub['gaia_source_id'].isin(used)].sort_values(
            ['pref_2760', 'pref_120', 'gaia_g_mag', 'f_frac_16as', 'gaia_source_id'],
            ascending=[False, False, True, False, True],
        )
        if not s2.empty:
            r2 = s2.iloc[0]
            sid2 = str(r2['gaia_source_id'])
            m = cohort.loc[sid2]
            chosen.append(dict(
                witness_type='real_timing', field=field, source_id=sid2,
                asassn_star_id=str(r2['asassn_star_id']),
                ra=float(m['gaia_ra']), dec=float(m['gaia_dec']),
                gaia_g_mag=float(m['gaia_g_mag']), f_frac_16as=float(r2['f_frac_16as']),
                t0_tcb=int(r2['t0_tcb']), tE_days=int(r2['tE_days']), band=str(r2['best_band']),
                role='brightest_distinct',
            ))
            used.add(sid2)
    return chosen


def build_synthetic_base_jd(results_dir, wit, apply_v5_filter=True, at_df=None):
    if wit.get('witness_type') == 'ideal_control':
        return S29.build_ideal_control_jd()
    sid = wit['source_id']; field = wit['field']; ra = wit['ra']; dec = wit['dec']
    gmag = wit['gaia_g_mag']; band = wit['band']

    if at_df is None:
        at = pd.read_csv(results_dir / 'asassn_times.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})
        sub = at[(at['gaia_source_id'] == sid) & (at['band'] == band)].copy()
    else:
        sub = at_df.copy()
    assert len(sub) >= 20, f'Too few ASAS-SN {band} epochs for {sid}: {len(sub)}'
    sub = sub.sort_values(['mjd', 'mag_err']).drop_duplicates(subset=['mjd'], keep='first').sort_values('mjd').reset_index(drop=True)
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

    # Strict usecols reading raw_gaia/ (never centroid_pos_al or g_flux!)
    aa = pd.read_csv(results_dir / 'raw_gaia' / f'{field}_{sid}_gaia_al.response', usecols=AA_SAFE, dtype={'source_id': str, 'transit_id': str})
    pp = pd.read_csv(results_dir / 'raw_gaia' / f'{field}_{sid}_gaia_g.response', usecols=PP_SAFE, dtype={'source_id': str, 'transit_id': str})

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
            if apply_v5_filter:
                if not D30.is_clean_ccd_flag_v5(cf):
                    continue
            else:
                if (cf & 15) not in (0, 4, 9) or (cf & (32 | 1024)):
                    continue
            sel.append((t[i], phi[i], 1.0 / sig[i] ** 2))
        min_req = D30.MIN_AF_CCDS_V5 if apply_v5_filter else 1
        if len(sel) < min_req:
            continue
        wt = sum(x[2] for x in sel)
        tbar = sum(x[0] * x[2] for x in sel) / wt
        ang = math.atan2(sum(math.sin(x[1]) * x[2] for x in sel), sum(math.cos(x[1]) * x[2] for x in sel))
        al_rows.append(dict(
            transit_id=str(r.transit_id), t=tbar, t_native=tbar - corr / DAY_NS,
            w=0.0, sigma=math.sqrt(1.0 / wt), sin=math.sin(ang), cos=math.cos(ang),
            parallax_factor_al=float(r.parallax_factor_al), parallax_factor_ac=float(r.parallax_factor_ac),
            agis_source_excess_noise=en, n_ccd=len(sel),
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
        sid, f'SIM_{field}', od, gp, ga,
        floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
        meta=dict(field=field, agis_source_excess_noise_mas=e_agis, e_agis_mas=e_agis,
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


def synthesize_trial(jd, e_agis, row):
    if row['truth'] == 'single_nonagis_glitch':
        u = rng(f"{row['source_id']}_{row['trial']}")
        swa_eff = np.hypot(jd.swa, e_agis)
        ratios, fluxes = {}, {}
        for s in jd.streams:
            ratios[s.name] = np.ones_like(s.t)
            fluxes[s.name] = 1.0 + u.normal(0.0, s.sf)
        wa = u.normal(0.0, swa_eff)
        al_shift = np.zeros_like(jd.ta)
        # Pick 1 transit closest to true_t0 and mark it as synthetic 0x210 (528) non-AGIS glitch
        idx = int(np.argmin(np.abs(jd.ta - float(row['true_t0']))))
        glitch_mask = np.zeros(len(jd.ta), dtype=bool)
        glitch_mask[idx] = True
        al_shift[idx] = 15.0  # +15 mas spurious centroid jump (like transit 117411436704600158)
        wa[idx] += 15.0
        # Corresponding -3.5% G dip on that exact transit
        g_idx = int(np.argmin(np.abs(jd.streams[1].t - jd.ta[idx])))
        ratios['Gaia_G'][g_idx] = 0.965
        fluxes['Gaia_G'][g_idx] -= 0.035
        return dict(ratios=ratios, fluxes=fluxes, wa=wa, al_shift=al_shift, glitch_mask=glitch_mask, glitch_g_idx=np.array([g_idx]))
    syn = S29.synthesize(jd, e_agis, row)
    syn['glitch_mask'] = np.zeros(len(jd.ta), dtype=bool)
    syn['glitch_g_idx'] = np.array([-1])
    return syn


def build_draws(witnesses):
    rows = []
    for w in witnesses:
        sid = w['source_id']; field = w['field']; t0c = float(w['t0_tcb']); te = float(w['tE_days'])
        fs_c = float(w['f_frac_16as'])
        u = rng(f'draws_{sid}')
        for th in (1.0, 2.0, 4.0, 10.0):
            for rep in range(2):
                rows.append(dict(
                    field=field, source_id=sid, witness_role=w['role'], band=w['band'],
                    f_frac_16as=fs_c, fs_ground=1.0,
                    trial=f'ellis_bright_th{int(th)}_{rep}', suite='sim_ellis_bright', truth='ellis_bright',
                    true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                    true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2 * math.pi)),
                    true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=th,
                    sign=1.0 if rep == 0 else -1.0, amp=0.0,
                ))
        for th in (4.0, 10.0):
            rows.append(dict(
                field=field, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=fs_c,
                trial=f'ellis_crowded_th{int(th)}', suite='sim_ellis_crowded', truth='ellis_crowded',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2 * math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=th,
                sign=1.0, amp=0.0,
            ))
            rows.append(dict(
                field=field, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'ellis_dim_wing_th{int(th)}', suite='sim_ellis_dim_wing', truth='ellis_dim_wing',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=float(u.uniform(1.15, 1.85)), true_phi=float(u.uniform(0, 2 * math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=th,
                sign=1.0, amp=0.0,
            ))
        for rep in range(2):
            rows.append(dict(
                field=field, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'pure_null_{rep}', suite='null_pure', truth='pure_null',
                true_t0=t0c, true_tE=te, true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0,
                sign=1.0, amp=0.0,
            ))
            rows.append(dict(
                field=field, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'point_{rep}', suite='alt_point', truth='point',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2 * math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=float(u.choice([4.0, 10.0])),
                sign=1.0 if rep == 0 else -1.0, amp=0.0,
            ))
            rows.append(dict(
                field=field, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'smooth_{rep}', suite='alt_smooth_bump', truth='smooth_bump',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0,
                sign=1.0, amp=float(0.8 if rep == 0 else -0.4),
            ))
            rows.append(dict(
                field=field, source_id=sid, witness_role=w['role'], band=w['band'],
                f_frac_16as=fs_c, fs_ground=1.0,
                trial=f'compound_{rep}', suite='alt_compound', truth='compound_point_scan_drift',
                true_t0=float(t0c + u.uniform(-8, 8)), true_tE=te,
                true_u0=float(u.uniform(0.10, 0.35)), true_phi=float(u.uniform(0, 2 * math.pi)),
                true_piE=float(u.uniform(0.05, 0.35)), true_thetaE=float(u.choice([4.0, 10.0])),
                sign=1.0 if rep == 0 else -1.0, amp=0.0,
            ))
        # New Phase 30 negative control: 1 synthetic non-AGIS 0x210 (528) transit glitch
        rows.append(dict(
            field=field, source_id=sid, witness_role=w['role'], band=w['band'],
            f_frac_16as=fs_c, fs_ground=1.0,
            trial='nonagis_glitch_0', suite='alt_single_nonagis_glitch', truth='single_nonagis_glitch',
            true_t0=t0c, true_tE=te, true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0,
            sign=1.0, amp=0.0,
        ))
    # Ideal high-SNR control
    ui = rng('ideal_ctrl_draws')
    for th in (4.0, 10.0):
        for rep in range(2):
            rows.append(dict(
                field='ideal', source_id='IDEAL_CTRL_0', witness_role='ideal_control', band='V',
                f_frac_16as=1.0, fs_ground=1.0,
                trial=f'ideal_ellis_th{int(th)}_{rep}', suite='sanity_ideal_ellis', truth='ellis_bright',
                true_t0=float(2760.0 + ui.uniform(-5, 5)), true_tE=120.0,
                true_u0=float(ui.uniform(0.12, 0.30)), true_phi=float(ui.uniform(0, 2 * math.pi)),
                true_piE=float(ui.uniform(0.05, 0.25)), true_thetaE=th,
                sign=1.0 if rep == 0 else -1.0, amp=0.0,
            ))
    for rep in range(2):
        rows.append(dict(
            field='ideal', source_id='IDEAL_CTRL_0', witness_role='ideal_control', band='V',
            f_frac_16as=1.0, fs_ground=1.0,
            trial=f'ideal_null_{rep}', suite='sanity_ideal_null', truth='pure_null',
            true_t0=2760.0, true_tE=120.0, true_u0=0.2, true_phi=0.0, true_piE=0.0, true_thetaE=0.0,
            sign=1.0, amp=0.0,
        ))
        rows.append(dict(
            field='ideal', source_id='IDEAL_CTRL_0', witness_role='ideal_control', band='V',
            f_frac_16as=1.0, fs_ground=1.0,
            trial=f'ideal_point_{rep}', suite='sanity_ideal_point', truth='point',
            true_t0=float(2760.0 + ui.uniform(-5, 5)), true_tE=120.0,
            true_u0=float(ui.uniform(0.12, 0.30)), true_phi=float(ui.uniform(0, 2 * math.pi)),
            true_piE=float(ui.uniform(0.05, 0.25)), true_thetaE=4.0 if rep == 0 else 10.0,
            sign=1.0 if rep == 0 else -1.0, amp=0.0,
        ))
    return pd.DataFrame(rows)


def _subset_jd_drop_mask(jd, drop_al_mask):
    keep = ~drop_al_mask
    s_opt = jd.streams[0]
    s_g = jd.streams[1]
    od = pd.DataFrame(dict(hjd=s_opt.t + 55197.0 + 2400000.5, t=s_opt.t, flux=s_opt.f, flux_err=s_opt.sf, p_e=s_opt.p_e, p_n=s_opt.p_n))
    g_keep = keep[:len(s_g.t)] if len(s_g.t) == len(keep) else np.ones(len(s_g.t), dtype=bool)
    gp = pd.DataFrame(dict(
        transit_id=jd.transit_id[keep], g_obs_time=s_g.t[g_keep],
        g_flux=s_g.f[g_keep], g_flux_error=s_g.sf[g_keep], p_e=s_g.p_e[g_keep], p_n=s_g.p_n[g_keep],
    ))
    ga = pd.DataFrame(dict(
        transit_id=jd.transit_id[keep], t=jd.ta[keep], t_native=jd.ta[keep],
        w=jd.wa[keep], sigma=jd.swa[keep], sin=jd.sin_a[keep], cos=jd.cos_a[keep],
        parallax_factor_al=jd.X[keep, 4], parallax_factor_ac=np.zeros(int(keep.sum())),
        agis_source_excess_noise=np.full(int(keep.sum()), jd.meta.get('e_agis_mas', 0.0)),
        p_e=jd.ae[keep], p_n=jd.an[keep],
    ))
    jd_sub = M19.build_joint_data(jd.source_id, jd.event, od, gp, ga, floor_f_gaia=0.0, floor_a_gaia=0.0, meta=dict(jd.meta))
    # Preserve exact uninflated errors (build_joint_data with floor=0 leaves sf/swa identical)
    jd_sub.streams[0].survey = s_opt.survey
    jd_sub.streams[0].band = s_opt.band
    jd_sub.ccd_df = jd.ccd_df[jd.ccd_df['transit_id'].isin(set(ga['transit_id'].astype(str)))].copy()
    return jd_sub


_WORKER_BASE = {}
_WORKER_CFG = None


def _init_worker(results_dir_str, witnesses_all):
    global _WORKER_BASE, _WORKER_CFG
    rd = pathlib.Path(results_dir_str)
    _WORKER_CFG = json.loads(P22_CFG.read_text())
    sids = {w['source_id'] for w in witnesses_all if w.get('witness_type') != 'ideal_control'}
    at = pd.read_csv(rd / 'asassn_times.csv', usecols=['gaia_source_id', 'band', 'mjd', 'mag_err'], dtype={'gaia_source_id': str})
    at = at[at['gaia_source_id'].isin(sids)]
    for w in witnesses_all:
        sid = w['source_id']
        if w.get('witness_type') == 'ideal_control':
            _WORKER_BASE[sid] = build_synthetic_base_jd(rd, w, apply_v5_filter=True)
        else:
            sub = at[(at['gaia_source_id'] == sid) & (at['band'] == w['band'])]
            _WORKER_BASE[sid] = build_synthetic_base_jd(rd, w, apply_v5_filter=True, at_df=sub)


def score_one(args):
    sim_dir, row, wit = args
    sim_dir = pathlib.Path(sim_dir)
    key = f"{row['source_id']}_{row['trial']}"
    jd0, _ = _WORKER_BASE[row['source_id']]
    with np.load(sim_dir / 'injections' / f'{key}.npz', allow_pickle=False) as z:
        wa = z['wa'].copy()
        fluxes = {'OGLE_I': z['f_ASASSN'].copy(), 'Gaia_G': z['f_Gaia_G'].copy()}
        glitch_mask = z['glitch_mask'].copy()
    jd = B19._apply_synthetic_to_jd(jd0, dict(wa=wa, fluxes=fluxes))
    jd.event = row['trial']
    cfg = _WORKER_CFG

    v4_diag_dchi2_al = float('nan')
    v4_diag_cand = False
    if row['truth'] == 'single_nonagis_glitch' and glitch_mask.any():
        t0_d = time.monotonic()
        res_v4 = D22.screen_joint_v4(jd, delta_chi2_min=25.0, cfg=cfg)
        v4_diag_dchi2_al = float(res_v4.get('dchi2_AL_null', float('nan')))
        v4_diag_cand = bool(res_v4.get('candidate', False))
        jd_v5 = _subset_jd_drop_mask(jd, glitch_mask)
        res = D30.screen_joint_v5(jd_v5, delta_chi2_min=25.0, cfg=cfg, fit_path=sim_dir / 'fits' / f'{key}.npz')
        dur = time.monotonic() - t0_d
    else:
        t0_d = time.monotonic()
        res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=sim_dir / 'fits' / f'{key}.npz')
        dur = time.monotonic() - t0_d
    return {
        **row, **res,
        'v4_diag_glitch_dchi2_AL': v4_diag_dchi2_al,
        'v4_diag_glitch_candidate': v4_diag_cand,
        'runner_seconds': round(dur, 3),
        'data_domain': 'SYNTHETIC_ONLY',
    }


def run(results_dir, workers=4, reuse_lock=False, max_new=None):
    rd = pathlib.Path(results_dir)
    B28.verify_sha_lock(rd, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(rd, 'STAGE_B_LOCK.sha256')

    sim_dir = rd / 'sim_gate'
    (sim_dir / 'injections').mkdir(parents=True, exist_ok=True)
    (sim_dir / 'fits').mkdir(parents=True, exist_ok=True)

    witnesses = pick_witnesses(rd)
    assert len(witnesses) >= 1, 'Expected at least 1 isolated joint-rich witness for Stage C'
    ideal_wit = dict(witness_type='ideal_control', field='ideal', source_id='IDEAL_CTRL_0', role='ideal_control', band='V', f_frac_16as=1.0, t0_tcb=2760, tE_days=120)
    witnesses_all = witnesses + [ideal_wit]
    wmap = {w['source_id']: w for w in witnesses_all}

    if reuse_lock and (sim_dir / 'SIM_LOCK.sha256').exists():
        B28.verify_sha_lock(sim_dir, 'SIM_LOCK.sha256')
        draws = pd.read_csv(sim_dir / 'draws.csv', dtype={'source_id': str})
        print(f'[SIM] Verified existing SIM_LOCK.sha256 ({len(draws)} trials).', flush=True)
    else:
        (sim_dir / 'witnesses.json').write_text(json.dumps(witnesses_all, indent=2) + '\n')
        draws = build_draws(witnesses)
        draws.to_csv(sim_dir / 'draws.csv', index=False)

        sids = {w['source_id'] for w in witnesses}
        at = pd.read_csv(rd / 'asassn_times.csv', usecols=['gaia_source_id', 'band', 'mjd', 'mag_err'], dtype={'gaia_source_id': str})
        at = at[at['gaia_source_id'].isin(sids)]
        base_cache = {}
        for w in witnesses_all:
            sid = w['source_id']
            if w.get('witness_type') == 'ideal_control':
                base_cache[sid] = build_synthetic_base_jd(rd, w, apply_v5_filter=True)
            else:
                base_cache[sid] = build_synthetic_base_jd(rd, w, apply_v5_filter=True, at_df=at[(at['gaia_source_id'] == sid) & (at['band'] == w['band'])])
        lock_lines = []
        for row in draws.to_dict('records'):
            jd0, e_agis = base_cache[row['source_id']]
            syn = synthesize_trial(jd0, e_agis, row)
            key = f"{row['source_id']}_{row['trial']}"
            p_npz = sim_dir / 'injections' / f'{key}.npz'
            np.savez_compressed(
                p_npz,
                wa=syn['wa'], al_shift=syn['al_shift'],
                f_ASASSN=syn['fluxes']['OGLE_I'], ratio_ASASSN=syn['ratios']['OGLE_I'],
                f_Gaia_G=syn['fluxes']['Gaia_G'], ratio_Gaia_G=syn['ratios']['Gaia_G'],
                glitch_mask=syn['glitch_mask'], glitch_g_idx=syn['glitch_g_idx'],
            )
            lock_lines.append(f'{S29.sha_file(p_npz)}  injections/{key}.npz\n')
        lock_lines.append(f'{S29.sha_file(sim_dir / "draws.csv")}  draws.csv\n')
        (sim_dir / 'SIM_LOCK.sha256').write_text(''.join(lock_lines))
        print(f'[SIM] Hash-locked {len(draws)} synthetic trials on {len(witnesses)} isolated witnesses + 1 ideal control.', flush=True)

    rec_dir = sim_dir / 'records'
    rec_dir.mkdir(parents=True, exist_ok=True)
    all_rows = draws.to_dict('records')
    cached_records = []
    todo_jobs = []
    for r in all_rows:
        key = f"{r['source_id']}_{r['trial']}"
        rp = rec_dir / f'{key}.json'
        if reuse_lock and rp.exists():
            cached_records.append(json.loads(rp.read_text()))
        else:
            todo_jobs.append((str(sim_dir), r, wmap[r['source_id']]))
    if max_new is not None:
        todo_jobs = todo_jobs[:max_new]
    print(f'[SIM] Cached records: {len(cached_records)}/{len(all_rows)}, running now: {len(todo_jobs)}', flush=True)

    records = list(cached_records)
    t_start = time.monotonic()
    if todo_jobs:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(str(rd), witnesses_all)) as ex:
            futs = [ex.submit(score_one, j) for j in todo_jobs]
            for i, f in enumerate(as_completed(futs), 1):
                rec = f.result()
                key = f"{rec['source_id']}_{rec['trial']}"
                (rec_dir / f'{key}.json').write_text(json.dumps(rec) + '\n')
                records.append(rec)
                if i % 8 == 0 or i == len(todo_jobs):
                    print(f'[SIM] Newly scored {i}/{len(todo_jobs)} (total {len(records)}/{len(all_rows)}, {time.monotonic() - t_start:.1f}s)', flush=True)

    if len(records) < len(all_rows):
        print(f'[SIM] Checkpoint saved: {len(records)}/{len(all_rows)} complete. Re-run with --reuse-lock to finish.', flush=True)
        return

    df = pd.DataFrame(records).sort_values(['field', 'source_id', 'suite', 'trial']).reset_index(drop=True)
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

    real_df = df[df['field'] != 'ideal']
    ideal_df = df[df['field'] == 'ideal']
    eb = real_df[real_df['suite'] == 'sim_ellis_bright']
    eb_410 = eb[eb['true_thetaE'].isin([4.0, 10.0])]
    eb_4 = eb[eb['true_thetaE'].eq(4.0)]
    ec = real_df[real_df['suite'] == 'sim_ellis_crowded']
    edw = real_df[real_df['suite'] == 'sim_ellis_dim_wing']
    gl = real_df[real_df['suite'] == 'alt_single_nonagis_glitch']
    neg_real = real_df[real_df['suite'].isin(['null_pure', 'alt_point', 'alt_smooth_bump', 'alt_compound', 'alt_single_nonagis_glitch'])]
    neg_ideal = ideal_df[ideal_df['suite'].isin(['sanity_ideal_null', 'sanity_ideal_point'])]
    pos_ideal = ideal_df[ideal_df['suite'] == 'sanity_ideal_ellis']

    all_errors = int(df['status'].ne('evaluated').sum())
    all_fp = int(neg_real['candidate'].sum()) + int(neg_ideal['candidate'].sum())
    eb_410_rate = float(eb_410['candidate'].sum()) / max(len(eb_410), 1)
    eb_4_rate = float(eb_4['candidate'].sum()) / max(len(eb_4), 1)
    ec_rate = float(ec['candidate'].sum()) / max(len(ec), 1)
    gl_v4_med = float(np.nanmedian(gl['v4_diag_glitch_dchi2_AL'])) if len(gl) else float('nan')
    gl_v5_med = float(np.nanmedian(gl['dchi2_AL_null'])) if len(gl) else float('nan')

    unblended_gate_pass = bool(all_errors == 0 and all_fp == 0 and eb_410_rate >= 0.50 and eb_4_rate >= 0.30)
    crowded_iso_gate_pass = bool(len(ec) > 0 and all_errors == 0 and all_fp == 0 and ec_rate >= 0.50)
    glitch_gate_pass = bool(len(gl) > 0 and int(gl['candidate'].sum()) == 0)
    real_data_unseal_allowed = bool(unblended_gate_pass and crowded_iso_gate_pass and glitch_gate_pass)

    meta = dict(
        data_domain='SYNTHETIC_VALIDATION_ON_REAL_ASASSN_V3_AND_GAIA_DR4_TIMING_ONLY_ZERO_REAL_FLUX_OR_CENTROID_READ',
        environment=dict(
            python=platform.python_version(), platform=platform.platform(),
            numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
            openblas_num_threads=os.environ.get('OPENBLAS_NUM_THREADS', ''),
            omp_num_threads=os.environ.get('OMP_NUM_THREADS', ''),
        ),
        detector='phase30_detector.screen_joint_v5 (GDR4 NSS cf in {0,8192}, n_ccd>=2; frozen v4 thresholds)',
        total_trials=int(len(df)),
        errors=all_errors,
        n_real_timing_witnesses=len(witnesses),
        witnesses=witnesses,
        sim_ellis_bright_all=f"{int(eb['candidate'].sum())}/{len(eb)}",
        sim_ellis_bright_th4_th10=f"{int(eb_410['candidate'].sum())}/{len(eb_410)}",
        sim_ellis_bright_th4=f"{int(eb_4['candidate'].sum())}/{len(eb_4)}",
        sim_ellis_crowded_f16_ge_0p80=f"{int(ec['candidate'].sum())}/{len(ec)}",
        sim_ellis_dim_wing=f"{int(edw['candidate'].sum())}/{len(edw)}",
        alt_single_nonagis_glitch_v5_fp=f"{int(gl['candidate'].sum())}/{len(gl)}",
        alt_single_nonagis_glitch_v4_diag_fp=f"{int(gl['v4_diag_glitch_candidate'].sum())}/{len(gl)}",
        alt_single_nonagis_glitch_median_dchi2_AL_v4_diag=round(gl_v4_med, 3),
        alt_single_nonagis_glitch_median_dchi2_AL_v5=round(gl_v5_med, 3),
        real_timing_neg_controls_fp=f"{int(neg_real['candidate'].sum())}/{len(neg_real)}",
        ideal_sanity_ellis=f"{int(pos_ideal['candidate'].sum())}/{len(pos_ideal)}",
        ideal_sanity_neg_fp=f"{int(neg_ideal['candidate'].sum())}/{len(neg_ideal)}",
        unblended_gate_pass=unblended_gate_pass,
        crowded_iso_gate_pass=crowded_iso_gate_pass,
        glitch_gate_pass=glitch_gate_pass,
        real_data_unseal_allowed=real_data_unseal_allowed,
        real_data_search='PENDING_UNSEAL' if real_data_unseal_allowed else 'NOT_RUN (blocked by Stage C validation gate)',
    )
    (sim_dir / 'summary.json').write_text(json.dumps(meta, indent=2) + '\n')
    print('\n=== PHASE 30 STAGE C SYNTHETIC VALIDATION COMPLETE ===', flush=True)
    print(summ_df.to_string(index=False), flush=True)
    print(json.dumps(meta, indent=2), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', type=pathlib.Path, default=pathlib.Path('03_validation/phase30/results'))
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--reuse-lock', action='store_true')
    ap.add_argument('--max-new', type=int, default=None)
    args = ap.parse_args()
    run(args.results, workers=args.workers, reuse_lock=args.reuse_lock, max_new=args.max_new)
