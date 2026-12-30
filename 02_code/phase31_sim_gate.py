"""Phase 31 Stage C: Hash-locked synthetic validation gate across BOTH V & g and 2015-2019 epochs.

ZERO real flux/mag/limit/centroid values are read:
  - Uses signal-blind cached Phase 30 receipts (`asassn_times.csv` + `raw_gaia/` via usecols=AA_SAFE/PP_SAFE).
  - Deterministically selects 8 distinct real-timing witnesses (1 V + 1 g per field across all 4 |b|=14° fields,
    all f_frac_16as >= 0.80), picking scarce g cells first to guarantee 8 unique source_ids and preferring
    newly unlocked stars outside Phase 30's 33 unsealed stars.
  - Hash-locks ALL 176 synthetic .npz injections + draws.csv into SIM_LOCK.sha256 strictly BEFORE scoring.
  - Unchanged pre-registered Detector v5 Go/No-Go gate thresholds (zero weakening).
"""
import argparse, hashlib, json, math, os, pathlib, platform, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
import scipy

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase19_blind as B19
import phase22_detector as D22
import phase28_stage_b as B28
import phase29_sim_gate as S29
import phase30_detector as D30
import phase30_sim_gate as S30

NS = 'phase31-full-mission-cached-v5-sim-20261229'
P22_CFG = S30.P22_CFG
FIELDS = S30.FIELDS
AA_SAFE = S30.AA_SAFE
PP_SAFE = S30.PP_SAFE
assert 'centroid_pos_al' not in AA_SAFE and 'g_flux' not in PP_SAFE


def rng(tag):
    seed = int.from_bytes(hashlib.sha256(f'{NS}:{tag}'.encode()).digest()[:8], 'big')
    return np.random.default_rng(seed)


def pick_witnesses(p30_dir, p31_dir):
    """Deterministically select 8 unique (field, band) real-timing witnesses (1 g + 1 V per field)."""
    wb = pd.read_csv(p31_dir / 'joint_qualified_window_bands.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})
    cohort = pd.read_csv(p30_dir / 'cohort_lock.csv', dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    wb = wb[wb['f_frac_16as'] >= 0.80].copy()
    wb['is_new'] = ~wb['p30_star_previously_unsealed'].astype(str).str.lower().isin(('true', '1'))
    wb['is_te120'] = wb['tE_days'].astype(int) == 120

    # Order cells so scarce g-band cells claim unique source_ids first
    cell_order = [(f, 'g') for f in ('G350p14', 'G010p14', 'G010m14', 'G350m14')] + [(f, 'V') for f in FIELDS]
    chosen = []
    used = set()
    for field, band in cell_order:
        sub = wb[(wb['field'] == field) & (wb['band'] == band) & (~wb['gaia_source_id'].isin(used))].copy()
        if sub.empty:
            continue
        sub = sub.sort_values(
            ['is_new', 'is_te120', 'al_outside', 'f_frac_16as', 'gaia_g_mag', 'gaia_source_id', 't0_tcb'],
            ascending=[False, False, False, False, True, True, True],
        )
        r = sub.iloc[0]
        sid = str(r['gaia_source_id'])
        m = cohort.loc[sid]
        chosen.append(dict(
            witness_type='real_timing',
            field=field,
            source_id=sid,
            asassn_star_id=str(r['asassn_star_id']),
            ra=float(m['gaia_ra']),
            dec=float(m['gaia_dec']),
            gaia_g_mag=float(m['gaia_g_mag']),
            f_frac_16as=float(r['f_frac_16as']),
            t0_tcb=int(r['t0_tcb']),
            tE_days=int(r['tE_days']),
            band=band,
            newly_unlocked=bool(r['is_new']),
            role=f'{band}_band_{"new" if bool(r["is_new"]) else "p30"}',
        ))
        used.add(sid)
    chosen.sort(key=lambda w: (FIELDS.index(w['field']), 0 if w['band'] == 'V' else 1))
    assert len({w['source_id'] for w in chosen}) == len(chosen), 'Duplicate witness source_id!'
    return chosen


def synthesize_trial(jd, e_agis, row):
    # Reuse exact physics & glitch synthesis, seeded deterministically under Phase 31 NS
    old_ns = S30.NS
    old_ns29 = S29.NS
    try:
        S30.NS = NS
        S29.NS = NS
        return S30.synthesize_trial(jd, e_agis, row)
    finally:
        S30.NS = old_ns
        S29.NS = old_ns29


def build_draws(witnesses):
    old_ns = S30.NS
    try:
        S30.NS = NS
        return S30.build_draws(witnesses)
    finally:
        S30.NS = old_ns


_WORKER_BASE = {}
_WORKER_CFG = None


def _init_worker(p30_dir_str, witnesses_all):
    global _WORKER_BASE, _WORKER_CFG
    p30_dir = pathlib.Path(p30_dir_str)
    _WORKER_CFG = json.loads(P22_CFG.read_text())
    sids = {w['source_id'] for w in witnesses_all if w.get('witness_type') != 'ideal_control'}
    at = pd.read_csv(p30_dir / 'asassn_times.csv', usecols=['gaia_source_id', 'band', 'mjd', 'mag_err'], dtype={'gaia_source_id': str})
    at = at[at['gaia_source_id'].isin(sids)]
    for w in witnesses_all:
        sid = w['source_id']
        if w.get('witness_type') == 'ideal_control':
            _WORKER_BASE[sid] = S30.build_synthetic_base_jd(p30_dir, w, apply_v5_filter=True)
        else:
            sub = at[(at['gaia_source_id'] == sid) & (at['band'] == w['band'])]
            _WORKER_BASE[sid] = S30.build_synthetic_base_jd(p30_dir, w, apply_v5_filter=True, at_df=sub)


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
        jd_v5 = S30._subset_jd_drop_mask(jd, glitch_mask)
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


def run(p30_dir, p31_dir, workers=4, reuse_lock=False):
    p30_dir = pathlib.Path(p30_dir)
    p31_dir = pathlib.Path(p31_dir)
    B28.verify_sha_lock(p30_dir, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(p30_dir, 'STAGE_B_LOCK.sha256')
    B28.verify_sha_lock(p31_dir, 'STAGE_B_LOCK.sha256')

    sim_dir = p31_dir / 'sim_gate'
    (sim_dir / 'injections').mkdir(parents=True, exist_ok=True)
    (sim_dir / 'fits').mkdir(parents=True, exist_ok=True)

    witnesses = pick_witnesses(p30_dir, p31_dir)
    assert len(witnesses) == 8, f'Expected 8 unique (field, band) witnesses, got {len(witnesses)}'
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
        at = pd.read_csv(p30_dir / 'asassn_times.csv', usecols=['gaia_source_id', 'band', 'mjd', 'mag_err'], dtype={'gaia_source_id': str})
        at = at[at['gaia_source_id'].isin(sids)]
        base_cache = {}
        for w in witnesses_all:
            sid = w['source_id']
            if w.get('witness_type') == 'ideal_control':
                base_cache[sid] = S30.build_synthetic_base_jd(p30_dir, w, apply_v5_filter=True)
            else:
                base_cache[sid] = S30.build_synthetic_base_jd(p30_dir, w, apply_v5_filter=True, at_df=at[(at['gaia_source_id'] == sid) & (at['band'] == w['band'])])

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
        print(f'[SIM] Hash-locked {len(draws)} synthetic trials on 8 unique (field, band) witnesses + 1 ideal control.', flush=True)
        for w in witnesses:
            print(f"  witness {w['field']} {w['band']} {w['source_id']} G={w['gaia_g_mag']:.2f} f16={w['f_frac_16as']:.3f} t0={w['t0_tcb']} tE={w['tE_days']} new={w['newly_unlocked']}", flush=True)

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
    print(f'[SIM] Cached records: {len(cached_records)}/{len(all_rows)}, running now: {len(todo_jobs)}', flush=True)

    records = list(cached_records)
    t_start = time.monotonic()
    if todo_jobs:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(str(p30_dir), witnesses_all)) as ex:
            futs = [ex.submit(score_one, j) for j in todo_jobs]
            for i, f in enumerate(as_completed(futs), 1):
                rec = f.result()
                key = f"{rec['source_id']}_{rec['trial']}"
                (rec_dir / f'{key}.json').write_text(json.dumps(rec) + '\n')
                records.append(rec)
                if i % 16 == 0 or i == len(todo_jobs):
                    print(f'[SIM] Newly scored {i}/{len(todo_jobs)} (total {len(records)}/{len(all_rows)}, {time.monotonic() - t_start:.1f}s)', flush=True)

    df = pd.DataFrame(records).sort_values(['field', 'band', 'source_id', 'suite', 'trial']).reset_index(drop=True)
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

    by_band = {}
    for band in ('V', 'g'):
        sb_eb = eb_410[eb_410['band'] == band]
        sb_ec = ec[ec['band'] == band]
        sb_dw = edw[edw['band'] == band]
        sb_neg = neg_real[neg_real['band'] == band]
        by_band[band] = dict(
            bright_th4_th10=f"{int(sb_eb['candidate'].sum())}/{len(sb_eb)}",
            crowded_f16_ge_0p80=f"{int(sb_ec['candidate'].sum())}/{len(sb_ec)}",
            dim_wing=f"{int(sb_dw['candidate'].sum())}/{len(sb_dw)}",
            neg_fp=f"{int(sb_neg['candidate'].sum())}/{len(sb_neg)}",
        )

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
        data_domain='SYNTHETIC_VALIDATION_ON_REAL_CACHED_P30_V_AND_G_TIMING_2015_2019_ZERO_REAL_FLUX_OR_CENTROID_READ',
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
        n_v_witnesses=sum(w['band'] == 'V' for w in witnesses),
        n_g_witnesses=sum(w['band'] == 'g' for w in witnesses),
        n_newly_unlocked_witnesses=sum(w['newly_unlocked'] for w in witnesses),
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
        by_band=by_band,
        unblended_gate_pass=unblended_gate_pass,
        crowded_iso_gate_pass=crowded_iso_gate_pass,
        glitch_gate_pass=glitch_gate_pass,
        real_data_unseal_allowed=real_data_unseal_allowed,
        real_data_search='PENDING_UNSEAL' if real_data_unseal_allowed else 'NOT_RUN (blocked by Stage C validation gate)',
    )
    (sim_dir / 'summary.json').write_text(json.dumps(meta, indent=2) + '\n')
    print('\n=== PHASE 31 STAGE C SYNTHETIC VALIDATION (V+g, 2015-2019) COMPLETE ===', flush=True)
    print(summ_df.to_string(index=False), flush=True)
    print(json.dumps(meta, indent=2), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--p30', type=pathlib.Path, default=pathlib.Path('03_validation/phase30/results'))
    ap.add_argument('--p31', type=pathlib.Path, default=pathlib.Path('03_validation/phase31/results'))
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--reuse-lock', action='store_true')
    args = ap.parse_args()
    run(args.p30, args.p31, workers=args.workers, reuse_lock=args.reuse_lock)
