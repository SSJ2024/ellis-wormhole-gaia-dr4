"""Phase 31 Stage D: Conditional one-shot full-mission (2015-2019) real-data search using frozen Detector v5.

ZERO new network requests. Reuses SHA-256-verified cached Phase 30 raw receipts (`archives/v0.30.0/`).
ONLY executes if Phase 30 STAGE_A_LOCK/STAGE_B_LOCK, Phase 31 STAGE_B_LOCK, Phase 31 SIM_LOCK ALL verify
AND Phase 31 sim_gate/summary.json has real_data_unseal_allowed == True.

Scores:
  1. ALL unique qualified (source_id, band) FULL_BAND_CURVE pairs (V and g separately).
  2. ALL unique qualified (source_id, band, t0_tcb, tE_days) locked ±3*tE windows.
Also runs non-gating secondary diagnostics:
  - Phase 31 astrometric-excess / unresolved-binary flags (`phase31_binary_diag.py`) across all full-band curves.
  - Legacy Detector v4 replay on candidates, dchi2_joint_point >= 10, top-10 by dchi2_joint_point,
    and top-5 by null_red_chi2_AL.
  - Exact reproducibility check against Phase 30's 33 previously scored full-band curves.
"""
import argparse, json, os, pathlib, platform, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
import scipy

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase19_models as M19
import phase22_detector as D22
import phase28_stage_b as B28
import phase29_real_search as R29
import phase30_detector as D30
import phase30_real_search as R30
import phase31_binary_diag as BD31

P22_CFG = R30.P22_CFG
FLOOR_F_G = R30.FLOOR_F_G
FLOOR_A_G = R30.FLOOR_A_G


def exact_one_sided_95_ub(n_stars):
    return R30.exact_one_sided_95_ub(n_stars)


def resolve_receipt_path(raw_dir, stem):
    """Return the winning HTTP 200 receipt path across base and _r1/_r2/_r3 retry files."""
    raw_dir = pathlib.Path(raw_dir)
    candidates = [raw_dir / f'{stem}.response'] + [raw_dir / f'{stem}_r{i}.response' for i in range(1, 5)]
    best_existing = None
    for resp in candidates:
        if not resp.exists():
            continue
        best_existing = resp
        meta = resp.with_suffix('.json')
        if meta.exists():
            info = json.loads(meta.read_text())
            if info.get('http') == 200 and not info.get('error'):
                return resp
    if best_existing is not None:
        return best_existing
    raise FileNotFoundError(f'No receipt found for {raw_dir}/{stem}')


def score_curve_task_p31(args):
    """Score one curve or window using retry-aware Gaia DR4 receipt resolution (frozen Detector v5)."""
    rd_str, out_str, task_type, field, sid, asid, band, f16, ra, dec, gmag, t0c, te = args
    rd = pathlib.Path(rd_str)
    out_dir = pathlib.Path(out_str)
    cfg = json.loads(P22_CFG.read_text())
    try:
        od_all, o_info = R29.load_asassn_real_band(
            rd / 'raw_asassn', field, sid, band, ra, dec,
            t0_ref=t0c if task_type == 'WINDOW_3TE' else None,
            tE_ref=te if task_type == 'WINDOW_3TE' else None,
        )
        if task_type == 'WINDOW_3TE':
            od = od_all[np.abs(od_all['t'] - t0c) <= 3.0 * te].reset_index(drop=True)
            tag = f'REAL_{field}_{band}_t0{t0c}_tE{te}'
            fit_name = f'{field}_{sid}_{band}_t0{t0c}_tE{te}.npz'
        else:
            od = od_all
            tag = f'REAL_{field}_{band}_FULL'
            fit_name = f'{field}_{sid}_{band}_FULL.npz'

        aa_path = resolve_receipt_path(rd / 'raw_gaia', f'{field}_{sid}_gaia_al')
        pp_path = resolve_receipt_path(rd / 'raw_gaia', f'{field}_{sid}_gaia_g')
        aa = pd.read_csv(aa_path, dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(pp_path, dtype={'source_id': str, 'transit_id': str})
        ga, gp, ccd, e_agis, n_agis, gstats = D30.load_gaia_real_v5(aa, pp, ra, dec)
        jd = M19.build_joint_data(
            sid, tag, od, gp, ga,
            floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
            meta=dict(field=field, band=band, f_frac_16as=f16, asassn_star_id=asid,
                      agis_source_excess_noise_mas=e_agis, e_agis_mas=e_agis, n_agis_ccds=n_agis,
                      data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4_V5'),
        )
        jd.streams[0].survey = 'ASASSN_V3'
        jd.streams[0].band = band
        jd.ccd_df = ccd
        fit_path = (out_dir / 'fits' / fit_name) if (task_type == 'FULL_BAND_CURVE') else None
        ts = time.monotonic()
        res = D30.screen_joint_v5(jd, delta_chi2_min=25.0, cfg=cfg, fit_path=fit_path)
        return dict(
            mode=task_type, field=field, gaia_source_id=sid, asassn_star_id=asid,
            band=band, t0_tcb='' if t0c is None else t0c, tE_days='' if te is None else te,
            f_frac_16as=f16, gaia_g_mag=gmag, n_ground_used=len(od),
            **o_info, **gstats, **res,
            runner_seconds=round(time.monotonic() - ts, 3),
            data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4_V5',
        )
    except Exception as e:
        return dict(
            mode=task_type, field=field, gaia_source_id=sid, asassn_star_id=asid,
            band=band, t0_tcb='' if t0c is None else t0c, tE_days='' if te is None else te,
            f_frac_16as=f16, gaia_g_mag=gmag, status='error', candidate=False,
            reject_stage=f'loader_error:{e}', dchi2_joint_point=float('nan'),
            data_domain='REAL_SKY_ASASSN_V3_AND_GAIA_DR4_V5',
        )


def run(p30_dir, p31_dir, workers=4, max_new_win=None):
    p30_dir = pathlib.Path(p30_dir)
    p31_dir = pathlib.Path(p31_dir)
    B28.verify_sha_lock(p30_dir, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(p30_dir, 'STAGE_B_LOCK.sha256')
    B28.verify_sha_lock(p31_dir, 'STAGE_B_LOCK.sha256')
    B28.verify_sha_lock(p31_dir / 'sim_gate', 'SIM_LOCK.sha256')
    sim_summary = json.loads((p31_dir / 'sim_gate' / 'summary.json').read_text())
    if not sim_summary.get('real_data_unseal_allowed'):
        raise RuntimeError('REFUSED: Phase 31 Stage C validation gate did not authorize unsealing!')

    out_dir = p31_dir / 'real_search'
    (out_dir / 'fits').mkdir(parents=True, exist_ok=True)

    cohort = pd.read_csv(p30_dir / 'cohort_lock.csv', dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    pairs_df = pd.read_csv(p31_dir / 'qualified_star_bands.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})
    wb_df = pd.read_csv(p31_dir / 'joint_qualified_window_bands.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})

    # Assert strict isolation floor preserved
    assert (pairs_df['f_frac_16as'] >= 0.80).all()
    assert (wb_df['f_frac_16as'] >= 0.80).all()

    p30_full = pd.read_csv(p30_dir / 'real_search' / 'real_full_band_scores.csv', dtype={'gaia_source_id': str})
    p30_sids = set(p30_full['gaia_source_id'])
    p30_pairs = {(str(r.gaia_source_id), str(r.band)) for r in p30_full.itertuples(index=False)}

    all_sids = set(cohort.index)
    qual_sids = sorted(set(pairs_df['gaia_source_id']))
    new_sids = sorted(set(qual_sids) - p30_sids)
    sealed_sids = sorted(all_sids - set(qual_sids))

    full_jobs = []
    for r in pairs_df.itertuples(index=False):
        field = str(r.field); sid = str(r.gaia_source_id); asid = str(r.asassn_star_id)
        band = str(r.band); f16 = float(r.f_frac_16as)
        m = cohort.loc[sid]
        full_jobs.append((str(p30_dir), str(out_dir), 'FULL_BAND_CURVE', field, sid, asid, band, f16, float(m['gaia_ra']), float(m['gaia_dec']), float(m['gaia_g_mag']), None, None))

    win_jobs = []
    for r in wb_df.itertuples(index=False):
        field = str(r.field); sid = str(r.gaia_source_id); asid = str(r.asassn_star_id)
        band = str(r.band); t0c = int(r.t0_tcb); te = int(r.tE_days); f16 = float(r.f_frac_16as)
        m = cohort.loc[sid]
        win_jobs.append((str(p30_dir), str(out_dir), 'WINDOW_3TE', field, sid, asid, band, f16, float(m['gaia_ra']), float(m['gaia_dec']), float(m['gaia_g_mag']), t0c, te))

    print(
        f'[REAL-31D] Total qualified isolated stars: {len(qual_sids)}/120 '
        f'(NEW={len(new_sids)}, P30_replayed={len(p30_sids)}, still_sealed={len(sealed_sids)}) | '
        f'{len(full_jobs)} full-band curves ({len(full_jobs) - len(p30_pairs)} new) + {len(win_jobs)} window-bands.',
        flush=True,
    )

    rec_full_dir = out_dir / 'records_full'
    rec_win_dir = out_dir / 'records_win'
    rec_full_dir.mkdir(parents=True, exist_ok=True)
    rec_win_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.monotonic()
    full_records = []
    todo_full = []
    for j in full_jobs:
        _, _, _, field, sid, _, band, _, _, _, _, _, _ = j
        rp = rec_full_dir / f'{field}_{sid}_{band}_FULL.json'
        if rp.exists():
            full_records.append(json.loads(rp.read_text()))
        else:
            todo_full.append(j)
    print(f'[REAL-FULL] cached={len(full_records)}/{len(full_jobs)}, todo={len(todo_full)}', flush=True)
    if todo_full:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(score_curve_task_p31, j) for j in todo_full]
            for i, f in enumerate(as_completed(futs), 1):
                rec = f.result()
                rec['p30_star_previously_unsealed'] = rec['gaia_source_id'] in p30_sids
                rec['p30_pair_previously_scored'] = (rec['gaia_source_id'], rec['band']) in p30_pairs
                rp = rec_full_dir / f"{rec['field']}_{rec['gaia_source_id']}_{rec['band']}_FULL.json"
                rp.write_text(json.dumps(rec) + '\n')
                full_records.append(rec)
                if i % 30 == 0 or i == len(todo_full):
                    print(f'[REAL-FULL] {i}/{len(todo_full)} new (total {len(full_records)}/{len(full_jobs)}, {time.monotonic() - t_start:.1f}s)', flush=True)

    win_records = []
    todo_win = []
    for j in win_jobs:
        _, _, _, field, sid, _, band, _, _, _, _, t0c, te = j
        rp = rec_win_dir / f'{field}_{sid}_{band}_t0{t0c}_tE{te}.json'
        if rp.exists():
            win_records.append(json.loads(rp.read_text()))
        else:
            todo_win.append(j)
    print(f'[REAL-WIN] cached={len(win_records)}/{len(win_jobs)}, todo={len(todo_win)}', flush=True)
    if max_new_win is not None:
        todo_win = todo_win[:max_new_win]
    if todo_win:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(score_curve_task_p31, j) for j in todo_win]
            for i, f in enumerate(as_completed(futs), 1):
                rec = f.result()
                rec['p30_star_previously_unsealed'] = rec['gaia_source_id'] in p30_sids
                rec['p30_pair_previously_scored'] = (rec['gaia_source_id'], rec['band']) in p30_pairs
                rp = rec_win_dir / f"{rec['field']}_{rec['gaia_source_id']}_{rec['band']}_t0{rec['t0_tcb']}_tE{rec['tE_days']}.json"
                rp.write_text(json.dumps(rec) + '\n')
                win_records.append(rec)
                if i % 60 == 0 or i == len(todo_win):
                    print(f'[REAL-WIN] {i}/{len(todo_win)} new (total {len(win_records)}/{len(win_jobs)}, {time.monotonic() - t_start:.1f}s)', flush=True)

    if len(full_records) < len(full_jobs) or len(win_records) < len(win_jobs):
        print(f'[REAL-31D] Checkpoint saved: full={len(full_records)}/{len(full_jobs)}, win={len(win_records)}/{len(win_jobs)}. Re-run to finish.', flush=True)
        return

    df_full = pd.DataFrame(full_records).sort_values(['field', 'gaia_source_id', 'band']).reset_index(drop=True)
    df_win = pd.DataFrame(win_records).sort_values(['field', 'gaia_source_id', 'band', 't0_tcb', 'tE_days']).reset_index(drop=True)
    df_full.to_csv(out_dir / 'real_full_band_scores.csv', index=False)
    df_win.to_csv(out_dir / 'real_window_scores.csv', index=False)

    # 1. Cross-check reproducibility on all 33 Phase 30 previously scored full-band curves
    p30_check = df_full[df_full['p30_pair_previously_scored']].merge(
        p30_full[['gaia_source_id', 'band', 'dchi2_joint_point', 'null_chi2_AL', 'candidate']],
        on=['gaia_source_id', 'band'], suffixes=('_p31', '_p30'),
    )
    max_diff_pt = float(np.nanmax(np.abs(p30_check['dchi2_joint_point_p31'] - p30_check['dchi2_joint_point_p30'])))
    max_diff_al = float(np.nanmax(np.abs(p30_check['null_chi2_AL_p31'] - p30_check['null_chi2_AL_p30'])))
    exact_cand_agree = bool((p30_check['candidate_p31'] == p30_check['candidate_p30']).all())

    # 2. Secondary diagnostic: astrometric-excess / unresolved-binary flags across ALL full-band curves
    bdiag_rows = []
    for r in df_full.to_dict('records'):
        d = BD31.classify_astrometric_excess(r)
        bdiag_rows.append(dict(
            field=r['field'], gaia_source_id=r['gaia_source_id'], band=r['band'],
            gaia_g_mag=r['gaia_g_mag'], f_frac_16as=r['f_frac_16as'],
            p30_star_previously_unsealed=r['p30_star_previously_unsealed'],
            n_AL=r.get('n_AL', 0), e_agis_mas=r.get('e_agis_mas', 0.0),
            null_chi2_AL=r.get('null_chi2_AL', np.nan),
            dchi2_AL_null=r.get('dchi2_AL_null', np.nan),
            dchi2_ground_null=r.get('dchi2_ground_null', np.nan),
            dchi2_G_null=r.get('dchi2_G_null', np.nan),
            dchi2_joint_point=r.get('dchi2_joint_point', np.nan),
            ellis_tE=r.get('ellis_tE', np.nan), point_tE=r.get('point_tE', np.nan),
            candidate=bool(r.get('candidate', False)), reject_stage=r.get('reject_stage', ''),
            **d,
        ))
    df_bdiag = pd.DataFrame(bdiag_rows).sort_values('null_red_chi2_AL', ascending=False).reset_index(drop=True)
    df_bdiag.to_csv(out_dir / 'binary_diagnostic_flags.csv', index=False)

    # 3. Secondary diagnostic: legacy Detector v4 replay on candidates, dchi2_pt >= 10, top-10 dchi2_pt, top-5 null_red_chi2_AL
    cand_or_hi = df_full[(df_full['candidate'] == True) | (df_full['dchi2_joint_point'] >= 10.0)]
    top10 = df_full.sort_values('dchi2_joint_point', ascending=False).head(10)
    top5_al = df_bdiag.head(5)[['field', 'gaia_source_id', 'band']]
    diag_keys = sorted(
        {(str(r.field), str(r.gaia_source_id), str(r.band)) for r in pd.concat([cand_or_hi[['field', 'gaia_source_id', 'band']], top10[['field', 'gaia_source_id', 'band']], top5_al]).itertuples(index=False)}
    )
    cfg = json.loads(P22_CFG.read_text())
    diag_rows = []
    for field, sid, band in diag_keys:
        m = cohort.loc[sid]
        ra, dec = float(m['gaia_ra']), float(m['gaia_dec'])
        od, _ = R29.load_asassn_real_band(p30_dir / 'raw_asassn', field, sid, band, ra, dec)
        aa = pd.read_csv(resolve_receipt_path(p30_dir / 'raw_gaia', f'{field}_{sid}_gaia_al'), dtype={'source_id': str, 'transit_id': str})
        pp = pd.read_csv(resolve_receipt_path(p30_dir / 'raw_gaia', f'{field}_{sid}_gaia_g'), dtype={'source_id': str, 'transit_id': str})
        ga4, gp4, ccd4, e4, n4 = R30.load_gaia_legacy_v4_from_df(aa, pp, ra, dec)
        jd4 = M19.build_joint_data(
            sid, f'V4DIAG_{field}_{band}', od, gp4, ga4,
            floor_f_gaia=FLOOR_F_G, floor_a_gaia=FLOOR_A_G,
            meta=dict(agis_source_excess_noise_mas=e4, e_agis_mas=e4, n_agis_ccds=n4),
        )
        jd4.streams[0].survey = 'ASASSN_V3'; jd4.streams[0].band = band; jd4.ccd_df = ccd4
        r4 = D22.screen_joint_v4(jd4, delta_chi2_min=25.0, cfg=cfg)
        v5r = df_full[(df_full['gaia_source_id'] == sid) & (df_full['band'] == band)].iloc[0]
        bdr = df_bdiag[(df_bdiag['gaia_source_id'] == sid) & (df_bdiag['band'] == band)].iloc[0]
        diag_rows.append(dict(
            field=field, gaia_source_id=sid, band=band, gaia_g_mag=float(m['gaia_g_mag']),
            f_frac_16as=float(v5r['f_frac_16as']),
            newly_unlocked_star=bool(sid not in p30_sids),
            n_ga_v4=len(ga4), n_ga_v5=int(v5r['n_AL']),
            v4_null_chi2_AL=round(float(r4['null_chi2_AL']), 3), v5_null_chi2_AL=round(float(v5r['null_chi2_AL']), 3),
            v4_dchi2_AL_null=round(float(r4['dchi2_AL_null']), 3), v5_dchi2_AL_null=round(float(v5r['dchi2_AL_null']), 3),
            v4_dchi2_G_null=round(float(r4['dchi2_G_null']), 3), v5_dchi2_G_null=round(float(v5r['dchi2_G_null']), 3),
            v4_dchi2_grd_null=round(float(r4['dchi2_ground_null']), 3), v5_dchi2_grd_null=round(float(v5r['dchi2_ground_null']), 3),
            v4_dchi2_joint_pt=round(float(r4['dchi2_joint_point']), 3), v5_dchi2_joint_pt=round(float(v5r['dchi2_joint_point']), 3),
            v4_candidate=bool(r4['candidate']), v5_candidate=bool(v5r['candidate']),
            v4_reject=str(r4['reject_stage']), v5_reject=str(v5r['reject_stage']),
            binary_diag_reasons=str(bdr['binary_diag_reasons']),
        ))
    pd.DataFrame(diag_rows).to_csv(out_dir / 'v4_diagnostic_comparison.csv', index=False)

    # 4. Separate clean summaries for newly unlocked Phase 31 cohort vs combined unique sample
    df_full_new = df_full[~df_full['p30_star_previously_unsealed']]
    df_full_new_pairs = df_full[~df_full['p30_pair_previously_scored']]
    cand_stars_total = sorted(set(df_full[df_full['candidate']]['gaia_source_id']) | set(df_win[df_win['candidate']]['gaia_source_id']))
    cand_stars_new = [s for s in cand_stars_total if s not in p30_sids]

    ub95_total = exact_one_sided_95_ub(len(qual_sids)) if not cand_stars_total else None
    ub95_new = exact_one_sided_95_ub(len(new_sids)) if not cand_stars_new else None

    summary = dict(
        data_domain='REAL_SKY_CACHED_P30_ASASSN_V3_AND_GAIA_DR4_WINDOWS_99_ONE_SHOT_FROZEN_V5',
        network_requests=0,
        environment=dict(
            python=platform.python_version(), platform=platform.platform(),
            numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
            openblas_num_threads=os.environ.get('OPENBLAS_NUM_THREADS', ''),
            omp_num_threads=os.environ.get('OMP_NUM_THREADS', ''),
        ),
        detector='phase30_detector.screen_joint_v5 (GDR4 NSS cf in {0,8192}, n_ccd>=2; frozen v4 thresholds, delta_chi2_min=25.0)',
        total_unique_stars_scored=len(qual_sids),
        newly_unlocked_stars_scored=len(new_sids),
        p30_replayed_stars=len(p30_sids),
        sealed_stars_remaining=len(sealed_sids),
        full_band_curves_scored_total=len(df_full),
        full_band_curves_new_pairs=len(df_full_new_pairs),
        full_band_curves_new_stars=len(df_full_new),
        full_band_errors=int(df_full['status'].ne('evaluated').sum()),
        full_band_candidates_total=int(df_full['candidate'].sum()),
        window_bands_scored_total=len(df_win),
        window_bands_errors=int(df_win['status'].ne('evaluated').sum()),
        window_bands_candidates_total=int(df_win['candidate'].sum()),
        candidate_stars_total=len(cand_stars_total),
        candidate_stars_new=len(cand_stars_new),
        exact_onesided_95_iid_ub_total=round(ub95_total, 5) if ub95_total is not None else None,
        exact_onesided_95_iid_ub_total_pct=round(100.0 * ub95_total, 2) if ub95_total is not None else None,
        exact_onesided_95_iid_ub_new_only=round(ub95_new, 5) if ub95_new is not None else None,
        exact_onesided_95_iid_ub_new_only_pct=round(100.0 * ub95_new, 2) if ub95_new is not None else None,
        full_band_reject_stages=df_full['reject_stage'].value_counts().to_dict(),
        window_band_reject_stages=df_win['reject_stage'].value_counts().to_dict(),
        full_band_by_band_candidates={b: int(g['candidate'].sum()) for b, g in df_full.groupby('band')},
        full_band_by_band_counts={b: int(len(g)) for b, g in df_full.groupby('band')},
        p30_33curve_repro_check=dict(
            curves_checked=len(p30_check),
            exact_candidate_agreement=exact_cand_agree,
            max_abs_diff_dchi2_joint_point=round(max_diff_pt, 6),
            max_abs_diff_null_chi2_AL=round(max_diff_al, 6),
        ),
        binary_excess_diagnostic=dict(
            curves_flagged_any=int(df_bdiag['flag_binary_excess_diag'].sum()),
            unique_stars_flagged_any=int(df_bdiag[df_bdiag['flag_binary_excess_diag']]['gaia_source_id'].nunique()),
            flag_high_null_red_al=int(df_bdiag['flag_high_null_red_al'].sum()),
            flag_high_e_agis=int(df_bdiag['flag_high_e_agis'].sum()),
            flag_al_only_te_cap=int(df_bdiag['flag_al_only_te_cap'].sum()),
            max_null_red_chi2_AL=round(float(df_bdiag['null_red_chi2_AL'].max()), 3),
        ),
        v4_diagnostic_curves=len(diag_rows),
        v4_diagnostic_candidates=sum(d['v4_candidate'] for d in diag_rows),
        v4_suppressed_null_chi2_gt10x=sum(
            (d['v5_null_chi2_AL'] > 0 and d['v4_null_chi2_AL'] / d['v5_null_chi2_AL'] >= 10.0)
            for d in diag_rows
        ),
        survey_ready=False,
        detection_claim=False if not cand_stars_total else 'PENDING_INDEPENDENT_VETTING',
    )
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== PHASE 31 STAGE D FULL-MISSION REAL-DATA SEARCH COMPLETE ===', flush=True)
    print(json.dumps(summary, indent=2), flush=True)
    if diag_rows:
        print('\n--- Top residual / v4 diagnostic comparison ---')
        print(pd.DataFrame(diag_rows).to_string(index=False))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--p30', type=pathlib.Path, default=pathlib.Path('03_validation/phase30/results'))
    ap.add_argument('--p31', type=pathlib.Path, default=pathlib.Path('03_validation/phase31/results'))
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--max-new-win', type=int, default=None)
    args = ap.parse_args()
    run(args.p30, args.p31, workers=args.workers, max_new_win=args.max_new_win)
