"""Phase 34 two-step analysis: lock blind outputs FIRST, then join hidden truth and decide.

Step 1 (`--lock-only`): reads blind_inputs/ + shard record directories ONLY (zero truth access),
checks completeness and input-hash consistency, writes raw_scores_blind.csv, unfinished_jobs.csv,
LOCK_STATUS.json, and SCORES_LOCK.sha256.

Step 2 (`--evaluate`): verifies BLIND_INPUT_LOCK.sha256, SCORES_LOCK.sha256, and TRUTH_LOCK.sha256,
joins hidden truth on opaque_trial_id, computes matched/unmatched recovery, 9-row table, paired
differences, 10,000-draw stratified bootstrap, leave-one-field-out check, exact one-sided 95%
IID bounds for zero-flag controls, decision rule, and paired recovery plot (SVG + PNG).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import shutil
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase28_stage_b as B28
import phase32_common as C32
import phase34_prepare as P34

BOOTSTRAP_NS = 'ellis-p34-bootstrap-v1'
N_BOOT = 10_000
BENCHMARK_RATE = 0.30

TRIAL_LABELS = {
    'bright_ref_120': 'Bright ref (anchored, 120 d)',
    'bright_late_120': 'Bright late (random, 120 d)*',
    'bright_late_60': 'Bright late (random, 60 d)',
    'bright_late_30': 'Bright late (random, 30 d)',
    'bright_early_120': 'Bright early (random, 120 d)',
    'dim_wing_late_120': 'Dim wing late (u0 1.15–1.85, 120 d)',
    'pure_null': 'Pure noise control',
    'point_late_120': 'Point lens control (late, 120 d)',
    'compound_late_120': 'Point + scan drift control (120 d)',
}


def lock_blind_outputs(
    blind_dir: str | pathlib.Path,
    shards_root: str | pathlib.Path,
    out_dir: str | pathlib.Path,
) -> dict:
    blind_dir = pathlib.Path(blind_dir)
    shards_root = pathlib.Path(shards_root)
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    flagged_fits_out = out_dir / 'flagged_fits'
    flagged_fits_out.mkdir(exist_ok=True)

    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    blind_lock_sha = P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')
    jobs = pd.read_csv(
        blind_dir / 'blind_jobs.csv',
        dtype={'job_key': str, 'base_job_key': str, 'opaque_trial_id': str,
               'gaia_source_id': str, 'ztf_oid': str, 't0_tcb': str, 'tE_days': str},
    )
    expected_keys = set(jobs['job_key'])
    assert len(expected_keys) == len(jobs) == 18594 or len(expected_keys) == len(jobs)

    records = []
    seen_keys: set[str] = set()
    dup_keys: list[str] = []
    shard_lock_mismatches: list[str] = []

    rec_files = sorted(shards_root.rglob('records/*.json'))
    for rf in rec_files:
        shard_dir = rf.parent.parent
        slock_p = shard_dir / 'SHARD_INPUT_LOCK.json'
        if slock_p.is_file():
            slock = json.loads(slock_p.read_text())
            if slock.get('blind_input_lock_sha256') != blind_lock_sha:
                shard_lock_mismatches.append(str(slock_p))
                continue
        else:
            shard_lock_mismatches.append(f'MISSING:{slock_p}')
            continue
        rec = json.loads(rf.read_text())
        jk = str(rec['job_key'])
        if jk in seen_keys:
            dup_keys.append(jk)
            continue
        seen_keys.add(jk)
        records.append(rec)
        if bool(rec.get('candidate', False)) and rec.get('saved_fit'):
            src_fit = shard_dir / rec['saved_fit']
            if src_fit.is_file():
                shutil.copy2(src_fit, flagged_fits_out / src_fit.name)

    missing_keys = sorted(expected_keys - seen_keys)
    extra_keys = sorted(seen_keys - expected_keys)
    unfinished_df = jobs[jobs['job_key'].isin(missing_keys)].copy()
    unfinished_df.to_csv(out_dir / 'unfinished_jobs.csv', index=False)

    if records:
        df = pd.DataFrame(records).sort_values(['field', 'opaque_trial_id', 'job_key']).reset_index(drop=True)
    else:
        df = pd.DataFrame(columns=['job_key', 'opaque_trial_id', 'field', 'gaia_source_id', 'mode', 'status', 'candidate'])
    df.to_csv(out_dir / 'raw_scores_blind.csv', index=False)

    # Also copy any non-evaluated/error summary
    n_eval = int(df['status'].eq('evaluated').sum()) if len(df) else 0
    n_err = int(df['status'].ne('evaluated').sum()) if len(df) else 0
    n_flags = int(df['candidate'].fillna(False).astype(bool).sum()) if len(df) else 0

    status = {
        'blind_input_lock_sha256': blind_lock_sha,
        'expected_jobs': len(expected_keys),
        'received_jobs': len(df),
        'evaluated_jobs': n_eval,
        'error_or_unevaluable_jobs': n_err,
        'missing_jobs': len(missing_keys),
        'extra_jobs': len(extra_keys),
        'duplicate_jobs': len(dup_keys),
        'shard_lock_mismatches': sorted(set(shard_lock_mismatches)),
        'flags_any_blind': n_flags,
        'job_parity_ok': (
            len(missing_keys) == 0
            and len(extra_keys) == 0
            and len(dup_keys) == 0
            and len(shard_lock_mismatches) == 0
        ),
        'all_jobs_evaluated': (len(missing_keys) == 0 and len(extra_keys) == 0 and n_eval == len(expected_keys)),
    }
    (out_dir / 'LOCK_STATUS.json').write_text(json.dumps(status, indent=2) + '\n')
    lock_files = ['raw_scores_blind.csv', 'unfinished_jobs.csv', 'LOCK_STATUS.json']
    (out_dir / 'SCORES_LOCK.sha256').write_text(
        ''.join(f'{P34.sha256_file(out_dir / f)}  {f}\n' for f in lock_files)
    )
    print('[ANALYZE] Blind outputs locked BEFORE truth join:', json.dumps(status, indent=2), flush=True)
    return status


def _bootstrap_indices(field_names: list[str], stars_per_field: dict[str, int], n_boot: int = N_BOOT) -> np.ndarray:
    """Return integer array of shape (n_boot, n_fields, k) resampling whole stars within each field."""
    seed = int.from_bytes(hashlib.sha256(BOOTSTRAP_NS.encode('ascii')).digest()[:8], 'big')
    rng = np.random.default_rng(seed)
    k = max(stars_per_field.values())
    idx = np.zeros((n_boot, len(field_names), k), dtype=np.int64)
    for fi, f in enumerate(field_names):
        n_s = stars_per_field[f]
        idx[:, fi, :] = rng.integers(0, n_s, size=(n_boot, k))
    return idx


def evaluate_with_truth(
    blind_dir: str | pathlib.Path,
    truth_dir: str | pathlib.Path,
    out_dir: str | pathlib.Path,
    field_weights_path: str | pathlib.Path = P34.P34_DIR / 'field_weights.json',
    n_boot: int = N_BOOT,
) -> dict:
    blind_dir = pathlib.Path(blind_dir)
    truth_dir = pathlib.Path(truth_dir)
    out_dir = pathlib.Path(out_dir)

    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    B28.verify_sha_lock(out_dir, 'SCORES_LOCK.sha256')
    B28.verify_sha_lock(truth_dir, 'TRUTH_LOCK.sha256')

    blind_lock_sha = P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')
    lock_status = json.loads((out_dir / 'LOCK_STATUS.json').read_text())
    truth_manifest = json.loads((truth_dir / 'truth_manifest.json').read_text())
    lock_valid = (
        lock_status.get('blind_input_lock_sha256') == blind_lock_sha
        and truth_manifest.get('blind_input_lock_sha256') == blind_lock_sha
    )

    jobs = pd.read_csv(
        blind_dir / 'blind_jobs.csv',
        dtype={'job_key': str, 'opaque_trial_id': str, 'gaia_source_id': str, 'ztf_oid': str},
    )
    scores = pd.read_csv(
        out_dir / 'raw_scores_blind.csv',
        dtype={'job_key': str, 'opaque_trial_id': str, 'gaia_source_id': str, 'ztf_oid': str},
    )
    truth = pd.read_csv(
        truth_dir / 'truth_hidden.csv',
        dtype={'opaque_trial_id': str, 'gaia_source_id': str},
    )
    fw_raw = json.loads(pathlib.Path(field_weights_path).read_text())['fields']

    # Check blinding / ID join integrity
    assert set(truth['opaque_trial_id']) == set(jobs['opaque_trial_id'])
    j_expected_counts = jobs.groupby('opaque_trial_id').size().to_dict()
    scores['candidate_bool'] = scores['candidate'].fillna(False).map(
        lambda v: v if isinstance(v, bool) else str(v).strip().lower() in ('true', '1')
    )
    merged = scores.merge(
        truth,
        on=['opaque_trial_id', 'field', 'gaia_source_id'],
        how='left',
        validate='many_to_one',
    )
    if merged['trial_kind'].isna().any():
        raise RuntimeError('Truth join mismatch on opaque_trial_id / field / gaia_source_id')

    # Per-job match flag for Ellis trials
    is_ellis = merged['trial_kind'].isin(P34.ELLIS_KINDS)
    t0_fit = pd.to_numeric(merged.get('ellis_t0', np.nan), errors='coerce')
    t0_true = pd.to_numeric(merged['true_t0'], errors='coerce')
    te_true = pd.to_numeric(merged['true_tE'], errors='coerce')
    merged['matched_flag'] = (
        is_ellis
        & merged['status'].eq('evaluated')
        & merged['candidate_bool']
        & np.isfinite(t0_fit)
        & ((t0_fit - t0_true).abs() <= 0.5 * te_true)
    )
    merged['unmatched_flag'] = (
        is_ellis
        & merged['candidate_bool']
        & ~merged['matched_flag']
    )

    scores_by_tid = {tid: g for tid, g in merged.groupby('opaque_trial_id')}
    outcome_rows = []
    for tr in truth.to_dict('records'):
        tid = tr['opaque_trial_id']
        n_assigned = int(j_expected_counts[tid])
        g = scores_by_tid.get(tid)
        if g is None or len(g) == 0:
            n_rec = 0; n_eval = 0; n_err = 0; n_flags_any = 0
            n_matched = 0; n_unmatched = 0; rec_full = False; rec_win = False
            full_rej = 'MISSING'; top_rej = 'MISSING'
        else:
            n_rec = len(g)
            n_eval = int(g['status'].eq('evaluated').sum())
            n_err = int(g['status'].ne('evaluated').sum())
            n_flags_any = int(g['candidate_bool'].sum())
            n_matched = int(g['matched_flag'].sum())
            n_unmatched = int(g['unmatched_flag'].sum())
            rec_full = bool((g['matched_flag'] & g['mode'].eq('FULL_BAND_CURVE')).any())
            rec_win = bool((g['matched_flag'] & g['mode'].eq('WINDOW_3TE')).any())
            gf = g[g['mode'].eq('FULL_BAND_CURVE')]
            full_rej = ';'.join(sorted(gf['reject_stage'].fillna('error').astype(str).unique())) if len(gf) else ''
            top_rej = str(g['reject_stage'].fillna('error').astype(str).value_counts().index[0])

        complete = (n_rec == n_assigned) and (n_eval == n_assigned) and (n_assigned > 0)
        is_e = tr['trial_kind'] in P34.ELLIS_KINDS
        recovered = bool(complete and n_matched > 0) if is_e else False
        if rec_full and rec_win:
            rec_src = 'both'
        elif rec_full:
            rec_src = 'full_only'
        elif rec_win:
            rec_src = 'window_only'
        else:
            rec_src = 'none'
        false_flag = bool((not is_e) and (n_flags_any > 0))
        clean_neg = bool((not is_e) and complete and (n_flags_any == 0))
        outcome_rows.append({
            **tr,
            'n_assigned': n_assigned,
            'n_received': n_rec,
            'n_evaluated': n_eval,
            'n_errors': n_err,
            'complete': complete,
            'n_flags_any': n_flags_any,
            'n_matched_flags': n_matched,
            'n_unmatched_flags': n_unmatched,
            'recovered': recovered,
            'recovered_full': rec_full,
            'recovered_win': rec_win,
            'recovery_source': rec_src,
            'false_flag': false_flag,
            'clean_negative': clean_neg,
            'full_reject_stages': full_rej,
            'top_reject_stage': top_rej,
        })
    outcomes = pd.DataFrame(outcome_rows).sort_values(['field', 'gaia_source_id', 'trial_kind']).reset_index(drop=True)
    outcomes.to_csv(out_dir / 'trial_outcomes.csv', index=False)

    # Save detailed false flags (control passes, even on incomplete trials)
    ff_jobs = merged[(~merged['trial_kind'].isin(P34.ELLIS_KINDS)) & merged['candidate_bool']].copy()
    ff_jobs.to_csv(out_dir / 'false_flag_details.csv', index=False)

    # Unmatched flags on Ellis trials
    unm_jobs = merged[merged['unmatched_flag']].copy()
    unm_jobs.to_csv(out_dir / 'unmatched_ellis_flags.csv', index=False)

    # Rejection stages breakdown for missed Ellis trials & clean controls
    rej_rows = []
    for tk in P34.TRIAL_KINDS:
        g_all = merged[merged['trial_kind'].eq(tk)]
        for st, cnt in g_all['reject_stage'].fillna('error').astype(str).value_counts().items():
            rej_rows.append({'trial_kind': tk, 'level': 'all_jobs', 'reject_stage': st, 'count': int(cnt)})
        g_full = g_all[g_all['mode'].eq('FULL_BAND_CURVE')]
        for st, cnt in g_full['reject_stage'].fillna('error').astype(str).value_counts().items():
            rej_rows.append({'trial_kind': tk, 'level': 'full_band_jobs', 'reject_stage': st, 'count': int(cnt)})
        # For missed complete Ellis trials, record full-curve reject stage summary
        if tk in P34.ELLIS_KINDS:
            om = outcomes[outcomes['trial_kind'].eq(tk) & outcomes['complete'] & ~outcomes['recovered']]
            for st, cnt in om['top_reject_stage'].value_counts().items():
                rej_rows.append({'trial_kind': tk, 'level': 'missed_trial_top_reject', 'reject_stage': st, 'count': int(cnt)})
            for st, cnt in om['full_reject_stages'].value_counts().items():
                rej_rows.append({'trial_kind': tk, 'level': 'missed_trial_full_rejects', 'reject_stage': st, 'count': int(cnt)})
    pd.DataFrame(rej_rows).to_csv(out_dir / 'rejection_stages.csv', index=False)

    # Build field x star matrices keeping all 9 trials paired!
    fields = sorted(fw_raw.keys())
    w_vec = np.asarray([fw_raw[f]['weight'] for f in fields], dtype=float)
    w_vec = w_vec / w_vec.sum()
    field_stars = {
        f: sorted(outcomes[outcomes['field'].eq(f)]['gaia_source_id'].unique())
        for f in fields
    }
    stars_per_field = {f: len(field_stars[f]) for f in fields}
    n_s_max = max(stars_per_field.values())
    assert len(fields) == 20 and all(v == 5 for v in stars_per_field.values())

    # Metric matrix per trial_kind: shape (20, 5) float; NaN if incomplete
    mat: dict[str, np.ndarray] = {}
    complete_mat: dict[str, np.ndarray] = {}
    for tk in P34.TRIAL_KINDS:
        is_e = tk in P34.ELLIS_KINDS
        m = np.full((len(fields), n_s_max), np.nan, dtype=float)
        cm = np.zeros((len(fields), n_s_max), dtype=bool)
        sub = outcomes[outcomes['trial_kind'].eq(tk)].set_index('gaia_source_id')
        for fi, f in enumerate(fields):
            for si, sid in enumerate(field_stars[f]):
                row = sub.loc[sid]
                cm[fi, si] = bool(row['complete'])
                if is_e:
                    if bool(row['complete']):
                        m[fi, si] = 1.0 if bool(row['recovered']) else 0.0
                else:
                    # For false flags, count any flag including incomplete trials
                    if bool(row['false_flag']):
                        m[fi, si] = 1.0
                    elif bool(row['complete']):
                        m[fi, si] = 0.0
        mat[tk] = m
        complete_mat[tk] = cm

    boot_idx = _bootstrap_indices(fields, stars_per_field, n_boot=n_boot)

    def weighted_stats(vals_2d: np.ndarray) -> dict:
        # Field-level mean across complete/valid stars in each field
        f_means = np.array([
            float(np.nanmean(vals_2d[fi])) if np.isfinite(vals_2d[fi]).any() else np.nan
            for fi in range(len(fields))
        ])
        valid_f = np.isfinite(f_means)
        est = float(np.sum(w_vec[valid_f] * f_means[valid_f]) / np.sum(w_vec[valid_f])) if valid_f.any() else float('nan')
        # Vectorized draw computation: shape (n_boot, 20, 5)
        sampled = vals_2d[np.arange(len(fields))[None, :, None], boot_idx]
        with np.errstate(invalid='ignore'):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                f_boot = np.nanmean(sampled, axis=2)  # (n_boot, 20)
            w_mask = np.isfinite(f_boot) * w_vec[None, :]
            denom = w_mask.sum(axis=1)
            draws = np.where(denom > 0, np.nansum(f_boot * w_vec[None, :], axis=1) / denom, np.nan)
        fin = draws[np.isfinite(draws)]
        if len(fin) == 0:
            return {
                'weighted_rate': est, 'ci95_lo': float('nan'), 'ci95_hi': float('nan'),
                'boot_std': float('nan'), 'degenerate_ci': True,
                'lofo_min': float('nan'), 'lofo_max': float('nan'),
                '_draws': draws, '_f_means': f_means,
            }
        lo, hi = float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))
        std = float(np.std(fin))
        # Leave-one-field-out
        lofo_vals = []
        for drop_i in range(len(fields)):
            keep = valid_f.copy()
            keep[drop_i] = False
            if keep.any():
                lofo_vals.append(float(np.sum(w_vec[keep] * f_means[keep]) / np.sum(w_vec[keep])))
        return {
            'weighted_rate': est,
            'ci95_lo': lo,
            'ci95_hi': hi,
            'boot_std': std,
            'degenerate_ci': bool(hi == lo or std == 0.0),
            'lofo_min': min(lofo_vals) if lofo_vals else float('nan'),
            'lofo_max': max(lofo_vals) if lofo_vals else float('nan'),
            '_draws': draws,
            '_f_means': f_means,
        }

    summary_rows = []
    boot_draws_map: dict[str, np.ndarray] = {}
    lofo_rows = []
    for tk in P34.TRIAL_KINDS:
        is_e = tk in P34.ELLIS_KINDS
        sub = outcomes[outcomes['trial_kind'].eq(tk)]
        ws = weighted_stats(mat[tk])
        boot_draws_map[tk] = ws.pop('_draws')
        f_means = ws.pop('_f_means')
        for drop_i, df_name in enumerate(fields):
            valid_f = np.isfinite(f_means)
            valid_f[drop_i] = False
            lv = float(np.sum(w_vec[valid_f] * f_means[valid_f]) / np.sum(w_vec[valid_f])) if valid_f.any() else float('nan')
            lofo_rows.append({'trial_kind': tk, 'dropped_field': df_name, 'weighted_rate_lofo': lv})

        n_comp = int(sub['complete'].sum())
        n_inc = int((~sub['complete']).sum())
        n_rec = int(sub['recovered'].sum()) if is_e else 0
        n_miss = int((sub['complete'] & ~sub['recovered']).sum()) if is_e else 0
        n_ff = int(sub['false_flag'].sum()) if not is_e else 0
        n_clean = int(sub['clean_negative'].sum()) if not is_e else 0
        n_unm = int((sub['n_unmatched_flags'] > 0).sum()) if is_e else 0
        ub95 = C32.exact_one_sided_95_ub(n_clean) if (not is_e and n_ff == 0 and n_clean > 0) else None
        src_counts = sub[sub['recovered']]['recovery_source'].value_counts().to_dict() if is_e else {}
        summary_rows.append({
            'trial_kind': tk,
            'is_ellis': is_e,
            'n_stars': len(sub),
            'complete_trials': n_comp,
            'incomplete_trials': n_inc,
            'matched_recovered': n_rec if is_e else '',
            'missed_complete': n_miss if is_e else '',
            'unmatched_flag_trials': n_unm if is_e else '',
            'rec_full_only': int(src_counts.get('full_only', 0)) if is_e else '',
            'rec_window_only': int(src_counts.get('window_only', 0)) if is_e else '',
            'rec_both': int(src_counts.get('both', 0)) if is_e else '',
            'false_flag_trials': n_ff if not is_e else '',
            'false_flag_jobs': int(merged[merged['trial_kind'].eq(tk) & merged['candidate_bool']].shape[0]) if not is_e else '',
            'clean_negative_complete': n_clean if not is_e else '',
            'zero_flag_exact_95_iid_ub': ub95 if ub95 is not None else '',
            'raw_rate': (n_rec / n_comp if (is_e and n_comp) else (n_ff / len(sub) if (not is_e and len(sub)) else float('nan'))),
            **ws,
        })
    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(out_dir / 'summary_9_trials.csv', index=False)
    pd.DataFrame(lofo_rows).to_csv(out_dir / 'lofo_checks.csv', index=False)

    # Paired differences vs bright_late_120 (keeping whole stars paired!)
    pair_specs = [
        ('bright_late_120', 'bright_ref_120', 'random_late_120_minus_anchored_120'),
        ('bright_late_120', 'bright_early_120', 'random_late_120_minus_early_120'),
        ('bright_late_120', 'bright_late_60', 'random_late_120_minus_late_60'),
        ('bright_late_120', 'bright_late_30', 'random_late_120_minus_late_30'),
        ('bright_late_120', 'dim_wing_late_120', 'random_late_120_minus_dim_wing_120'),
    ]
    pair_rows = []
    for a_k, b_k, label in pair_specs:
        diff_mat = mat[a_k] - mat[b_k]
        ws = weighted_stats(diff_mat)
        ws.pop('_draws'); ws.pop('_f_means')
        a_only = int(np.nansum((mat[a_k] == 1.0) & (mat[b_k] == 0.0)))
        b_only = int(np.nansum((mat[a_k] == 0.0) & (mat[b_k] == 1.0)))
        both_1 = int(np.nansum((mat[a_k] == 1.0) & (mat[b_k] == 1.0)))
        both_0 = int(np.nansum((mat[a_k] == 0.0) & (mat[b_k] == 0.0)))
        pair_rows.append({
            'contrast': label,
            'trial_a': a_k,
            'trial_b': b_k,
            'a_only': a_only,
            'b_only': b_only,
            'both_recovered': both_1,
            'neither_recovered': both_0,
            'n_paired_complete': a_only + b_only + both_1 + both_0,
            **ws,
        })
    pair_df = pd.DataFrame(pair_rows)
    pair_df.to_csv(out_dir / 'paired_differences.csv', index=False)

    # Apply exact preregistered decision hierarchy
    primary = sum_df[sum_df['trial_kind'].eq('bright_late_120')].iloc[0]
    total_incomplete = int((~outcomes['complete']).sum())
    total_control_ff_jobs = int(len(ff_jobs))
    total_control_ff_trials = int(outcomes[~outcomes['trial_kind'].isin(P34.ELLIS_KINDS)]['false_flag'].sum())

    if (not lock_valid) or (not lock_status.get('job_parity_ok')) or (total_incomplete > 0):
        decision = 'INCOMPLETE_OR_INVALID'
        expansion_supported = False
        reason = (
            f'lock_valid={lock_valid}, job_parity_ok={lock_status.get("job_parity_ok")}, '
            f'missing_jobs={lock_status.get("missing_jobs")}, incomplete_trials={total_incomplete}'
        )
    elif total_control_ff_jobs > 0:
        decision = 'FALSE_FLAG'
        expansion_supported = False
        confounds = sorted(ff_jobs['trial_kind'].unique().tolist())
        reason = f'{total_control_ff_jobs} passing control job(s) across {total_control_ff_trials} trial(s) in {confounds}.'
    elif bool(primary['degenerate_ci']):
        decision = 'INCONCLUSIVE_DEGENERATE_CI'
        expansion_supported = False
        reason = f"Bootstrap 95% CI collapsed ({primary['ci95_lo']:.4f}–{primary['ci95_hi']:.4f}); collapsed interval alone cannot justify expansion."
    elif float(primary['ci95_lo']) > BENCHMARK_RATE:
        decision = 'EXPANSION_SUPPORTED_FOR_120D_BENCHMARK'
        expansion_supported = True
        reason = f"Weighted late 120-day matched recovery 95% CI [{primary['ci95_lo']:.4f}, {primary['ci95_hi']:.4f}] lies strictly above 30%."
    elif float(primary['ci95_hi']) < BENCHMARK_RATE:
        decision = 'BELOW_30PCT_DO_NOT_EXPAND'
        expansion_supported = False
        reason = f"Weighted late 120-day matched recovery 95% CI [{primary['ci95_lo']:.4f}, {primary['ci95_hi']:.4f}] lies strictly below 30%."
    else:
        decision = 'INCONCLUSIVE_SPANS_30PCT'
        expansion_supported = False
        reason = f"Weighted late 120-day matched recovery 95% CI [{primary['ci95_lo']:.4f}, {primary['ci95_hi']:.4f}] spans 30%."

    # Approximate extra schedules if spans 30% or degenerate
    p_hat = float(primary['weighted_rate'])
    ci_half = 0.5 * (float(primary['ci95_hi']) - float(primary['ci95_lo']))
    dist_30 = abs(p_hat - BENCHMARK_RATE)
    est_n_schedules = None
    if decision == 'INCONCLUSIVE_SPANS_30PCT' and dist_30 > 0.005 and ci_half > 0:
        est_n_schedules = int(math.ceil(100 * (ci_half / dist_30) ** 2))

    # Scope warning if shorter or earlier events are poorly recovered
    scope_notes = []
    for tk in ('bright_late_30', 'bright_late_60', 'bright_early_120', 'dim_wing_late_120'):
        rr = sum_df[sum_df['trial_kind'].eq(tk)].iloc[0]
        if math.isfinite(float(rr['weighted_rate'])) and float(rr['weighted_rate']) < BENCHMARK_RATE:
            scope_notes.append(f"{tk}: {float(rr['weighted_rate'])*100:.1f}% weighted ({int(rr['matched_recovered'])}/{int(rr['complete_trials'])}) < 30%")

    # Render single paired recovery plot (SVG + PNG)
    plot_paired_recovery(sum_df, pair_df, out_dir / 'paired_recovery.svg', out_dir / 'paired_recovery.png', decision)

    def _clean_json(obj):
        if isinstance(obj, dict):
            return {k: _clean_json(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_clean_json(v) for v in obj]
        if isinstance(obj, float) and not math.isfinite(obj):
            return None
        if isinstance(obj, (np.floating,)):
            v = float(obj)
            return v if math.isfinite(v) else None
        if isinstance(obj, (np.integer,)):
            return int(obj)
        if isinstance(obj, (np.bool_,)):
            return bool(obj)
        return obj

    summary = _clean_json({
        'experiment': 'Phase 34 paired blind recovery (frozen Detector v5)',
        'lock_valid': bool(lock_valid),
        'job_parity_ok': bool(lock_status.get('job_parity_ok')),
        'total_trials': len(outcomes),
        'complete_trials': int(outcomes['complete'].sum()),
        'incomplete_trials': total_incomplete,
        'total_jobs_expected': int(lock_status['expected_jobs']),
        'total_jobs_evaluated': int(lock_status['evaluated_jobs']),
        'total_jobs_error': int(lock_status['error_or_unevaluable_jobs']),
        'total_jobs_missing': int(lock_status['missing_jobs']),
        'primary_outcome': {
            'trial_kind': 'bright_late_120',
            'weighted_rate': float(primary['weighted_rate']),
            'ci95_lo': float(primary['ci95_lo']),
            'ci95_hi': float(primary['ci95_hi']),
            'raw_recovered': int(primary['matched_recovered']),
            'raw_complete': int(primary['complete_trials']),
            'degenerate_ci': bool(primary['degenerate_ci']),
            'lofo_min': float(primary['lofo_min']),
            'lofo_max': float(primary['lofo_max']),
        },
        'control_false_flag_jobs': total_control_ff_jobs,
        'control_false_flag_trials': total_control_ff_trials,
        'decision': decision,
        'expansion_supported': expansion_supported,
        'decision_reason': reason,
        'estimated_total_schedules_if_inconclusive': est_n_schedules,
        'scope_limitations': scope_notes,
        'n_bootstrap_draws': n_boot,
        'bootstrap_namespace': BOOTSTRAP_NS,
        'rows': sum_df.to_dict('records'),
        'paired_differences': pair_df.to_dict('records'),
        'caveat': (
            'The 2,995 milestone concerns a conditional zero-flag bound under independence assumptions. '
            'This experiment measures simulated recovery on 100 selected northern schedules. '
            'Neither result establishes a physical wormhole abundance limit, survey readiness, or a discovery.'
        ),
    })
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')

    manifest_files = [
        'raw_scores_blind.csv', 'unfinished_jobs.csv', 'LOCK_STATUS.json', 'SCORES_LOCK.sha256',
        'trial_outcomes.csv', 'false_flag_details.csv', 'unmatched_ellis_flags.csv',
        'rejection_stages.csv', 'summary_9_trials.csv', 'lofo_checks.csv',
        'paired_differences.csv', 'summary.json', 'paired_recovery.svg', 'paired_recovery.png',
    ]
    (out_dir / 'OUTPUT_MANIFEST.sha256').write_text(
        ''.join(f'{P34.sha256_file(out_dir / f)}  {f}\n' for f in manifest_files)
    )
    print(f'[ANALYZE] Decision: {decision} — {reason}', flush=True)
    return summary


def plot_paired_recovery(
    sum_df: pd.DataFrame,
    pair_df: pd.DataFrame,
    svg_path: pathlib.Path,
    png_path: pathlib.Path,
    decision: str,
) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.4), gridspec_kw={'width_ratios': [1.35, 1.0]})
    fig.patch.set_facecolor('white')

    order = [
        'bright_ref_120', 'bright_late_120', 'bright_late_60', 'bright_late_30',
        'bright_early_120', 'dim_wing_late_120', 'pure_null', 'point_late_120', 'compound_late_120',
    ]
    y_pos = np.arange(len(order))[::-1]
    smap = sum_df.set_index('trial_kind')

    for i, tk in enumerate(order):
        r = smap.loc[tk]
        y = y_pos[i]
        is_e = bool(r['is_ellis'])
        est = float(r['weighted_rate']) * 100.0 if pd.notna(r['weighted_rate']) else np.nan
        lo = float(r['ci95_lo']) * 100.0 if pd.notna(r['ci95_lo']) else est
        hi = float(r['ci95_hi']) * 100.0 if pd.notna(r['ci95_hi']) else est
        color = '#1b6ca8' if tk == 'bright_late_120' else ('#2d8a6e' if is_e else '#b83b3b')
        if np.isfinite(est):
            ax1.errorbar(
                est, y, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]],
                fmt='o', color=color, markersize=7, capsize=3.5, lw=1.8, zorder=3,
            )
        if is_e:
            raw_txt = f"{int(r['matched_recovered'])}/{int(r['complete_trials'])}"
            if np.isfinite(est):
                ax1.text(min(max(hi, est) + 2.2, 102.0), y, f'{est:.1f}% ({raw_txt})', va='center', fontsize=8.2, color='#222222')
        else:
            raw_txt = f"{int(r['false_flag_trials'])}/{int(r['n_stars'])} FF"
            ub_txt = f"; 95% UB {float(r['zero_flag_exact_95_iid_ub'])*100:.2f}%" if r['zero_flag_exact_95_iid_ub'] != '' else ''
            ax1.text(min(max(hi, est, 0.0) + 2.2, 102.0), y, f'{raw_txt}{ub_txt}', va='center', fontsize=8.0, color='#661d1d')

    ax1.axvline(30.0, color='#d97706', ls='--', lw=1.4, label='30% planning benchmark')
    ax1.axhline(2.5, color='#cbd5e1', ls=':', lw=1.0)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([TRIAL_LABELS[k] for k in order], fontsize=8.6)
    ax1.set_xlim(-3.0, 128.0)
    ax1.set_xlabel('Field-weighted rate (%) — recovery (top 6) / false flag (bottom 3)')
    ax1.set_title('Matched recovery & control false flags (95% bootstrap CI)')
    ax1.grid(axis='x', color='#e2e8f0', lw=0.7)
    ax1.legend(loc='lower right', fontsize=8.0, frameon=True)

    # Right panel: paired differences relative to bright_late_120
    p_labels = {
        'random_late_120_minus_anchored_120': 'Late 120 − Anchored 120',
        'random_late_120_minus_early_120': 'Late 120 − Early 120',
        'random_late_120_minus_late_60': 'Late 120 − Late 60',
        'random_late_120_minus_late_30': 'Late 120 − Late 30',
        'random_late_120_minus_dim_wing_120': 'Late 120 − Dim wing 120',
    }
    yp = np.arange(len(pair_df))[::-1]
    for i, r in enumerate(pair_df.to_dict('records')):
        y = yp[i]
        est = float(r['weighted_rate']) * 100.0
        lo = float(r['ci95_lo']) * 100.0
        hi = float(r['ci95_hi']) * 100.0
        if np.isfinite(est):
            ax2.errorbar(
                est, y, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]],
                fmt='s', color='#0f766e', markersize=6.5, capsize=3.5, lw=1.8, zorder=3,
            )
            ax2.text(hi + 2.0, y, f'{est:+.1f} pp', va='center', fontsize=8.2, color='#222222')
    ax2.axvline(0.0, color='#64748b', ls='--', lw=1.2)
    ax2.set_yticks(yp)
    ax2.set_yticklabels([p_labels.get(c, c) for c in pair_df['contrast']], fontsize=8.5)
    ax2.set_xlim(-105.0, 125.0)
    ax2.set_xlabel('Paired difference (percentage points, 95% CI)')
    ax2.set_title('Paired contrasts vs. bright late 120 d')
    ax2.grid(axis='x', color='#e2e8f0', lw=0.7)

    fig.suptitle(
        f'Phase 34 Blind Recovery — 100 Selected Phase 33 Schedules (900 trials, 18,594 jobs) | Decision: {decision}',
        fontsize=10.5, fontweight='bold', y=0.98,
    )
    fig.text(
        0.5, 0.01,
        '*Primary outcome (bright_late_120). Stratified bootstrap (10,000 draws, 5 stars/field, weighted by N_eligible/2,469). Simulated recovery only; not a physical abundance limit.',
        ha='center', fontsize=7.6, color='#475569',
    )
    plt.tight_layout(rect=[0, 0.035, 1, 0.94])
    fig.savefig(svg_path, format='svg')
    fig.savefig(png_path, format='png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--lock-only', action='store_true')
    ap.add_argument('--evaluate', action='store_true')
    ap.add_argument('--blind-dir', required=True, type=pathlib.Path)
    ap.add_argument('--shards-root', default=None, type=pathlib.Path)
    ap.add_argument('--truth-dir', default=None, type=pathlib.Path)
    ap.add_argument('--out', required=True, type=pathlib.Path)
    ap.add_argument('--field-weights', default=P34.P34_DIR / 'field_weights.json', type=pathlib.Path)
    ap.add_argument('--n-boot', type=int, default=N_BOOT)
    args = ap.parse_args()
    if args.lock_only:
        assert args.shards_root is not None
        lock_blind_outputs(args.blind_dir, args.shards_root, args.out)
    elif args.evaluate:
        assert args.truth_dir is not None
        evaluate_with_truth(args.blind_dir, args.truth_dir, args.out, field_weights_path=args.field_weights, n_boot=args.n_boot)
    else:
        ap.error('Specify --lock-only or --evaluate')
