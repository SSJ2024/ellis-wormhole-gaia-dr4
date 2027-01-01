"""Phase 35 Part A analysis: lock blind outputs FIRST, then join truth and evaluate frozen rule."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import shutil
import sys
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase28_stage_b as B28
import phase32_common as C32
import phase34_prepare as P34
import phase35_prepare as P35

BOOTSTRAP_NS = 'ellis-p35-transfer-bootstrap-v1'
N_BOOT = 10_000


def lock_blind_outputs(
    blind_dir: str | pathlib.Path,
    shards_root: str | pathlib.Path,
    out_dir: str | pathlib.Path,
) -> dict:
    blind_dir = pathlib.Path(blind_dir)
    shards_root = pathlib.Path(shards_root)
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    flagged_out = out_dir / 'flagged_fits'
    flagged_out.mkdir(exist_ok=True)

    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    blind_lock_sha = P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')
    parity = json.loads((blind_dir / 'parity_fixture.json').read_text())
    jobs = pd.read_csv(
        blind_dir / 'blind_jobs.csv',
        dtype={'job_key': str, 'base_job_key': str, 'opaque_trial_id': str,
               'gaia_source_id': str, 'ztf_oid': str, 't0_tcb': str, 'tE_days': str},
    )
    expected = set(jobs['job_key'])
    records = []
    seen: set[str] = set()
    dups: list[str] = []
    mismatches: list[str] = []
    for rf in sorted(shards_root.rglob('records/*.json')):
        sd = rf.parent.parent
        slp = sd / 'SHARD_INPUT_LOCK.json'
        if not slp.is_file() or json.loads(slp.read_text()).get('blind_input_lock_sha256') != blind_lock_sha:
            mismatches.append(str(slp))
            continue
        rec = json.loads(rf.read_text())
        jk = str(rec['job_key'])
        if jk in seen:
            dups.append(jk)
            continue
        seen.add(jk)
        records.append(rec)
        if bool(rec.get('candidate', False)) and rec.get('saved_fit'):
            sf = sd / rec['saved_fit']
            if sf.is_file():
                shutil.copy2(sf, flagged_out / sf.name)

    missing = sorted(expected - seen)
    extra = sorted(seen - expected)
    jobs[jobs['job_key'].isin(missing)].to_csv(out_dir / 'unfinished_jobs.csv', index=False)
    df = pd.DataFrame(records).sort_values(['field', 'opaque_trial_id', 'job_key']).reset_index(drop=True) if records else pd.DataFrame()
    df.to_csv(out_dir / 'raw_scores_blind.csv', index=False)

    n_eval = int(df['status'].eq('evaluated').sum()) if len(df) else 0
    n_err = int(df['status'].ne('evaluated').sum()) if len(df) else 0
    n_flags = int(df['candidate'].fillna(False).astype(bool).sum()) if len(df) else 0
    status = {
        'blind_input_lock_sha256': blind_lock_sha,
        'parity_ok': bool(parity.get('parity_ok', False)),
        'expected_jobs': len(expected),
        'received_jobs': len(df),
        'evaluated_jobs': n_eval,
        'error_or_unevaluable_jobs': n_err,
        'missing_jobs': len(missing),
        'extra_jobs': len(extra),
        'duplicate_jobs': len(dups),
        'shard_lock_mismatches': sorted(set(mismatches)),
        'flags_any_blind': n_flags,
        'job_parity_ok': (len(missing) == 0 and len(extra) == 0 and len(dups) == 0 and len(mismatches) == 0),
        'all_jobs_evaluated': (len(missing) == 0 and len(extra) == 0 and n_eval == len(expected)),
    }
    (out_dir / 'LOCK_STATUS.json').write_text(json.dumps(status, indent=2) + '\n')
    (out_dir / 'SCORES_LOCK.sha256').write_text(
        ''.join(f'{P34.sha256_file(out_dir / f)}  {f}\n' for f in ('raw_scores_blind.csv', 'unfinished_jobs.csv', 'LOCK_STATUS.json'))
    )
    print('[ANALYZE-35A] Blind outputs locked BEFORE truth join:', json.dumps(status, indent=2), flush=True)
    return status


def _clean_json(obj):
    if isinstance(obj, dict):
        return {k: _clean_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_clean_json(v) for v in obj]
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    if isinstance(obj, np.floating):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


def _field_cluster_bootstrap(vals_field_star: np.ndarray, n_boot: int = N_BOOT) -> tuple[float, float, float, float, bool]:
    """Resample whole fields (shape: [n_fields, n_stars_per_field]) with replacement."""
    n_fields = vals_field_star.shape[0]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        f_means = np.nanmean(vals_field_star, axis=1)
    valid = np.isfinite(f_means)
    if not valid.any():
        return float('nan'), float('nan'), float('nan'), float('nan'), True
    est = float(np.mean(f_means[valid]))
    seed = int.from_bytes(hashlib.sha256(BOOTSTRAP_NS.encode('ascii')).digest()[:8], 'big')
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_fields, size=(n_boot, n_fields))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        draws = np.nanmean(f_means[idx], axis=1)
    fin = draws[np.isfinite(draws)]
    if len(fin) == 0:
        return est, float('nan'), float('nan'), float('nan'), True
    lo, hi = float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))
    std = float(np.std(fin))
    return est, lo, hi, std, bool(hi == lo or std == 0.0)


def evaluate_with_truth(
    blind_dir: str | pathlib.Path,
    truth_dir: str | pathlib.Path,
    out_dir: str | pathlib.Path,
    n_boot: int = N_BOOT,
) -> dict:
    blind_dir = pathlib.Path(blind_dir)
    truth_dir = pathlib.Path(truth_dir)
    out_dir = pathlib.Path(out_dir)

    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    B28.verify_sha_lock(out_dir, 'SCORES_LOCK.sha256')
    B28.verify_sha_lock(truth_dir, 'TRUTH_LOCK.sha256')

    blind_sha = P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')
    lock_status = json.loads((out_dir / 'LOCK_STATUS.json').read_text())
    truth_manifest = json.loads((truth_dir / 'truth_manifest.json').read_text())
    lock_valid = (
        lock_status.get('blind_input_lock_sha256') == blind_sha
        and truth_manifest.get('blind_input_lock_sha256') == blind_sha
    )

    jobs = pd.read_csv(blind_dir / 'blind_jobs.csv', dtype={'job_key': str, 'opaque_trial_id': str, 'gaia_source_id': str, 'ztf_oid': str})
    scores = pd.read_csv(out_dir / 'raw_scores_blind.csv', dtype={'job_key': str, 'opaque_trial_id': str, 'gaia_source_id': str, 'ztf_oid': str})
    truth = pd.read_csv(truth_dir / 'truth_hidden.csv', dtype={'opaque_trial_id': str, 'gaia_source_id': str})
    assert set(truth['opaque_trial_id']) == set(jobs['opaque_trial_id'])

    j_counts = jobs.groupby('opaque_trial_id').size().to_dict()
    scores['candidate_bool'] = scores['candidate'].fillna(False).map(
        lambda v: v if isinstance(v, bool) else str(v).strip().lower() in ('true', '1')
    )
    merged = scores.merge(truth, on=['opaque_trial_id', 'field', 'gaia_source_id'], how='left', validate='many_to_one')
    if merged['trial_kind'].isna().any():
        raise RuntimeError('Truth join mismatch')

    is_ellis = merged['trial_kind'].isin(('A_synth_ellis', 'B_real_ellis'))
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
    merged['unmatched_flag'] = is_ellis & merged['candidate_bool'] & ~merged['matched_flag']

    by_tid = {tid: g for tid, g in merged.groupby('opaque_trial_id')}
    outcome_rows = []
    for tr in truth.to_dict('records'):
        tid = tr['opaque_trial_id']
        n_assigned = int(j_counts[tid])
        g = by_tid.get(tid)
        if g is None or len(g) == 0:
            n_rec = n_eval = n_err = n_flags = n_match = n_unm = 0
            rec_full = rec_win = False
            full_rej = top_rej = 'MISSING'
        else:
            n_rec = len(g)
            n_eval = int(g['status'].eq('evaluated').sum())
            n_err = int(g['status'].ne('evaluated').sum())
            n_flags = int(g['candidate_bool'].sum())
            n_match = int(g['matched_flag'].sum())
            n_unm = int(g['unmatched_flag'].sum())
            rec_full = bool((g['matched_flag'] & g['mode'].eq('FULL_BAND_CURVE')).any())
            rec_win = bool((g['matched_flag'] & g['mode'].eq('WINDOW_3TE')).any())
            gf = g[g['mode'].eq('FULL_BAND_CURVE')]
            full_rej = ';'.join(sorted(gf['reject_stage'].fillna('error').astype(str).unique())) if len(gf) else ''
            top_rej = str(g['reject_stage'].fillna('error').astype(str).value_counts().index[0])

        complete = (n_rec == n_assigned) and (n_eval == n_assigned) and (n_assigned > 0)
        is_e = tr['trial_kind'] in ('A_synth_ellis', 'B_real_ellis')
        recovered = bool(complete and n_match > 0) if is_e else False
        rec_src = 'both' if (rec_full and rec_win) else ('full_only' if rec_full else ('window_only' if rec_win else 'none'))
        ff = bool((not is_e) and (n_flags > 0))
        clean_neg = bool((not is_e) and complete and (n_flags == 0))
        outcome_rows.append({
            **tr,
            'n_assigned': n_assigned, 'n_received': n_rec, 'n_evaluated': n_eval, 'n_errors': n_err,
            'complete': complete, 'n_flags_any': n_flags, 'n_matched_flags': n_match, 'n_unmatched_flags': n_unm,
            'recovered': recovered, 'recovered_full': rec_full, 'recovered_win': rec_win, 'recovery_source': rec_src,
            'false_flag': ff, 'clean_negative': clean_neg, 'full_reject_stages': full_rej, 'top_reject_stage': top_rej,
        })
    outcomes = pd.DataFrame(outcome_rows).sort_values(['field', 'gaia_source_id', 'trial_kind']).reset_index(drop=True)
    outcomes.to_csv(out_dir / 'trial_outcomes.csv', index=False)

    # Save false flags & unmatched flags
    c_ff_jobs = merged[merged['trial_kind'].eq('C_real_point') & merged['candidate_bool']].copy()
    c_ff_jobs.to_csv(out_dir / 'false_flag_details_C.csv', index=False)
    merged[merged['unmatched_flag']].copy().to_csv(out_dir / 'unmatched_ellis_flags.csv', index=False)

    # Rejection stages breakdown
    rej_rows = []
    for tk in P35.TRIAL_KINDS:
        ga = merged[merged['trial_kind'].eq(tk)]
        for st, cnt in ga['reject_stage'].fillna('error').astype(str).value_counts().items():
            rej_rows.append({'trial_kind': tk, 'level': 'all_jobs', 'reject_stage': st, 'count': int(cnt)})
        gf = ga[ga['mode'].eq('FULL_BAND_CURVE')]
        for st, cnt in gf['reject_stage'].fillna('error').astype(str).value_counts().items():
            rej_rows.append({'trial_kind': tk, 'level': 'full_band_jobs', 'reject_stage': st, 'count': int(cnt)})
        if tk != 'C_real_point':
            om = outcomes[outcomes['trial_kind'].eq(tk) & outcomes['complete'] & ~outcomes['recovered']]
            for st, cnt in om['top_reject_stage'].value_counts().items():
                rej_rows.append({'trial_kind': tk, 'level': 'missed_trial_top_reject', 'reject_stage': st, 'count': int(cnt)})
    rej_df = pd.DataFrame(rej_rows)
    rej_df.to_csv(out_dir / 'rejection_stages.csv', index=False)

    # Build field x star matrices (20 fields x 2 stars)
    fields = sorted(outcomes['field'].unique())
    f_stars = {f: sorted(outcomes[outcomes['field'].eq(f)]['gaia_source_id'].unique()) for f in fields}
    n_s_max = max(len(v) for v in f_stars.values())
    mat = {}
    for tk in P35.TRIAL_KINDS:
        m = np.full((len(fields), n_s_max), np.nan, dtype=float)
        sub = outcomes[outcomes['trial_kind'].eq(tk)].set_index('gaia_source_id')
        for fi, f in enumerate(fields):
            for si, sid in enumerate(f_stars[f]):
                r = sub.loc[sid]
                if tk == 'C_real_point':
                    if bool(r['false_flag']):
                        m[fi, si] = 1.0
                    elif bool(r['complete']):
                        m[fi, si] = 0.0
                elif bool(r['complete']):
                    m[fi, si] = 1.0 if bool(r['recovered']) else 0.0
        mat[tk] = m

    # Field-cluster bootstrap for A, B, C, and paired B - A
    stats_map = {}
    for tk in P35.TRIAL_KINDS:
        est, lo, hi, std, deg = _field_cluster_bootstrap(mat[tk], n_boot=n_boot)
        sub = outcomes[outcomes['trial_kind'].eq(tk)]
        n_comp = int(sub['complete'].sum())
        n_inc = int((~sub['complete']).sum())
        n_rec = int(sub['recovered'].sum()) if tk != 'C_real_point' else 0
        n_ff = int(sub['false_flag'].sum()) if tk == 'C_real_point' else 0
        n_clean = int(sub['clean_negative'].sum()) if tk == 'C_real_point' else 0
        ub95 = C32.exact_one_sided_95_ub(n_clean) if (tk == 'C_real_point' and n_ff == 0 and n_clean > 0) else None
        src_counts = sub[sub['recovered']]['recovery_source'].value_counts().to_dict() if tk != 'C_real_point' else {}
        stats_map[tk] = {
            'trial_kind': tk,
            'n_stars': len(sub),
            'complete_trials': n_comp,
            'incomplete_trials': n_inc,
            'recovered': n_rec if tk != 'C_real_point' else None,
            'missed_complete': int((sub['complete'] & ~sub['recovered']).sum()) if tk != 'C_real_point' else None,
            'unmatched_flag_trials': int((sub['n_unmatched_flags'] > 0).sum()) if tk != 'C_real_point' else None,
            'rec_full_only': int(src_counts.get('full_only', 0)) if tk != 'C_real_point' else None,
            'rec_window_only': int(src_counts.get('window_only', 0)) if tk != 'C_real_point' else None,
            'rec_both': int(src_counts.get('both', 0)) if tk != 'C_real_point' else None,
            'false_flag_trials': n_ff if tk == 'C_real_point' else None,
            'false_flag_jobs': int(len(c_ff_jobs)) if tk == 'C_real_point' else None,
            'clean_negative_complete': n_clean if tk == 'C_real_point' else None,
            'zero_flag_exact_95_iid_ub': ub95,
            'rate': est, 'ci95_lo': lo, 'ci95_hi': hi, 'boot_std': std, 'degenerate_ci': deg,
        }

    diff_est, diff_lo, diff_hi, diff_std, diff_deg = _field_cluster_bootstrap(mat['B_real_ellis'] - mat['A_synth_ellis'], n_boot=n_boot)
    a_only = int(np.nansum((mat['A_synth_ellis'] == 1.0) & (mat['B_real_ellis'] == 0.0)))
    b_only = int(np.nansum((mat['A_synth_ellis'] == 0.0) & (mat['B_real_ellis'] == 1.0)))
    both_1 = int(np.nansum((mat['A_synth_ellis'] == 1.0) & (mat['B_real_ellis'] == 1.0)))
    both_0 = int(np.nansum((mat['A_synth_ellis'] == 0.0) & (mat['B_real_ellis'] == 0.0)))
    paired = {
        'contrast': 'B_real_ellis_minus_A_synth_ellis',
        'both_recovered': both_1, 'A_only': a_only, 'B_only': b_only, 'neither_recovered': both_0,
        'n_paired_complete': both_1 + a_only + b_only + both_0,
        'diff_rate': diff_est, 'ci95_lo': diff_lo, 'ci95_hi': diff_hi, 'boot_std': diff_std, 'degenerate_ci': diff_deg,
    }
    pd.DataFrame(list(stats_map.values())).to_csv(out_dir / 'summary_3_trials.csv', index=False)
    pd.DataFrame([paired]).to_csv(out_dir / 'paired_B_minus_A.csv', index=False)

    # Exact frozen decision rule
    total_inc = int((~outcomes['complete']).sum())
    rec_a = int(stats_map['A_synth_ellis']['recovered'] or 0)
    rec_b = int(stats_map['B_real_ellis']['recovered'] or 0)
    ff_c_jobs = int(len(c_ff_jobs))
    ff_c_trials = int(stats_map['C_real_point']['false_flag_trials'] or 0)
    parity_ok = bool(lock_status.get('parity_ok', False))

    if (not lock_valid) or (not parity_ok) or (not lock_status.get('job_parity_ok')) or (total_inc > 0):
        decision = 'INCOMPLETE_OR_INVALID'
        pass_part_a = False
        reason = f'lock_valid={lock_valid}, parity_ok={parity_ok}, job_parity_ok={lock_status.get("job_parity_ok")}, incomplete={total_inc}'
    elif ff_c_jobs > 0:
        decision = 'FAIL_C_FALSE_FLAG'
        pass_part_a = False
        reason = f'{ff_c_jobs} passing C_real_point job(s) across {ff_c_trials} trial(s).'
    elif rec_a < 32 or rec_b < 32 or (rec_a - rec_b) > 4:
        decision = 'FAIL_RECOVERY_THRESHOLD'
        pass_part_a = False
        reason = f'rec_A={rec_a}/40, rec_B={rec_b}/40, A-B={rec_a-rec_b} (required: A>=32, B>=32, A-B<=4).'
    else:
        decision = 'PASS_CONSIDER_PART_B'
        pass_part_a = True
        reason = f'Complete & verified; rec_A={rec_a}/40, rec_B={rec_b}/40, A-B={rec_a-rec_b} (<=4), C_false_flags=0/40 (0/840 jobs). Part B NOT executed (requires separate approval).'

    # Per-star table (40 rows, joining A/B/C side-by-side)
    star_rows = []
    for f in fields:
        for sid in f_stars[f]:
            row = {'field': f, 'gaia_source_id': sid}
            for tk, pfx in (('A_synth_ellis', 'A'), ('B_real_ellis', 'B'), ('C_real_point', 'C')):
                o = outcomes[(outcomes['gaia_source_id'] == sid) & (outcomes['trial_kind'] == tk)].iloc[0]
                row[f'{pfx}_complete'] = bool(o['complete'])
                row[f'{pfx}_outcome'] = bool(o['false_flag']) if tk == 'C_real_point' else bool(o['recovered'])
                row[f'{pfx}_source'] = str(o['recovery_source']) if tk != 'C_real_point' else ('FLAG' if o['false_flag'] else 'clean')
                row[f'{pfx}_top_reject'] = str(o['top_reject_stage'])
                row['true_t0'] = float(o['true_t0'])
                row['true_u0'] = float(o['true_u0'])
                row['true_piE'] = float(o['true_piE'])
            star_rows.append(row)
    pd.DataFrame(star_rows).to_csv(out_dir / 'star_level_paired.csv', index=False)

    plot_transfer(stats_map, paired, out_dir / 'paired_transfer.svg', out_dir / 'paired_transfer.png', decision)

    summary = _clean_json({
        'experiment': 'Phase 35 Part A — archived-data real-background transfer challenge (frozen Detector v5)',
        'part_b_executed': False,
        'lock_valid': bool(lock_valid),
        'parity_ok': parity_ok,
        'job_parity_ok': bool(lock_status.get('job_parity_ok')),
        'total_trials': len(outcomes),
        'complete_trials': int(outcomes['complete'].sum()),
        'incomplete_trials': total_inc,
        'total_jobs_expected': int(lock_status['expected_jobs']),
        'total_jobs_evaluated': int(lock_status['evaluated_jobs']),
        'total_jobs_error': int(lock_status['error_or_unevaluable_jobs']),
        'total_jobs_missing': int(lock_status['missing_jobs']),
        'trials': stats_map,
        'paired_B_minus_A': paired,
        'control_C_false_flag_jobs': ff_c_jobs,
        'control_C_false_flag_trials': ff_c_trials,
        'decision': decision,
        'pass_part_a': pass_part_a,
        'decision_reason': reason,
        'n_bootstrap_draws': n_boot,
        'bootstrap_namespace': BOOTSTRAP_NS,
        'caveat': (
            '40 paired trials can reveal a major real-background transfer failure, but even 0/40 C flags '
            'gives a one-sided 95% IID upper bound of ~7.22% and cannot demonstrate rare-event specificity. '
            'No simulation or real-background injection counts as a newly searched star.'
        ),
    })
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')

    manifest_files = [
        'raw_scores_blind.csv', 'unfinished_jobs.csv', 'LOCK_STATUS.json', 'SCORES_LOCK.sha256',
        'trial_outcomes.csv', 'star_level_paired.csv', 'false_flag_details_C.csv',
        'unmatched_ellis_flags.csv', 'rejection_stages.csv', 'summary_3_trials.csv',
        'paired_B_minus_A.csv', 'summary.json', 'paired_transfer.svg', 'paired_transfer.png',
    ]
    (out_dir / 'OUTPUT_MANIFEST.sha256').write_text(
        ''.join(f'{P34.sha256_file(out_dir / f)}  {f}\n' for f in manifest_files)
    )
    print(f'[ANALYZE-35A] Decision: {decision} — {reason}', flush=True)
    return summary


def plot_transfer(stats_map: dict, paired: dict, svg_path: pathlib.Path, png_path: pathlib.Path, decision: str) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.3), gridspec_kw={'width_ratios': [1.35, 1.0]})
    fig.patch.set_facecolor('white')

    order = [('A_synth_ellis', 'A: Synthetic Ellis\n(ref, 120 d)', '#1b6ca8'),
             ('B_real_ellis', 'B: Real bg + Ellis\n(120 d, prod prep)', '#2d8a6e'),
             ('C_real_point', 'C: Real bg + Point\n(false-flag ctrl)', '#b83b3b')]
    ys = [2, 1, 0]
    for y, (tk, lbl, col) in zip(ys, order):
        r = stats_map[tk]
        est = r['rate'] * 100.0 if math.isfinite(r['rate']) else np.nan
        lo = r['ci95_lo'] * 100.0 if math.isfinite(r['ci95_lo']) else est
        hi = r['ci95_hi'] * 100.0 if math.isfinite(r['ci95_hi']) else est
        if np.isfinite(est):
            ax1.errorbar(est, y, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]], fmt='o', color=col, ms=8, capsize=4, lw=2.0)
        if tk == 'C_real_point':
            ub = f"; 95% IID UB {r['zero_flag_exact_95_iid_ub']*100:.2f}%" if r['zero_flag_exact_95_iid_ub'] is not None else ''
            ax1.text(max(hi, est, 0.0) + 2.5, y, f"{r['false_flag_trials']}/{r['n_stars']} FF{ub}", va='center', fontsize=8.4, color='#661d1d')
        else:
            ax1.text(min(max(hi, est) + 2.5, 102.0), y, f"{est:.1f}% ({r['recovered']}/{r['complete_trials']})", va='center', fontsize=8.5, color='#222222')
    ax1.axvline(80.0, color='#d97706', ls='--', lw=1.4, label='32/40 (80%) gate')
    ax1.set_yticks(ys)
    ax1.set_yticklabels([x[1] for x in order], fontsize=8.8)
    ax1.set_xlim(-4.0, 128.0)
    ax1.set_xlabel('Field-mean rate (%, 95% field-cluster bootstrap CI)')
    ax1.set_title('Part A: Real-background transfer (40 paired stars)')
    ax1.grid(axis='x', color='#e2e8f0', lw=0.7)
    ax1.legend(loc='lower right', fontsize=8.0)

    # Right panel: paired B - A difference + breakdown counts
    d_est = paired['diff_rate'] * 100.0 if math.isfinite(paired['diff_rate']) else np.nan
    d_lo = paired['ci95_lo'] * 100.0 if math.isfinite(paired['ci95_lo']) else d_est
    d_hi = paired['ci95_hi'] * 100.0 if math.isfinite(paired['ci95_hi']) else d_est
    if np.isfinite(d_est):
        ax2.errorbar(d_est, 1, xerr=[[max(0.0, d_est - d_lo)], [max(0.0, d_hi - d_est)]], fmt='s', color='#0f766e', ms=8, capsize=4, lw=2.0)
        ax2.text(d_est, 1.24, f"{d_est:+.1f} pp [{d_lo:+.1f}, {d_hi:+.1f}]", ha='center', fontsize=8.5, color='#222222')
    ax2.axvline(0.0, color='#64748b', ls='--', lw=1.2)
    ax2.axvline(-10.0, color='#dc2626', ls=':', lw=1.4, label='−4/40 (−10 pp) max loss')
    ax2.text(
        0.5, 0.22,
        f"Paired table (n={paired['n_paired_complete']}):\n"
        f"Both recovered: {paired['both_recovered']}\n"
        f"A only (lost on real bg): {paired['A_only']}\n"
        f"B only (gained on real bg): {paired['B_only']}\n"
        f"Neither: {paired['neither_recovered']}",
        transform=ax2.transAxes, ha='center', va='center', fontsize=8.3,
        bbox=dict(boxstyle='round,pad=0.45', facecolor='#f8fafc', edgecolor='#cbd5e1'),
    )
    ax2.set_yticks([1])
    ax2.set_yticklabels(['B − A'], fontsize=9.0)
    ax2.set_ylim(0.0, 1.65)
    ax2.set_xlim(-40.0, 30.0)
    ax2.set_xlabel('Paired difference B − A (percentage points)')
    ax2.set_title('Real-bg loss vs. synthetic reference')
    ax2.grid(axis='x', color='#e2e8f0', lw=0.7)
    ax2.legend(loc='upper left', fontsize=7.8)

    fig.suptitle(f'Phase 35 Part A — 40 Stars × 3 Trials (120 trials, 2,520 jobs) | Decision: {decision}', fontsize=10.2, fontweight='bold', y=0.98)
    fig.text(0.5, 0.01, 'Real-background injections only; NOT newly searched stars. 0/40 C flags gives 95% IID UB ~7.22% (not rare-event specificity).', ha='center', fontsize=7.6, color='#475569')
    plt.tight_layout(rect=[0, 0.04, 1, 0.93])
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
    ap.add_argument('--n-boot', type=int, default=N_BOOT)
    args = ap.parse_args()
    if args.lock_only:
        assert args.shards_root is not None
        lock_blind_outputs(args.blind_dir, args.shards_root, args.out)
    elif args.evaluate:
        assert args.truth_dir is not None
        evaluate_with_truth(args.blind_dir, args.truth_dir, args.out, n_boot=args.n_boot)
    else:
        ap.error('Specify --lock-only or --evaluate')
