"""Blind score locking and clustered recovery analysis for Phase 37."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import pathlib
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import phase28_stage_b as B28
import phase34_prepare as P34
from phase36_physics import THROAT_RADII_KM, beta_binomial_zero_upper
from phase37_physics import EPOCH_BINS, FIELDS, EXPECTED_JOBS, EXPECTED_TRIALS, field_ci, holm_adjust, paired_mcnemar

BOOT_SEED = 37_040
EPOCH_CONTRASTS = (('early', 'middle'), ('early', 'late'), ('middle', 'late'))


def lock_scores(blind_dir: pathlib.Path, score_dir: pathlib.Path, result_dir: pathlib.Path) -> dict:
    """Lock blinded job outcomes before truth files are opened or downloaded."""
    blind_dir, score_dir, result_dir = map(pathlib.Path, (blind_dir, score_dir, result_dir))
    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    score_summary_path = score_dir / 'score_summary_blind.json'
    if not score_summary_path.is_file():
        raise RuntimeError('Missing blind scorer summary')
    score_summary = json.loads(score_summary_path.read_text())
    if score_summary.get('blind_input_lock_sha256') != P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256'):
        raise RuntimeError('Scores were not produced from the locked blind inputs')
    jobs = pd.read_csv(blind_dir / 'blind_jobs.csv', dtype={'job_key': str, 'opaque_trial_id': str})
    records = []
    for path in sorted((score_dir / 'records').glob('*.json')):
        records.append(json.loads(path.read_text()))
    scored = pd.DataFrame(records)
    if scored.empty:
        raise RuntimeError('No blinded Phase 37 scores exist')
    scored['job_key'] = scored['job_key'].astype(str)
    duplicates = int(scored['job_key'].duplicated().sum())
    if duplicates:
        raise RuntimeError(f'Duplicate blinded score keys: {duplicates}')
    expected = set(jobs['job_key'].astype(str))
    observed = set(scored['job_key'].astype(str))
    missing, extra = sorted(expected - observed), sorted(observed - expected)
    if missing or extra or len(scored) != len(jobs):
        raise RuntimeError(f'Blinded score keys incomplete: missing={len(missing)}, extra={len(extra)}')
    scored = scored.sort_values('job_key').reset_index(drop=True)
    result_dir.mkdir(parents=True, exist_ok=True)
    raw_path = result_dir / 'raw_scores_blind.csv.gz'
    scored.to_csv(raw_path, index=False, lineterminator='\n', compression={'method': 'gzip', 'mtime': 0})
    summary = {
        'expected_jobs': len(jobs),
        'observed_unique_jobs': len(scored),
        'evaluated_jobs': int(scored['status'].eq('evaluated').sum()),
        'error_jobs': int(scored['status'].ne('evaluated').sum()),
        'missing_jobs': 0,
        'extra_jobs': 0,
        'duplicate_score_keys': 0,
        'all_jobs_present_once': True,
        'all_jobs_evaluated': bool(scored['status'].eq('evaluated').all()),
        'n_trials_blind': len(jobs['opaque_trial_id'].unique()),
        'score_archive_entries': len(records),
    }
    summary_path = result_dir / 'scores_summary_blind.json'
    summary_path.write_text(json.dumps(summary, indent=2) + '\n')
    lock = result_dir / 'SCORES_LOCK.sha256'
    lock.write_text(
        f'{P34.sha256_file(raw_path)}  raw_scores_blind.csv.gz\n'
        f'{P34.sha256_file(summary_path)}  scores_summary_blind.json\n'
    )
    return summary


def _bool_series(values: pd.Series) -> pd.Series:
    if values.dtype == bool:
        return values.fillna(False)
    return values.astype(str).str.lower().isin(('true', '1', 'yes'))


def _cluster_ci(values: pd.DataFrame, column: str, seed: int) -> dict:
    by_field = {str(field): group[column].astype(float).tolist() for field, group in values.groupby('field', sort=True)}
    return field_ci(by_field, seed)


def _verify_truth(truth_dir: pathlib.Path, blind_lock_sha: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    truth_dir = pathlib.Path(truth_dir)
    B28.verify_sha_lock(truth_dir, 'TRUTH_LOCK.sha256')
    manifest = json.loads((truth_dir / 'truth_manifest.json').read_text())
    if manifest.get('blind_input_lock_sha256') != blind_lock_sha:
        raise RuntimeError('Hidden truth was not generated from the locked blind inputs')
    truth = pd.read_csv(truth_dir / 'truth_hidden.csv', dtype={'opaque_trial_id': str, 'gaia_source_id': str})
    injections = pd.read_csv(truth_dir / 'injection_stats.csv', dtype={'opaque_trial_id': str, 'gaia_source_id': str})
    if len(truth) != EXPECTED_TRIALS or truth['opaque_trial_id'].duplicated().any():
        raise RuntimeError(f'Unexpected Phase 37 truth row count: {len(truth)}')
    return truth, injections


def _trial_outcomes(truth: pd.DataFrame, scores: pd.DataFrame, jobs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    score = scores.copy()
    score['candidate_bool'] = _bool_series(score['candidate']) if 'candidate' in score else False
    score['fitted_t0'] = pd.to_numeric(score.get('ellis_t0', pd.Series(index=score.index, dtype=float)), errors='coerce')
    scored = score.merge(
        truth[['opaque_trial_id', 'field', 'gaia_source_id', 'trial_kind', 'epoch', 'signal_model',
               'true_t0', 'true_tE', 'true_u0', 'throat_radius_km', 'true_thetaE', 'true_piE',
               'impact_stratum']],
        on=['opaque_trial_id', 'field', 'gaia_source_id'], how='left', validate='many_to_one',
    )
    if scored['trial_kind'].isna().any():
        raise RuntimeError('A blinded trial does not map to exactly one truth row')
    scored['abs_t0_error_days'] = (scored['fitted_t0'] - pd.to_numeric(scored['true_t0'], errors='coerce')).abs()
    scored['within_half_tE'] = scored['abs_t0_error_days'] <= 0.5 * pd.to_numeric(scored['true_tE'], errors='coerce')
    scored['within_60d'] = scored['abs_t0_error_days'] <= 60.0
    scored['passing_half_tE_match'] = scored['candidate_bool'] & scored['within_half_tE'].fillna(False)
    scored['passing_60d_match'] = scored['candidate_bool'] & scored['within_60d'].fillna(False)
    expected_by_trial = jobs.groupby('opaque_trial_id').size().to_dict()
    outcomes = []
    for row in truth.to_dict('records'):
        oid = str(row['opaque_trial_id'])
        group = scored[scored['opaque_trial_id'].astype(str).eq(oid)]
        expected = int(expected_by_trial.get(oid, 0))
        evaluated = int(group['status'].eq('evaluated').sum())
        candidate_n = int(group['candidate_bool'].sum())
        outcomes.append({
            **row,
            'expected_jobs': expected,
            'scored_jobs': len(group),
            'evaluated_jobs': evaluated,
            'complete': len(group) == expected and evaluated == expected,
            'candidate_jobs': candidate_n,
            'recovered_half_tE': bool(group['passing_half_tE_match'].any()),
            'recovered_60d': bool(group['passing_60d_match'].any()),
            'control_flag': bool(candidate_n > 0) if row['trial_kind'] == 'ordinary_point' or str(row['trial_kind']).endswith('_ordinary_point') else False,
            'min_abs_t0_error_days': float(group['abs_t0_error_days'].min()) if group['abs_t0_error_days'].notna().any() else math.nan,
        })
    result = pd.DataFrame(outcomes)
    if not result['complete'].all():
        raise RuntimeError('Cannot interpret an incomplete trial set')
    return result, scored


def _rate_row(subset: pd.DataFrame, group: str, seed: int, outcome: str) -> dict:
    ci = _cluster_ci(subset.assign(_value=subset[outcome].astype(float)), '_value', seed)
    row = {
        'scenario': group,
        'epoch': str(subset['epoch'].iloc[0]),
        'n_trials': int(len(subset)),
        'n_fields': int(subset['field'].nunique()),
        'successes': int(subset[outcome].sum()),
        'rate': float(subset[outcome].mean()),
        'field_cluster_ci_lo': ci['lo'],
        'field_cluster_ci_hi': ci['hi'],
        'field_cluster_ci_collapsed': ci['collapsed'],
        'bootstrap_draws': ci['draws'],
    }
    for field, field_group in subset.groupby('field', sort=True):
        row[f'{field}_n'] = int(len(field_group))
        row[f'{field}_successes'] = int(field_group[outcome].sum())
        row[f'{field}_rate'] = float(field_group[outcome].mean())
    for column in ('true_tE', 'true_thetaE', 'true_piE'):
        values = pd.to_numeric(subset[column], errors='coerce').dropna()
        row[f'median_{column}'] = float(values.median()) if len(values) else None
    radius_values = pd.to_numeric(subset['throat_radius_km'], errors='coerce').dropna()
    row['median_throat_radius_km'] = float(radius_values.median()) if len(radius_values) else None
    return row


def _recovery_tables(trials: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    recovery_rows = []
    for radius in THROAT_RADII_KM:
        label = f'a{int(radius)}_ellis'
        for epoch_index, (epoch, _, _) in enumerate(EPOCH_BINS):
            subset = trials[(trials['trial_kind'] == label) & (trials['epoch'] == epoch)]
            if len(subset) != 40:
                raise RuntimeError(f'Expected 40 trials in {label}/{epoch}; got {len(subset)}')
            row = _rate_row(subset, label, BOOT_SEED + int(radius) + epoch_index, 'recovered_half_tE')
            secondary = _rate_row(subset, label, BOOT_SEED + 10_000 + int(radius) + epoch_index, 'recovered_60d')
            row.update({
                'successes_60d': secondary['successes'],
                'rate_60d': secondary['rate'],
                'field_cluster_ci_60d_lo': secondary['field_cluster_ci_lo'],
                'field_cluster_ci_60d_hi': secondary['field_cluster_ci_hi'],
                'field_cluster_ci_60d_collapsed': secondary['field_cluster_ci_collapsed'],
            })
            recovery_rows.append(row)
    for epoch_index, (epoch, _, _) in enumerate(EPOCH_BINS):
        subset = trials[(trials['trial_kind'] == 'positive_reference') & (trials['epoch'] == epoch)]
        row = _rate_row(subset, 'positive_reference', BOOT_SEED + 50_000 + epoch_index, 'recovered_half_tE')
        secondary = _rate_row(subset, 'positive_reference', BOOT_SEED + 60_000 + epoch_index, 'recovered_60d')
        row.update({
            'successes_60d': secondary['successes'],
            'rate_60d': secondary['rate'],
            'field_cluster_ci_60d_lo': secondary['field_cluster_ci_lo'],
            'field_cluster_ci_60d_hi': secondary['field_cluster_ci_hi'],
            'field_cluster_ci_60d_collapsed': secondary['field_cluster_ci_collapsed'],
        })
        recovery_rows.append(row)
    recovery = pd.DataFrame(recovery_rows)

    field_rows = []
    all_labels = [f'a{int(radius)}_ellis' for radius in THROAT_RADII_KM] + ['positive_reference']
    for label in all_labels:
        for epoch, _, _ in EPOCH_BINS:
            subset = trials[(trials['trial_kind'] == label) & (trials['epoch'] == epoch)]
            for field, group in subset.groupby('field', sort=True):
                field_rows.append({
                    'scenario': label, 'epoch': epoch, 'field': field,
                    'n_trials': len(group), 'recovered': int(group['recovered_half_tE'].sum()),
                    'recovery_rate': float(group['recovered_half_tE'].mean()),
                })
    field_summary = pd.DataFrame(field_rows)

    paired_rows = []
    primary_indices: list[int] = []
    for label in all_labels:
        for earlier, later in EPOCH_CONTRASTS:
            left = trials[(trials['trial_kind'] == label) & (trials['epoch'] == earlier)][
                ['field', 'gaia_source_id', 'recovered_half_tE']
            ].rename(columns={'recovered_half_tE': 'earlier_recovered'})
            right = trials[(trials['trial_kind'] == label) & (trials['epoch'] == later)][
                ['field', 'gaia_source_id', 'recovered_half_tE']
            ].rename(columns={'recovered_half_tE': 'later_recovered'})
            paired = left.merge(right, on=['field', 'gaia_source_id'], validate='one_to_one')
            paired['_difference'] = paired['later_recovered'].astype(float) - paired['earlier_recovered'].astype(float)
            ci = _cluster_ci(paired, '_difference', BOOT_SEED + 70_000 + len(paired_rows))
            exact = paired_mcnemar(paired['earlier_recovered'].tolist(), paired['later_recovered'].tolist())
            paired_rows.append({
                'scenario': label,
                'contrast': f'{later}_minus_{earlier}',
                'n_pairs': len(paired),
                'earlier_rate': float(paired['earlier_recovered'].mean()),
                'later_rate': float(paired['later_recovered'].mean()),
                'paired_rate_difference': float(paired['_difference'].mean()),
                'field_cluster_ci_lo': ci['lo'],
                'field_cluster_ci_hi': ci['hi'],
                'field_cluster_ci_collapsed': ci['collapsed'],
                **exact,
            })
            if label != 'positive_reference' and later == 'late' and earlier == 'early':
                primary_indices.append(len(paired_rows) - 1)
    paired_table = pd.DataFrame(paired_rows)
    adjusted = holm_adjust([float(paired_table.iloc[index]['mcnemar_p_iid']) for index in primary_indices])
    for index, p_holm in zip(primary_indices, adjusted):
        paired_table.loc[index, 'holm_p_iid_across_radius_primary_epoch_contrasts'] = p_holm
    return recovery, field_summary, paired_table


def _control_tables(trials: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    controls = trials[trials['trial_kind'].str.endswith('_ordinary_point')].copy()
    rows = []
    for radius in THROAT_RADII_KM:
        label = f'a{int(radius)}_ordinary_point'
        for epoch_index, (epoch, _, _) in enumerate(EPOCH_BINS):
            subset = controls[(controls['trial_kind'] == label) & (controls['epoch'] == epoch)]
            if len(subset) != 40:
                raise RuntimeError(f'Expected 40 ordinary controls in {label}/{epoch}; got {len(subset)}')
            ci = _cluster_ci(subset.assign(_value=subset['control_flag'].astype(float)), '_value', BOOT_SEED + 90_000 + int(radius) + epoch_index)
            rows.append({
                'scenario': label, 'epoch': epoch, 'n_trials': len(subset),
                'flags': int(subset['control_flag'].sum()),
                'flag_rate': float(subset['control_flag'].mean()),
                'field_cluster_ci_lo': ci['lo'], 'field_cluster_ci_hi': ci['hi'],
                'field_cluster_ci_collapsed': ci['collapsed'],
                'iid_one_sided_95_upper_if_zero': (1.0 - 0.05 ** (1.0 / len(subset))) if not subset['control_flag'].any() else None,
            })
    by_star = controls.groupby(['field', 'gaia_source_id'], as_index=False)['control_flag'].any()
    by_field = by_star.groupby('field')['control_flag'].agg(['sum', 'count']).reset_index()
    all_zero = int(by_star['control_flag'].sum()) == 0
    dep_rows = []
    for rho in (0.0, 0.01, 0.05, 0.10):
        dep_rows.append({
            'control_family': 'any ordinary-point false flag across 3 radii x 3 epochs per source',
            'rho_assumed': rho,
            'n_sources': int(len(by_star)),
            'flags': int(by_star['control_flag'].sum()),
            'field_counts': json.dumps({str(row.field): int(row['count']) for _, row in by_field.iterrows()}, sort_keys=True),
            'beta_binomial_zero_flag_upper_95': beta_binomial_zero_upper(by_field['count'].astype(int).tolist(), rho) if all_zero else None,
            'interpretation': 'assumption sensitivity; rho is not estimated' if all_zero else 'not computed because controls were not all zero',
        })
    return pd.DataFrame(rows), pd.DataFrame(dep_rows)


def _write_plot(recovery: pd.DataFrame, path: pathlib.Path) -> None:
    fig, ax = plt.subplots(figsize=(10.0, 5.8), constrained_layout=True)
    ellis = recovery[recovery['scenario'].str.endswith('_ellis')].copy()
    x = np.arange(len(THROAT_RADII_KM), dtype=float)
    colors = {'early': '#5470c6', 'middle': '#91cc75', 'late': '#ee6666'}
    offsets = {'early': -0.22, 'middle': 0.0, 'late': 0.22}
    for epoch, _, _ in EPOCH_BINS:
        sub = ellis[ellis['epoch'].eq(epoch)].set_index('scenario')
        vals = [float(sub.loc[f'a{int(radius)}_ellis', 'rate']) for radius in THROAT_RADII_KM]
        low = [max(0.0, vals[i] - float(sub.loc[f'a{int(radius)}_ellis', 'field_cluster_ci_lo'])) for i, radius in enumerate(THROAT_RADII_KM)]
        high = [max(0.0, float(sub.loc[f'a{int(radius)}_ellis', 'field_cluster_ci_hi']) - vals[i]) for i, radius in enumerate(THROAT_RADII_KM)]
        ax.errorbar(x + offsets[epoch], vals, yerr=[low, high], fmt='o', capsize=3, lw=1.5, color=colors[epoch], label=epoch.capitalize())
    ax.set_xticks(x, [f'{radius:,.0f} km' for radius in THROAT_RADII_KM])
    ax.set_ylim(-0.03, 1.03)
    ax.set_ylabel('Recovery fraction')
    ax.set_xlabel('Ellis throat radius (coupled physical scale)')
    ax.set_title('Frozen Detector v5 on independent archived ASAS-SN + Gaia schedules')
    ax.grid(axis='y', alpha=0.25)
    ax.legend(title='True peak epoch')
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    fig.savefig(path.with_suffix('.svg'))
    plt.close(fig)


def _report(summary: dict, recovery: pd.DataFrame, paired: pd.DataFrame, controls: pd.DataFrame) -> str:
    lines = [
        '# Phase 37 — Paired archived time-coverage sensitivity',
        '',
        f"**Execution status: `{summary['status']}`.** This is a simulation on {summary['n_sources']} selected archived schedules from four fields; it does not alter Phase 31’s real-sky result or Phase 35B’s null result.",
        '',
        '## Experiment',
        '',
        'Phase 37 used only the checksum-verified Phase 30 receipt archives already in the repository. It injected the same physically consistent signal scales into separate working copies of each source’s archived Gaia DR4 AL/G and ASAS-SN V3 measurements. Each source was tested at early, middle, and late TCB peak epochs, so the comparisons are paired on the same field, star, and background. The ordinary point-lens controls matched each Ellis trial in the physical parameters. Detector v5, its configuration, filtering, error calibration, and decision thresholds were unchanged.',
        '',
        'The primary outcome is a recovered Ellis trial if any passing full-band fit has `|fitted_t0 − true_t0| ≤ 0.5 tE`. Phase 31 window rows were not rescored. That keeps the run small and makes this a sensitivity test of the archived full-curve path.',
        '',
        '## Ellis recovery',
        '',
        '| Throat scale | Epoch | Recovered | Rate | 95% four-field cluster bootstrap |',
        '|---:|:---|---:|---:|:---:|',
    ]
    for row in recovery[recovery['scenario'].str.endswith('_ellis')].to_dict('records'):
        lines.append(f"| {row['median_throat_radius_km']:,.0f} km | {row['epoch']} | {row['successes']}/{row['n_trials']} | {row['rate']:.1%} | [{row['field_cluster_ci_lo']:.1%}, {row['field_cluster_ci_hi']:.1%}]" )
    lines += [
        '',
        'The three throat-radius settings change `θE`, `tE`, and `πE` together under the stated 2 kpc source, 1 kpc lens, and 50 km/s transverse-speed geometry. Their recovery differences cannot be attributed to one parameter alone. Confidence intervals resample four whole fields and are coarse with only four clusters.',
        '',
        'The secondary fixed ±60-day recovery rule is also recorded in `recovery_by_radius_epoch.csv`; half-`tE` matching is the preregistered primary outcome.',
        '',
        'The Phase 35A-like positive-reference controls recovered as follows:',
        '',
        '| Epoch | Recovered | Rate | 95% four-field cluster bootstrap |',
        '|:---|---:|---:|:---:|',
    ]
    for row in recovery[recovery['scenario'].eq('positive_reference')].to_dict('records'):
        lines.append(f"| {row['epoch']} | {row['successes']}/{row['n_trials']} | {row['rate']:.1%} | [{row['field_cluster_ci_lo']:.1%}, {row['field_cluster_ci_hi']:.1%}] |")
    lines += [
        '',
        '## Paired epoch contrasts',
        '',
        '| Scenario | Contrast | Earlier | Later | Paired difference | 95% field-cluster CI | Nominal paired p | Holm p for early→late scale tests |',
        '|:---|:---|---:|---:|---:|:---:|---:|---:|',
    ]
    for row in paired.to_dict('records'):
        holm = row.get('holm_p_iid_across_radius_primary_epoch_contrasts')
        holm_text = '' if pd.isna(holm) else f'{float(holm):.4f}'
        lines.append(f"| {row['scenario']} | {row['contrast']} | {row['earlier_rate']:.1%} | {row['later_rate']:.1%} | {row['paired_rate_difference']:+.1%} | [{row['field_cluster_ci_lo']:+.1%}, {row['field_cluster_ci_hi']:+.1%}] | {row['mcnemar_p_iid']:.4f} | {holm_text} |")
    lines += [
        '',
        'The exact paired McNemar p-values assume independent sources and are shown as nominal sensitivity checks; they do not correct for within-field dependence. The field-cluster bootstrap is the primary uncertainty summary. A four-field pilot cannot estimate field correlation reliably.',
        '',
        '## Ordinary point-lens controls',
        '',
        '| Matched scale | Epoch | False flags | Rate | 95% field-cluster interval |',
        '|:---|:---|---:|---:|:---:|',
    ]
    for row in controls.to_dict('records'):
        lines.append(f"| {row['scenario']} | {row['epoch']} | {row['flags']}/{row['n_trials']} | {row['flag_rate']:.1%} | [{row['field_cluster_ci_lo']:.1%}, {row['field_cluster_ci_hi']:.1%}]" )
    lines += [
        '',
        '## Evidence boundaries',
        '',
        '- Phase 31’s archived real-sky result remains 0/115 stars, 0/180 full-band curves, and 0/718 window bands; Phase 35B remains unchanged. Injections are not newly searched stars.',
        '- No astronomical service was queried. The raw inputs are the pre-existing, checksum-verified Phase 30 archives.',
        '- This tests recovery on 40 selected schedules in four archived fields. It is not a population estimate, survey-readiness result, physical abundance limit, or discovery claim.',
        '- High-radius trials have long `tE` and can span multiple epoch bins; the epoch label is the injected true `t0`, not a claim that the entire light curve falls inside that epoch.',
        '- Only full-band curves were scored. Window-level outcomes are not inferred from this run.',
        '',
        '## Reproducibility',
        '',
        f"- Trials: `{summary['n_trials']}`; score jobs: `{summary['expected_jobs']}`; evaluated: `{summary['evaluated_jobs']}`; errors: `{summary['error_jobs']}`.",
        f"- Cohort-key SHA-256: `{summary['cohort_key_sha256']}`.",
        f"- Blind-input lock SHA-256: `{summary['blind_input_lock_sha256']}`.",
        f"- Scores lock SHA-256: `{summary['scores_lock_sha256']}`.",
        f"- Hidden-truth lock SHA-256: `{summary['truth_lock_sha256']}`.",
        '- The blinded raw score rows and hidden truth are preserved as separate, time-limited Actions artifacts; the repository PR contains aggregate tables only.',
        '',
        '## Recommended next action',
        '',
        summary['recommended_next_action'],
        '',
    ]
    return '\n'.join(lines)


def reduce_results(blind_dir: pathlib.Path, score_dir: pathlib.Path, truth_dir: pathlib.Path,
                   lock_dir: pathlib.Path, out_dir: pathlib.Path) -> dict:
    blind_dir, score_dir, truth_dir, lock_dir, out_dir = map(pathlib.Path, (blind_dir, score_dir, truth_dir, lock_dir, out_dir))
    B28.verify_sha_lock(blind_dir, 'BLIND_INPUT_LOCK.sha256')
    B28.verify_sha_lock(lock_dir, 'SCORES_LOCK.sha256')
    lock_summary = json.loads((lock_dir / 'scores_summary_blind.json').read_text())
    if not lock_summary.get('all_jobs_present_once') or not lock_summary.get('all_jobs_evaluated'):
        raise RuntimeError('Refusing truth unblind because the score lock is incomplete')
    blind_lock_sha = P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')
    truth, injections = _verify_truth(truth_dir, blind_lock_sha)
    jobs = pd.read_csv(blind_dir / 'blind_jobs.csv', dtype={'job_key': str, 'opaque_trial_id': str, 'gaia_source_id': str})
    scores = pd.read_csv(lock_dir / 'raw_scores_blind.csv.gz', dtype={'job_key': str, 'opaque_trial_id': str, 'gaia_source_id': str})
    trial, scored_truth = _trial_outcomes(truth, scores, jobs)
    if len(trial) != EXPECTED_TRIALS or len(jobs) != EXPECTED_JOBS:
        raise RuntimeError('Phase 37 row counts differ from the preregistered design')
    if not trial['complete'].all():
        raise RuntimeError('Incomplete trial found after hidden-truth join')
    recovery, field_summary, paired = _recovery_tables(trial)
    controls, dependence = _control_tables(trial)
    out_dir.mkdir(parents=True, exist_ok=True)
    trial.to_csv(out_dir / 'trial_outcomes.csv', index=False, lineterminator='\n')
    scored_truth.to_csv(out_dir / 'job_outcomes.csv.gz', index=False, lineterminator='\n', compression={'method': 'gzip', 'mtime': 0})
    injections.to_csv(out_dir / 'injection_diagnostics.csv', index=False, lineterminator='\n')
    recovery.to_csv(out_dir / 'recovery_by_radius_epoch.csv', index=False, lineterminator='\n')
    field_summary.to_csv(out_dir / 'field_recovery.csv', index=False, lineterminator='\n')
    paired.to_csv(out_dir / 'paired_epoch_tests.csv', index=False, lineterminator='\n')
    controls.to_csv(out_dir / 'ordinary_control_summary.csv', index=False, lineterminator='\n')
    dependence.to_csv(out_dir / 'control_dependence_sensitivity.csv', index=False, lineterminator='\n')
    _write_plot(recovery, out_dir / 'epoch_recovery.png')

    errors = int(scores['status'].ne('evaluated').sum())
    flags = int(trial.loc[trial['trial_kind'].str.endswith('_ordinary_point'), 'control_flag'].sum())
    late_early = paired[(paired['contrast'] == 'late_minus_early') & paired['scenario'].str.endswith('_ellis')]
    pooled_diffs = []
    for sid, group in trial[trial['trial_kind'].str.endswith('_ellis')].groupby('gaia_source_id', sort=True):
        ep = group[group['epoch'].isin(['early', 'late'])].pivot(index='trial_kind', columns='epoch', values='recovered_half_tE')
        pooled_diffs.append(float((ep['late'].astype(float) - ep['early'].astype(float)).mean()))
    by_star_diff = trial[trial['trial_kind'].str.endswith('_ellis')].groupby('gaia_source_id')['field'].first().to_dict()
    pooled = pd.DataFrame({'gaia_source_id': [sid for sid, _ in zip(sorted(by_star_diff), pooled_diffs)], 'difference': pooled_diffs})
    pooled['field'] = pooled['gaia_source_id'].map(by_star_diff)
    pooled_ci = _cluster_ci(pooled, 'difference', BOOT_SEED + 123_456)
    summary = {
        'status': 'COMPLETE' if errors == 0 else 'INCOMPLETE_SCORE_ERRORS',
        'n_sources': int(trial['gaia_source_id'].nunique()),
        'n_fields': int(trial['field'].nunique()),
        'n_trials': len(trial),
        'expected_jobs': len(jobs),
        'evaluated_jobs': int(scores['status'].eq('evaluated').sum()),
        'error_jobs': errors,
        'ordinary_point_control_flags': flags,
        'ordinary_point_control_trials': int(trial['trial_kind'].str.endswith('_ordinary_point').sum()),
        'primary_pooled_late_minus_early_mean_over_three_radii': float(np.mean(pooled_diffs)),
        'primary_pooled_late_minus_early_field_cluster_ci_lo': pooled_ci['lo'],
        'primary_pooled_late_minus_early_field_cluster_ci_hi': pooled_ci['hi'],
        'primary_pooled_late_minus_early_cluster_ci_collapsed': pooled_ci['collapsed'],
        'primary_ellis_late_early_nominal_mcnemar_p_by_radius': {
            str(row['scenario']): float(row['mcnemar_p_iid']) for row in late_early.to_dict('records')
        },
        'cohort_key_sha256': json.loads((blind_dir / 'blind_manifest.json').read_text())['cohort_key_sha256'],
        'blind_input_lock_sha256': blind_lock_sha,
        'scores_lock_sha256': P34.sha256_file(lock_dir / 'SCORES_LOCK.sha256'),
        'truth_lock_sha256': P34.sha256_file(truth_dir / 'TRUTH_LOCK.sha256'),
        'physical_parameters': [physical_geometry_summary(float(radius)) for radius in THROAT_RADII_KM],
        'field_counts': {field: int(trial[trial['field'].eq(field)]['gaia_source_id'].nunique()) for field in FIELDS},
        'historical_results_preserved': {
            'phase31_real_sky_stars': 115,
            'phase31_real_sky_flags': 0,
            'phase31_full_band_curves': 180,
            'phase31_window_bands': 718,
            'phase35b_real_sky_result_changed': False,
        },
        'dependence_analysis': {
            'resampling_unit': 'whole field; all repeated within-source epoch and radius outcomes retained together',
            'n_independent_field_clusters': int(trial['field'].nunique()),
            'ordinary_controls_by_source_collapsed': True,
            'rho_scenarios': [0.0, 0.01, 0.05, 0.10],
            'rho_estimated_from_data': False,
        },
        'limitations': [
            'four held-out fields make cluster intervals coarse and prevent reliable estimation of field correlation',
            '40 selected schedules are a bounded simulation cohort, not a population sample',
            'only the historical full-band detector jobs were scored; locked window jobs were not replayed',
            'long-timescale injected events can span more than one named epoch bin',
        ],
    }
    summary['recommended_next_action'] = _recommend(summary, recovery, controls)
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    (out_dir / 'REPORT.md').write_text(_report(summary, recovery, paired, controls))
    manifest_paths = sorted(path for path in out_dir.iterdir() if path.is_file() and path.name not in ('OUTPUT_MANIFEST.sha256', 'RESULTS_SHA256SUMS.txt'))
    (out_dir / 'OUTPUT_MANIFEST.sha256').write_text(''.join(
        f'{P34.sha256_file(path)}  {path.name}\n' for path in manifest_paths
    ))
    B28.verify_sha_lock(out_dir, 'OUTPUT_MANIFEST.sha256')
    (out_dir / 'RESULTS_SHA256SUMS.txt').write_text((out_dir / 'OUTPUT_MANIFEST.sha256').read_text())
    return summary


def physical_geometry_summary(radius: float) -> dict:
    from phase36_physics import physical_geometry
    geometry = physical_geometry(radius)
    return {key: geometry[key] for key in ('throat_radius_km', 'theta_e_mas', 't_e_days', 'pi_e', 'source_distance_kpc', 'lens_distance_kpc', 'transverse_speed_km_s')}


def _recommend(summary: dict, recovery: pd.DataFrame, controls: pd.DataFrame) -> str:
    if summary['error_jobs']:
        return 'Do not compare epoch recovery rates until the incomplete jobs are resolved under the same locked inputs; preserve this run and ask for a separately bounded repair decision.'
    if summary['ordinary_point_control_flags']:
        return 'Treat the current specificity as unresolved; review the matched point-lens false flags and their locked fits before designing another sensitivity test.'
    if summary['primary_pooled_late_minus_early_field_cluster_ci_lo'] > 0.0:
        return 'Retain the finding that late-mission coverage improves average physical-trial recovery on these four fields, and make the next review decision about whether a broader archived-field validation is warranted.'
    if summary['primary_pooled_late_minus_early_field_cluster_ci_hi'] < 0.0:
        return 'Retain the finding that early-mission recovery is higher on these four fields, and make the next review decision about whether the field/time coverage mechanism should be examined from the locked cadence summaries.'
    rates = recovery[recovery['scenario'].str.endswith('_ellis')]
    spread = float(rates['rate'].max() - rates['rate'].min()) if len(rates) else 0.0
    if spread >= 0.25:
        return 'Review the radius-by-epoch recovery table and nominate a specific physical scale and mission epoch for a separately authorized follow-up; the four-field intervals do not resolve a general time effect.'
    return 'Treat this as an inconclusive four-field sensitivity pilot; review the field-level paired table before deciding whether any later archived-data experiment is justified.'


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest='command', required=True)
    lock_parser = subparsers.add_parser('lock')
    lock_parser.add_argument('--blind-dir', required=True, type=pathlib.Path)
    lock_parser.add_argument('--score-dir', required=True, type=pathlib.Path)
    lock_parser.add_argument('--out', required=True, type=pathlib.Path)
    reduce_parser = subparsers.add_parser('reduce')
    reduce_parser.add_argument('--blind-dir', required=True, type=pathlib.Path)
    reduce_parser.add_argument('--score-dir', required=True, type=pathlib.Path)
    reduce_parser.add_argument('--truth-dir', required=True, type=pathlib.Path)
    reduce_parser.add_argument('--lock-dir', required=True, type=pathlib.Path)
    reduce_parser.add_argument('--out', required=True, type=pathlib.Path)
    args = parser.parse_args()
    if args.command == 'lock':
        print(json.dumps(lock_scores(args.blind_dir, args.score_dir, args.out), indent=2), flush=True)
    else:
        print(json.dumps(reduce_results(args.blind_dir, args.score_dir, args.truth_dir, args.lock_dir, args.out), indent=2), flush=True)

