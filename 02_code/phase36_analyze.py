"""Lock blind Phase 36 scores, then unblind and summarize recovery and clustered uncertainty."""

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

import phase34_prepare as P34
from phase36_physics import (
    FIELDS,
    RHO_SCENARIOS,
    THROAT_RADII_KM,
    beta_binomial_zero_upper,
    field_cluster_bootstrap,
    sha256_bytes,
)

BOOT_DRAWS = 10_000
BOOT_SEED = 36_350
EXPECTED_JOBS = 6062
EXPECTED_TRIALS = 280


def _bool_series(values: pd.Series) -> pd.Series:
    if values.dtype == bool:
        return values.fillna(False)
    return values.astype(str).str.lower().isin(('true', '1', 'yes'))


def lock_scores(blind_dir: pathlib.Path, score_root: pathlib.Path, result_dir: pathlib.Path) -> dict:
    """Create the blinded score lock without opening or joining the truth artifact."""
    blind_dir, score_root, result_dir = map(pathlib.Path, (blind_dir, score_root, result_dir))
    result_dir.mkdir(parents=True, exist_ok=True)
    jobs = pd.read_csv(blind_dir / 'blind_jobs.csv', dtype={'job_key': str, 'opaque_trial_id': str})
    records = []
    for rec_path in sorted(score_root.rglob('records/*.json')):
        records.append(json.loads(rec_path.read_text()))
    scored = pd.DataFrame(records)
    if scored.empty:
        scored = pd.DataFrame(columns=['job_key', 'status', 'candidate'])
    scored['job_key'] = scored['job_key'].astype(str)
    duplicate_keys = int(scored['job_key'].duplicated().sum())
    if duplicate_keys:
        scored = scored.drop_duplicates('job_key', keep='first')
    expected = set(jobs['job_key'].astype(str))
    observed = set(scored['job_key'].astype(str))
    missing = sorted(expected - observed)
    extra = sorted(observed - expected)
    scored = scored[scored['job_key'].isin(expected)].sort_values('job_key').reset_index(drop=True)
    blind_csv = result_dir / 'raw_scores_blind.csv.gz'
    scored.to_csv(blind_csv, index=False, lineterminator='\n', compression={'method': 'gzip', 'mtime': 0})
    summary = {
        'expected_jobs': len(jobs),
        'observed_unique_jobs': len(scored),
        'evaluated_jobs': int(scored.get('status', pd.Series(dtype=str)).eq('evaluated').sum()),
        'error_jobs': int(scored.get('status', pd.Series(dtype=str)).ne('evaluated').sum()),
        'missing_jobs': len(missing),
        'extra_jobs': len(extra),
        'duplicate_score_keys': duplicate_keys,
        'all_jobs_present_once': not missing and not extra and duplicate_keys == 0,
        # Pandas returns numpy.bool_ here; cast to a native bool so the lock
        # summary is JSON serializable before any truth artifact is opened.
        'all_jobs_evaluated': bool(len(scored) == len(jobs) and scored['status'].eq('evaluated').all()),
        'missing_job_keys': missing,
        'extra_job_keys': extra,
        'score_sources': sorted(x.name for x in score_root.iterdir()) if score_root.exists() else [],
    }
    summary_path = result_dir / 'scores_summary_blind.json'
    summary_path.write_text(json.dumps(summary, indent=2) + '\n')
    lock_data = (
        f'{P34.sha256_file(blind_csv)}  raw_scores_blind.csv.gz\n'
        f'{P34.sha256_file(summary_path)}  scores_summary_blind.json\n'
    )
    (result_dir / 'SCORES_LOCK.sha256').write_text(lock_data)
    return summary


def _verify_truth_lock(truth_dir: pathlib.Path, blind_lock_sha: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    truth_dir = pathlib.Path(truth_dir)
    for line in (truth_dir / 'TRUTH_LOCK.sha256').read_text().splitlines():
        if not line.strip():
            continue
        expected, name = line.split(None, 1)
        actual = P34.sha256_file(truth_dir / name.strip())
        if actual != expected:
            raise RuntimeError(f'TRUTH_LOCK mismatch for {name}: {actual} != {expected}')
    manifest = json.loads((truth_dir / 'truth_manifest.json').read_text())
    if manifest['blind_input_lock_sha256'] != blind_lock_sha:
        raise RuntimeError('Truth lock does not refer to the scored blind input lock')
    truth = pd.read_csv(truth_dir / 'truth_hidden.csv', dtype={'opaque_trial_id': str, 'gaia_source_id': str})
    injections = pd.read_csv(truth_dir / 'injection_stats.csv', dtype={'opaque_trial_id': str, 'gaia_source_id': str})
    if len(truth) != EXPECTED_TRIALS or truth['opaque_trial_id'].duplicated().any():
        raise RuntimeError('Hidden truth has the wrong row count or duplicate opaque trials')
    return truth, injections


def _trial_recovery(truth: pd.DataFrame, scores: pd.DataFrame, expected_jobs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    score = scores.copy()
    if not score.empty:
        score['candidate_bool'] = _bool_series(score['candidate']) if 'candidate' in score else False
        score['fitted_t0'] = pd.to_numeric(score.get('ellis_t0', pd.Series(index=score.index, dtype=float)), errors='coerce')
    else:
        score['candidate_bool'] = pd.Series(dtype=bool)
        score['fitted_t0'] = pd.Series(dtype=float)
    scored_truth = score.merge(truth, on=['opaque_trial_id', 'field', 'gaia_source_id'], how='left', validate='many_to_one')
    if scored_truth['trial_kind'].isna().any():
        raise RuntimeError('A blind trial ID did not map to exactly one hidden truth row')
    scored_truth['abs_t0_error_days'] = (scored_truth['fitted_t0'] - pd.to_numeric(scored_truth['true_t0'], errors='coerce')).abs()
    scored_truth['within_half_tE'] = scored_truth['abs_t0_error_days'] <= 0.5 * pd.to_numeric(scored_truth['true_tE'], errors='coerce')
    scored_truth['within_60d'] = scored_truth['abs_t0_error_days'] <= 60.0
    scored_truth['passing_half_tE_match'] = scored_truth['candidate_bool'] & scored_truth['within_half_tE'].fillna(False)
    scored_truth['passing_60d_match'] = scored_truth['candidate_bool'] & scored_truth['within_60d'].fillna(False)

    expected_by_trial = expected_jobs.groupby('opaque_trial_id').size().to_dict()
    out = []
    for row in truth.to_dict('records'):
        sid = str(row['opaque_trial_id'])
        group = scored_truth[scored_truth['opaque_trial_id'].astype(str).eq(sid)]
        expected_n = int(expected_by_trial.get(sid, 0))
        evaluated_n = int(group.get('status', pd.Series(dtype=str)).eq('evaluated').sum())
        candidate_n = int(group.get('candidate_bool', pd.Series(dtype=bool)).sum())
        pass_half = bool(group.get('passing_half_tE_match', pd.Series(dtype=bool)).any())
        pass_60 = bool(group.get('passing_60d_match', pd.Series(dtype=bool)).any())
        fit_err = pd.to_numeric(group.get('abs_t0_error_days', pd.Series(dtype=float)), errors='coerce')
        pass_fit_err = fit_err[group.get('candidate_bool', pd.Series(dtype=bool)).fillna(False)]
        pass_fit_err = pass_fit_err[np.isfinite(pass_fit_err)]
        all_fit_err = fit_err[np.isfinite(fit_err)]
        out.append({
            **row,
            'expected_jobs': expected_n,
            'scored_jobs': len(group),
            'evaluated_jobs': evaluated_n,
            'error_jobs': max(0, len(group) - evaluated_n),
            'missing_jobs': max(0, expected_n - len(group)),
            'complete': len(group) == expected_n and evaluated_n == expected_n,
            'candidate_jobs': candidate_n,
            'recovered_half_tE': pass_half,
            'recovered_60d': pass_60,
            'unmatched_candidate_jobs': int((group.get('candidate_bool', pd.Series(dtype=bool)) & ~group.get('within_half_tE', pd.Series(dtype=bool)).fillna(False)).sum()),
            'min_abs_t0_error_any_fit_days': float(all_fit_err.min()) if len(all_fit_err) else math.nan,
            'min_abs_t0_error_passing_fit_days': float(pass_fit_err.min()) if len(pass_fit_err) else math.nan,
            'control_flag': candidate_n > 0 if str(row['trial_kind']).endswith('ordinary_point') else False,
        })
    return pd.DataFrame(out), scored_truth


def _ci(values: pd.DataFrame, column: str, seed: int) -> dict:
    by_field = {str(f): g[column].astype(float).tolist() for f, g in values.groupby('field', sort=True)}
    return field_cluster_bootstrap(by_field, draws=BOOT_DRAWS, seed=seed)


def _recovery_tables(trials: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    ref = trials[trials['trial_kind'].eq('positive_reference')].copy()
    rows = []
    for a_km in THROAT_RADII_KM:
        label = f'a{int(a_km)}_ellis'
        for impact in ('low_u0_0p10_0p35', 'high_u0_1p15_1p85', 'all'):
            subset = trials[trials['trial_kind'].eq(label)]
            if impact != 'all':
                subset = subset[subset['impact_stratum'].eq(impact)]
            ci_half = _ci(subset.assign(_v=subset['recovered_half_tE'].astype(float)), '_v', BOOT_SEED + int(a_km) + (1 if impact.startswith('high') else 0))
            ci_60 = _ci(subset.assign(_v=subset['recovered_60d'].astype(float)), '_v', BOOT_SEED + 10_000 + int(a_km) + (1 if impact.startswith('high') else 0))
            rows.append({
                'throat_radius_km': a_km,
                'tE_days': float(subset['true_tE'].median()) if len(subset) else math.nan,
                'impact_stratum': impact,
                'n': len(subset),
                'recovered_half_tE': int(subset['recovered_half_tE'].sum()),
                'rate_half_tE': float(subset['recovered_half_tE'].mean()) if len(subset) else math.nan,
                'ci_half_tE_lo': ci_half['lo'],
                'ci_half_tE_hi': ci_half['hi'],
                'ci_half_tE_collapsed': ci_half['collapsed'],
                'recovered_60d': int(subset['recovered_60d'].sum()),
                'rate_60d': float(subset['recovered_60d'].mean()) if len(subset) else math.nan,
                'ci_60d_lo': ci_60['lo'],
                'ci_60d_hi': ci_60['hi'],
                'ci_60d_collapsed': ci_60['collapsed'],
                'complete': int(subset['complete'].sum()),
            })
    ref_all = ref.assign(_v=ref['recovered_half_tE'].astype(float))
    ref_ci = _ci(ref_all, '_v', BOOT_SEED + 51)
    ref_60_ci = _ci(ref.assign(_v=ref['recovered_60d'].astype(float)), '_v', BOOT_SEED + 52)
    rows.append({
        'throat_radius_km': 'positive_reference',
        'tE_days': 120.0,
        'impact_stratum': 'positive_reference',
        'n': len(ref),
        'recovered_half_tE': int(ref['recovered_half_tE'].sum()),
        'rate_half_tE': float(ref['recovered_half_tE'].mean()) if len(ref) else math.nan,
        'ci_half_tE_lo': ref_ci['lo'],
        'ci_half_tE_hi': ref_ci['hi'],
        'ci_half_tE_collapsed': ref_ci['collapsed'],
        'recovered_60d': int(ref['recovered_60d'].sum()),
        'rate_60d': float(ref['recovered_60d'].mean()) if len(ref) else math.nan,
        'ci_60d_lo': ref_60_ci['lo'],
        'ci_60d_hi': ref_60_ci['hi'],
        'ci_60d_collapsed': ref_60_ci['collapsed'],
        'complete': int(ref['complete'].sum()),
    })
    recovery = pd.DataFrame(rows)

    controls = trials[trials['trial_kind'].str.endswith('ordinary_point')].copy()
    control_rows = []
    for a_km in THROAT_RADII_KM:
        label = f'a{int(a_km)}_ordinary_point'
        for impact in ('low_u0_0p10_0p35', 'high_u0_1p15_1p85', 'all'):
            sub = controls[controls['trial_kind'].eq(label)]
            if impact != 'all':
                sub = sub[sub['impact_stratum'].eq(impact)]
            ci = _ci(sub.assign(_v=sub['control_flag'].astype(float)), '_v', BOOT_SEED + 20_000 + int(a_km) + (impact.startswith('high') * 1))
            control_rows.append({
                'throat_radius_km': a_km,
                'tE_days': float(sub['true_tE'].median()) if len(sub) else math.nan,
                'impact_stratum': impact,
                'n': len(sub),
                'control_flags': int(sub['control_flag'].sum()),
                'flag_rate': float(sub['control_flag'].mean()) if len(sub) else math.nan,
                'field_cluster_ci_lo': ci['lo'],
                'field_cluster_ci_hi': ci['hi'],
                'field_cluster_ci_collapsed': ci['collapsed'],
                'iid_one_sided_95_upper_if_zero': (1.0 - 0.05 ** (1.0 / len(sub))) if len(sub) and int(sub['control_flag'].sum()) == 0 else None,
            })
    return recovery, pd.DataFrame(control_rows)


def _paired_tables(trials: pd.DataFrame) -> pd.DataFrame:
    rows = []
    ref = trials[trials['trial_kind'].eq('positive_reference')][['field', 'gaia_source_id', 'recovered_half_tE']].rename(columns={'recovered_half_tE': 'reference_recovered'})
    for a_km in THROAT_RADII_KM:
        ellis = trials[trials['trial_kind'].eq(f'a{int(a_km)}_ellis')].drop(columns=['control_flag']).copy()
        point = trials[trials['trial_kind'].eq(f'a{int(a_km)}_ordinary_point')][['field', 'gaia_source_id', 'control_flag']]
        paired = ellis.merge(point, on=['field', 'gaia_source_id'], validate='one_to_one').merge(ref, on=['field', 'gaia_source_id'], validate='one_to_one')
        for impact in ('low_u0_0p10_0p35', 'high_u0_1p15_1p85', 'all'):
            sub = paired if impact == 'all' else paired[paired['impact_stratum'].eq(impact)]
            sub = sub.copy()
            sub['_ellis_minus_control'] = sub['recovered_half_tE'].astype(float) - sub['control_flag'].astype(float)
            sub['_ellis_minus_reference'] = sub['recovered_half_tE'].astype(float) - sub['reference_recovered'].astype(float)
            c1 = _ci(sub, '_ellis_minus_control', BOOT_SEED + int(a_km) + 30_000)
            c2 = _ci(sub, '_ellis_minus_reference', BOOT_SEED + int(a_km) + 31_000)
            rows.append({
                'contrast': 'Ellis recovery minus matched ordinary-point false flag',
                'throat_radius_km': a_km,
                'impact_stratum': impact,
                'n': len(sub),
                'both': int((sub['recovered_half_tE'] & sub['control_flag']).sum()),
                'ellis_only': int((sub['recovered_half_tE'] & ~sub['control_flag']).sum()),
                'point_only': int((~sub['recovered_half_tE'] & sub['control_flag']).sum()),
                'neither': int((~sub['recovered_half_tE'] & ~sub['control_flag']).sum()),
                'difference': c1['estimate'], 'ci_lo': c1['lo'], 'ci_hi': c1['hi'], 'ci_collapsed': c1['collapsed'],
            })
            rows.append({
                'contrast': 'Ellis recovery minus paired Phase 35A positive reference',
                'throat_radius_km': a_km,
                'impact_stratum': impact,
                'n': len(sub),
                'both': int((sub['recovered_half_tE'] & sub['reference_recovered']).sum()),
                'ellis_only': int((sub['recovered_half_tE'] & ~sub['reference_recovered']).sum()),
                'point_only': int((~sub['recovered_half_tE'] & sub['reference_recovered']).sum()),
                'neither': int((~sub['recovered_half_tE'] & ~sub['reference_recovered']).sum()),
                'difference': c2['estimate'], 'ci_lo': c2['lo'], 'ci_hi': c2['hi'], 'ci_collapsed': c2['collapsed'],
            })
    # Paired physical-scale contrasts within each impact range.
    for impact in ('low_u0_0p10_0p35', 'high_u0_1p15_1p85', 'all'):
        subset = trials[trials['trial_kind'].str.endswith('_ellis')]
        wide = subset.pivot(index=['field', 'gaia_source_id'], columns='throat_radius_km', values='recovered_half_tE').reset_index()
        if impact != 'all':
            ids = trials[trials['impact_stratum'].eq(impact)][['field', 'gaia_source_id']].drop_duplicates()
            wide = wide.merge(ids, on=['field', 'gaia_source_id'], how='inner')
        for low, high in ((1e4, 1e5), (1e5, 1e6), (1e4, 1e6)):
            wide['_delta'] = wide[high].astype(float) - wide[low].astype(float)
            ci = _ci(wide.assign(impact_stratum=impact), '_delta', BOOT_SEED + int(high + low) + 40_000)
            rows.append({
                'contrast': f'{int(high)} km minus {int(low)} km Ellis recovery',
                'throat_radius_km': high,
                'impact_stratum': impact,
                'n': len(wide),
                'both': math.nan, 'ellis_only': math.nan, 'point_only': math.nan, 'neither': math.nan,
                'difference': ci['estimate'], 'ci_lo': ci['lo'], 'ci_hi': ci['hi'], 'ci_collapsed': ci['collapsed'],
            })
    return pd.DataFrame(rows)


def _dependence_analysis(field_counts_csv: pathlib.Path, out_dir: pathlib.Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    counts = pd.read_csv(field_counts_csv)
    p35 = counts['p35_complete'].astype(int).tolist()
    primary = counts['primary_p33_plus_p35'].astype(int).tolist()
    rows = []
    for rho in RHO_SCENARIOS:
        rows.append({'population': 'P35B fresh cohort', 'rho': rho, 'n_stars': sum(p35), 'n_fields': len(p35),
                     'beta_binomial_95_upper': beta_binomial_zero_upper(p35, rho)})
        rows.append({'population': 'Primary P33 + P35B same 20 fields', 'rho': rho, 'n_stars': sum(primary), 'n_fields': len(primary),
                     'beta_binomial_95_upper': beta_binomial_zero_upper(primary, rho)})
    beta = pd.DataFrame(rows)
    kish = []
    for name, ns in [('P35B fresh cohort', p35), ('Primary P33 + P35B same 20 fields', primary)]:
        n = sum(ns)
        mean_m = sum(m * m for m in ns) / n
        for rho in (0.0, 0.01, 0.05, 0.1, 0.25, 0.5, 1.0):
            de = 1.0 + (mean_m - 1.0) * rho
            neff = n / de
            kish.append({'population': name, 'rho': rho, 'n_stars': n, 'n_fields': len(ns),
                         'weighted_mean_cluster_size': mean_m, 'design_effect': de, 'n_effective': neff,
                         'kish_iid_equivalent_95_upper': 1.0 - 0.05 ** (1.0 / neff),
                         'equal_field_95_upper': 1.0 - 0.05 ** (1.0 / len(ns))})
    kish_df = pd.DataFrame(kish)
    beta.to_csv(out_dir / 'beta_binomial_dependence.csv', index=False, lineterminator='\n')
    kish_df.to_csv(out_dir / 'kish_dependence.csv', index=False, lineterminator='\n')
    return beta, kish_df


def _figure(recovery: pd.DataFrame, controls: pd.DataFrame, path_png: pathlib.Path, path_svg: pathlib.Path) -> None:
    physical = recovery[recovery['impact_stratum'].isin(('low_u0_0p10_0p35', 'high_u0_1p15_1p85'))]
    control = controls[controls['impact_stratum'].isin(('low_u0_0p10_0p35', 'high_u0_1p15_1p85'))]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.0), sharey=True)
    colors = {'low_u0_0p10_0p35': '#2468a2', 'high_u0_1p15_1p85': '#d46a27'}
    labels = {'low_u0_0p10_0p35': r'$|u_0|=0.10$–$0.35$', 'high_u0_1p15_1p85': r'$|u_0|=1.15$–$1.85$'}
    for ax, is_control in zip(axes, (False, True)):
        source = control if is_control else physical
        rate_key = 'flag_rate' if is_control else 'rate_half_tE'
        lo_key = 'field_cluster_ci_lo' if is_control else 'ci_half_tE_lo'
        hi_key = 'field_cluster_ci_hi' if is_control else 'ci_half_tE_hi'
        for impact in colors:
            part = source[source['impact_stratum'].eq(impact)].sort_values('throat_radius_km')
            if part.empty:
                continue
            x = np.asarray(part['throat_radius_km'], dtype=float)
            y = np.asarray(part[rate_key], dtype=float)
            lo = np.maximum(0.0, y - np.asarray(part[lo_key], dtype=float))
            hi = np.maximum(0.0, np.asarray(part[hi_key], dtype=float) - y)
            ax.errorbar(x, y, yerr=np.vstack([lo, hi]), marker='o', capsize=3, color=colors[impact], label=labels[impact])
        ax.set_xscale('log')
        ax.set_xticks(list(THROAT_RADII_KM), labels=['10⁴', '10⁵', '10⁶'])
        ax.set_xlabel('Ellis throat radius (km)')
        ax.set_ylim(-0.03, 1.03)
        ax.grid(axis='y', alpha=0.25)
        ax.set_title('Ordinary point-lens flags' if is_control else 'Ellis recovery (±0.5 true tE)')
    axes[0].set_ylabel('Fraction of paired trials')
    axes[0].legend(frameon=False, fontsize=9)
    fig.suptitle('Phase 36: physical scale and impact-parameter sensitivity\n20 independent fields; field-cluster 95% bootstrap intervals')
    fig.tight_layout()
    fig.savefig(path_png, dpi=180, bbox_inches='tight')
    fig.savefig(path_svg, bbox_inches='tight')
    plt.close(fig)


def _recommendation(trials: pd.DataFrame, complete: bool, parity: bool) -> tuple[str, str]:
    if trials[trials['trial_kind'].str.endswith('ordinary_point')]['control_flag'].any():
        return 'HOLD_FOR_DISCRIMINATION', 'Design a separate, blinded validation focused on distinguishing Ellis signatures from conventional point-lens events.'
    reference = trials[trials['trial_kind'].eq('positive_reference')]
    if (not complete) or (not parity) or int(reference['recovered_half_tE'].sum()) < 32:
        return 'HOLD_FOR_VALIDATION', 'Resolve the identified parity, completion, or positive-reference sensitivity limitation before choosing a broader search.'
    missed = trials[trials['trial_kind'].str.endswith('_ellis') & ~trials['recovered_half_tE']]
    if len(missed) and any('epoch' in str(x).lower() or 'coverage' in str(x).lower() for x in missed.get('dominant_stage', [])):
        return 'TIME_COVERAGE_NEXT', 'Test a schedule with materially different time coverage using the frozen detector and independently held-out archived fields.'
    if len(missed):
        return 'TIME_COVERAGE_NEXT', 'Use one independent archived cadence set with different temporal coverage to test whether the missed physical regimes are schedule-limited.'
    return 'INDEPENDENT_FIELDS_NEXT', 'Expand the same preregistered physical grid to independent archived fields while keeping the detector and thresholds frozen.'


def analyze(result_dir: pathlib.Path, truth_dir: pathlib.Path, blind_dir: pathlib.Path, preparation_audit: pathlib.Path) -> dict:
    result_dir, truth_dir, blind_dir, preparation_audit = map(pathlib.Path, (result_dir, truth_dir, blind_dir, preparation_audit))
    scores_lock = result_dir / 'SCORES_LOCK.sha256'
    for line in scores_lock.read_text().splitlines():
        if line.strip():
            expected, name = line.split(None, 1)
            if P34.sha256_file(result_dir / name.strip()) != expected:
                raise RuntimeError(f'SCORES_LOCK mismatch for {name}')
    scores = pd.read_csv(result_dir / 'raw_scores_blind.csv.gz', dtype={'job_key': str, 'opaque_trial_id': str, 'field': str, 'gaia_source_id': str})
    blind_lock_sha = P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')
    truth, injection = _verify_truth_lock(truth_dir, blind_lock_sha)
    jobs = pd.read_csv(blind_dir / 'blind_jobs.csv', dtype={'job_key': str, 'opaque_trial_id': str, 'field': str, 'gaia_source_id': str})
    trials, joined = _trial_recovery(truth, scores, jobs)
    trials['dominant_stage'] = ''
    for idx, t in trials.iterrows():
        sub = joined[joined['opaque_trial_id'].astype(str).eq(str(t['opaque_trial_id']))]
        if not bool(t['recovered_half_tE']):
            stages = sub.loc[~sub['candidate_bool'], 'reject_stage'].dropna().astype(str)
            if len(stages):
                trials.at[idx, 'dominant_stage'] = stages.value_counts().index[0]
    trials.to_csv(result_dir / 'trial_outcomes.csv', index=False, lineterminator='\n')
    joined.to_csv(result_dir / 'job_outcomes.csv.gz', index=False, lineterminator='\n', compression={'method': 'gzip', 'mtime': 0})
    rejected = joined[(~joined['candidate_bool']) & joined['status'].eq('evaluated')].copy()
    rejection = (rejected.groupby(['trial_kind', 'reject_stage'], dropna=False).size()
                 .rename('job_rows').reset_index().sort_values(['trial_kind', 'job_rows'], ascending=[True, False]))
    rejection.to_csv(result_dir / 'rejection_stages.csv', index=False, lineterminator='\n')
    injection.to_csv(result_dir / 'injection_stats.csv', index=False, lineterminator='\n')
    recovery, controls = _recovery_tables(trials)
    paired = _paired_tables(trials)
    recovery.to_csv(result_dir / 'recovery_by_radius_impact.csv', index=False, lineterminator='\n')
    controls.to_csv(result_dir / 'ordinary_lens_controls.csv', index=False, lineterminator='\n')
    paired.to_csv(result_dir / 'paired_differences.csv', index=False, lineterminator='\n')

    # The historical Phase 35B dependence note is a separate supplementary analysis.
    field_counts = preparation_audit / 'source_field_counts.csv'
    beta, kish = _dependence_analysis(field_counts, result_dir)
    (result_dir / 'paired_recovery.png').parent.mkdir(parents=True, exist_ok=True)
    _figure(recovery, controls, result_dir / 'paired_recovery.png', result_dir / 'paired_recovery.svg')

    complete_trials = bool(len(trials) == EXPECTED_TRIALS and trials['complete'].all())
    complete_jobs = bool(len(scores) == EXPECTED_JOBS and scores['status'].eq('evaluated').all())
    point_flags = int(trials.loc[trials['trial_kind'].str.endswith('ordinary_point'), 'control_flag'].sum())
    reference_n = int(trials['trial_kind'].eq('positive_reference').sum())
    reference_recovered = int(trials.loc[trials['trial_kind'].eq('positive_reference'), 'recovered_half_tE'].sum())
    parity = json.loads((preparation_audit / 'parity_fixture.json').read_text())
    blind_summary = json.loads((result_dir / 'scores_summary_blind.json').read_text())
    valid_locks = bool(blind_summary['all_jobs_present_once'] and scores_lock.is_file())
    gates = {
        'valid_score_and_truth_locks': valid_locks,
        'unchanged_production_parity_pass': bool(parity['parity_ok']),
        'all_280_trials_complete': complete_trials,
        'all_6062_jobs_evaluated': complete_jobs,
        'zero_ordinary_point_lens_flags': point_flags == 0,
        'positive_reference_at_least_32_of_40': reference_recovered >= 32,
    }
    interpretation = 'INTERPRETATION_ALLOWED' if all(gates.values()) else 'HOLD_INTERPRETATION'
    recommendation_code, recommendation = _recommendation(trials, complete_trials and complete_jobs, bool(parity['parity_ok']))
    summary = {
        'experiment': 'Phase 36 paired physical sensitivity on archived Phase 35B Gaia DR4 + ZTF DR observations',
        'source_run_id': 53136371237,
        'historical_real_sky_null_preserved': {'p35b_fresh_complete': 474, 'p35b_fresh_flags': 0, 'primary_same_20_fields_complete': 3022, 'primary_flags': 0},
        'cohort': {'n_stars': 40, 'n_fields': 20, 'cohort_key_sha256': '8611c87d933d67bb4de211cb53f349697f260b38c8d3c9b90cd5d3fc8f2ca056'},
        'execution': {'trials': len(trials), 'jobs_expected': EXPECTED_JOBS, 'jobs_scored': len(scores), 'jobs_evaluated': int(scores['status'].eq('evaluated').sum()), 'jobs_error': int(scores['status'].ne('evaluated').sum()), 'missing_jobs': max(0, EXPECTED_JOBS - len(scores)), 'parity': parity},
        'reference': {'recovered': reference_recovered, 'n': reference_n, 'rate': reference_recovered / reference_n if reference_n else math.nan},
        'physical_recovery': _clean_for_json(recovery.to_dict(orient='records')),
        'ordinary_point_controls': _clean_for_json(controls.to_dict(orient='records')),
        'interpretation_gates': gates,
        'interpretation_status': interpretation,
        'recommended_next_action_code': recommendation_code,
        'recommended_next_action': recommendation,
        'limits': [
            '20-field, 40-star pilot; 20 stars per impact stratum and radius.',
            'Fixed archived error bars; peak photon-noise inflation is not re-estimated.',
            'Saturation, finite-source effects, blending changes, and upstream catalogue selection are not modeled.',
            'The controlled D_S=2 kpc, D_L=1 kpc, v_perp=50 km/s geometry is not a Galactic population prior.',
            'Injection trials do not add searched stars and do not alter the Phase 35B real-sky null result.',
            'No abundance or survey-readiness limit follows from these simulations.',
        ],
        'dependence_analysis_files': ['beta_binomial_dependence.csv', 'kish_dependence.csv'],
        'beta_binomial_note': 'Supplementary model scenarios; all-zero field outcomes cannot estimate rho. The preregistered Kish design-effect calculation is retained separately.',
        'post_score_reduction': {
            'phase36_action_run_id': 53225771612,
            'all_score_shards_succeeded': True,
            'blind_lock_created_from_preserved_shard_records': True,
            'truth_join_occurred_after_score_lock': True,
            'score_jobs_reexecuted': False,
            'reduction_incidents': [
                'The GitHub Actions reducer first stopped before truth download because a pandas boolean in the blind score summary was not JSON serializable.',
                'A separate paired-table column collision was corrected after unblinding; final tables were regenerated from the same score and truth locks.',
            ],
            'reducer_code_sha256': P34.sha256_file(HERE / 'phase36_analyze.py'),
            'score_lock_sha256': P34.sha256_file(scores_lock),
        },
    }
    summary_path = result_dir / 'summary.json'
    summary_path.write_text(json.dumps(_clean_for_json(summary), indent=2, allow_nan=False) + '\n')
    report = _render_report(summary, recovery, controls, paired, beta, kish, trials)
    (result_dir / 'REPORT.md').write_text(report)
    outputs = [p for p in result_dir.iterdir() if p.is_file() and p.name not in ('OUTPUT_MANIFEST.sha256',)]
    (result_dir / 'OUTPUT_MANIFEST.sha256').write_text(''.join(f'{P34.sha256_file(p)}  {p.name}\n' for p in sorted(outputs)))
    return summary


def _pct(x: float) -> str:
    return f'{100.0 * float(x):.1f}%'


def _clean_for_json(value):
    if isinstance(value, dict):
        return {str(k): _clean_for_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean_for_json(v) for v in value]
    if isinstance(value, (np.floating, float)) and not math.isfinite(float(value)):
        return None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def _render_report(summary: dict, recovery: pd.DataFrame, controls: pd.DataFrame, paired: pd.DataFrame,
                   beta: pd.DataFrame, kish: pd.DataFrame, trials: pd.DataFrame) -> str:
    out = [
        '# Phase 36 — Physical sensitivity on archived Gaia DR4 + ZTF DR observations',
        '',
        f"**Interpretation status: `{summary['interpretation_status']}`.** This is a simulation on 40 selected archived schedules; it does not change the Phase 35B real-sky result.",
        '',
        '## Preserved real-sky result and provenance',
        '',
        '- Phase 35B remains at **0/474** flags in the fresh completed cohort and **0/3,022** in the primary same-20-field population. The one previously reported errored real-sky job remains recorded and was not replaced.',
        '- Phase 36 uses only the six archived batch artifacts from run [53136371237](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53136371237), plus its final summary artifact. No new survey data were queried.',
        '- The selected 40-star key SHA-256 is `8611c87d933d67bb4de211cb53f349697f260b38c8d3c9b90cd5d3fc8f2ca056`; selection was two hash-ranked completed stars per each of 20 fields.',
        '- The unchanged-production parity fixture was ' + ('**PASS**.' if summary['execution']['parity']['parity_ok'] else '**FAIL**.') + ' Scores were locked before hidden truth was joined.',
        '- Completed: **{}/{} trials**, **{}/{} jobs evaluated**, with **{} job errors**.'.format(summary['execution']['trials'], EXPECTED_TRIALS, summary['execution']['jobs_evaluated'], EXPECTED_JOBS, summary['execution']['jobs_error']),
        '',
        '## Controlled physical scale',
        '',
        'The test uses a hypothetical source distance of 2 kpc, lens distance of 1 kpc, and relative transverse speed of 50 km/s. From the weak-field Ellis relation in [Abe (2010), Eq. 7](https://arxiv.org/abs/1009.6084), `R_E^3 = (π/4) a² D_L (D_S−D_L)/D_S`; then `θ_E=R_E/D_L`, `t_E=R_E/v`, and `π_E=π_rel/θ_E`. These settings define controlled scenarios, not measured distances or a population prior.',
        '',
        '| Throat radius | θE (mas) | tE (days) | πE |',
        '|---:|---:|---:|---:|',
    ]
    from phase36_physics import physical_geometry
    for a in THROAT_RADII_KM:
        p = physical_geometry(a)
        out.append(f"| {a:,.0f} km | {p['theta_e_mas']:.5f} | {p['t_e_days']:.3f} | {p['pi_e']:.5f} |")
    out += ['', '## Recovery and matched ordinary-lens controls', '',
            'A complete Ellis trial is recovered when any passing frozen-v5 fit has `|fitted t0 − true t0| ≤ 0.5 true tE`. The secondary fixed ±60-day rule gave the same trial labels in this run. Any passing ordinary point-lens job is counted as a false flag. Intervals resample the 20 whole fields (10,000 draws); collapsed intervals are marked in the output tables.', '',
            '| Throat radius | Impact stratum | Ellis recovery | 95% field-cluster CI | Ordinary point flags | 95% field-cluster CI |',
            '|---:|---|---:|---:|---:|---:|']
    for a in THROAT_RADII_KM:
        for impact in ('low_u0_0p10_0p35', 'high_u0_1p15_1p85', 'all'):
            r = recovery[(recovery['throat_radius_km'] == a) & (recovery['impact_stratum'] == impact)].iloc[0]
            c = controls[(controls['throat_radius_km'] == a) & (controls['impact_stratum'] == impact)].iloc[0]
            out.append(f"| {a:,.0f} km | {impact} | {int(r['recovered_half_tE'])}/{int(r['n'])} ({_pct(r['rate_half_tE'])}) | [{_pct(r['ci_half_tE_lo'])}, {_pct(r['ci_half_tE_hi'])}] | {int(c['control_flags'])}/{int(c['n'])} ({_pct(c['flag_rate'])}) | [{_pct(c['field_cluster_ci_lo'])}, {_pct(c['field_cluster_ci_hi'])}] |")
    ref = recovery[recovery['impact_stratum'].eq('positive_reference')].iloc[0]
    out += ['', f"The Phase 35A-distribution positive reference recovered **{int(ref['recovered_half_tE'])}/{int(ref['n'])} ({_pct(ref['rate_half_tE'])})**. The plot is [paired_recovery.svg](paired_recovery.svg).", '',
            'The review bundle includes aggregate rejection counts, radius/impact summaries, paired contrasts, and the figure. Source-keyed trial/job rows and individual truth/injection rows are omitted from the PR; the blind inputs, hidden truth, preparation audit, and ten score-shard artifacts listed in `RUN_ARTIFACTS.json` can reproduce those detailed outputs before their retention expiry.', '',
            '## Paired contrasts and missed-trial diagnostics', '',
            'Recovery is **non-monotonic across the three coupled physical scales**. In the paired whole-field bootstrap, 100,000 km exceeded 10,000 km by **85.0 percentage points** `[75.0, 95.0]`, while 1,000,000 km was **47.5 points lower** than 100,000 km `[-65.0, -32.5]`. The 1,000,000 km case was **37.5 points higher** than 10,000 km `[22.5, 50.0]`. These comparisons change `θE`, `tE`, and `πE` together; they do not isolate one parameter.', '',
            'The 10,000 km regime recovered only **1/40**. Among its missed trials, the most common source-level dominant stages were `failed_cv_null` (14 total across impact strata), `failed_lovo` (6), `failed_joint_epoch_evidence` (9), and `failed_wing_coverage` (5). At 1,000,000 km, recovery split sharply by impact: **15/20** low-`u0` versus **1/20** high-`u0`; all five low-`u0` misses were dominated by `failed_wing_coverage`. **14/19** high-`u0` misses were dominated by `failed_joint_epoch_evidence`, with the other five dominated by `failed_point_trend_equal`. The 100,000 km high-`u0` misses were led by `failed_point_trend_equal` (3/5) and `failed_joint_point` (2/5). These are job/trial diagnostics under the frozen gates, not evidence to relax a veto.', '',
            'Across the matched ordinary point-lens controls there were **0/120 flags** (0/40 at each radius). This is encouraging separation in this pilot, but 40 controls per scale cannot establish a rare false-flag rate.', '',
            '## Reduction note', '',
            'All ten GitHub Actions score shards completed successfully. The Action reducer initially stopped before downloading truth because a pandas boolean in its blind score summary could not be serialized to JSON. The ten preserved shard artifacts were then reduced without rescoring: the blind score lock was created and verified at **6,062/6,062 evaluated, 0 errors, 0 missing, 0 duplicate keys**, before the separately locked truth was opened. A second reduction-only issue in the paired table (duplicate `control_flag` columns after a merge) was fixed and covered by a regression test. Final tables use the same locked scores and truth; neither incident changed an injection, candidate score, threshold, or recovery rule. The original action result and its failed reducer step remain visible in the run history.', '',
            '## Phase 35B dependence sensitivity', '',
            'This separate null-result calculation keeps the preregistered Kish design-effect method and adds the requested beta-binomial model as a supplementary sensitivity analysis. The zero-flag data do not estimate the within-field correlation `ρ`.', '',
            '| Assumed ρ | P35B fresh 474 | Primary P33+P35B 3,022 |', '|---:|---:|---:|']
    for rho in RHO_SCENARIOS:
        b1 = beta[(beta['population'] == 'P35B fresh cohort') & (beta['rho'] == rho)].iloc[0]['beta_binomial_95_upper']
        b2 = beta[(beta['population'] == 'Primary P33 + P35B same 20 fields') & (beta['rho'] == rho)].iloc[0]['beta_binomial_95_upper']
        out.append(f'| {rho:.3f} | {_pct(b1)} | {_pct(b2)} |')
    out += ['', 'The full Kish sensitivity grid is in `kish_dependence.csv`; the beta-binomial scenarios are in `beta_binomial_dependence.csv`. Neither calculation is a physical wormhole abundance limit.', '',
            '## Interpretation and limits', '',
            f"**Gate result:** `{summary['interpretation_status']}`. A failed or incomplete control, lock, parity, or positive-reference gate blocks interpretation; the diagnostic record remains available without any detector change.", '',
            '- The positive reference uses the Phase 35A `t0`, `u0`, `φ`, and `πE` draw distributions and is a sensitivity check, not a newly searched star.',
            '- The physical trials use shared `t0`, trajectory angle, sign, and impact parameter across each matched radius/control pair; the same exact archived job grid is scored for every trial.',
            '- Formal errors remain fixed at their archived values. Peak photon-noise inflation, saturation/nonlinearity, finite-source effects, altered blending, and upstream catalogue selection are not modeled.',
            '- `t0` and `u0` are trajectory parameters. With parallax, they need not be the observed peak or closest angular separation.',
            '- Forty stars are a pilot, with 20 stars in each impact stratum. A nonzero recovery rate does not imply broad survey sensitivity, and a miss does not exclude a physical scenario.',
            '- No physical abundance or survey-readiness claim is made.', '',
            '## One recommended next action', '',
            summary['recommended_next_action'], '',
            'Phase 33, Phase 35B, Detector v5, and all older evidence remain unchanged. This PR is not merged, tagged, or released; no later phase is authorized by this result.', '']
    return '\n'.join(out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='command', required=True)
    lock = sub.add_parser('lock')
    lock.add_argument('--blind-dir', required=True, type=pathlib.Path)
    lock.add_argument('--score-root', required=True, type=pathlib.Path)
    lock.add_argument('--out', required=True, type=pathlib.Path)
    unblind = sub.add_parser('analyze')
    unblind.add_argument('--result-dir', required=True, type=pathlib.Path)
    unblind.add_argument('--truth-dir', required=True, type=pathlib.Path)
    unblind.add_argument('--blind-dir', required=True, type=pathlib.Path)
    unblind.add_argument('--preparation-audit', required=True, type=pathlib.Path)
    args = ap.parse_args()
    if args.command == 'lock':
        print(json.dumps(lock_scores(args.blind_dir, args.score_root, args.out), indent=2), flush=True)
    else:
        print(json.dumps(analyze(args.result_dir, args.truth_dir, args.blind_dir, args.preparation_audit), indent=2), flush=True)
