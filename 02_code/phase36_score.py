"""Score one immutable field shard with the unchanged Phase 35 Detector v5 worker."""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import phase35_score as P35S


def validate_shard_jobs(jobs: pd.DataFrame, fields: list[str]) -> pd.DataFrame:
    expected = jobs[jobs['field'].isin(fields)].copy()
    if expected.empty:
        raise ValueError(f'No locked score jobs for fields={fields}')
    trial_counts = expected.groupby('gaia_source_id')['opaque_trial_id'].nunique().to_dict()
    if expected['gaia_source_id'].nunique() != 2 * len(fields) or set(trial_counts.values()) != {7}:
        raise AssertionError('Each shard field must contain two stars with seven blinded trials each')
    return expected


def score_fields(blind_dir: pathlib.Path, out_dir: pathlib.Path, fields: list[str], workers: int = 4) -> dict:
    blind_dir = pathlib.Path(blind_dir)
    out_dir = pathlib.Path(out_dir)
    manifest, jobs, _ = P35S.assert_blind_directory(blind_dir)
    if not fields or len(fields) != len(set(fields)):
        raise ValueError('fields must be a nonempty list without duplicates')
    expected = validate_shard_jobs(jobs, fields)
    summary = P35S.run_shard(blind_dir, out_dir, fields=fields, workers=workers)
    records = [json.loads(path.read_text()) for path in sorted((out_dir / 'records').glob('*.json'))]
    scored = pd.DataFrame(records)
    if scored.empty:
        raise RuntimeError('Frozen scorer returned no per-job records')
    if scored['job_key'].duplicated().any():
        raise RuntimeError('Frozen scorer produced duplicate job keys')
    expected_keys = set(expected['job_key'].astype(str))
    got_keys = set(scored['job_key'].astype(str))
    if got_keys != expected_keys or len(scored) != len(expected):
        raise RuntimeError(f'Field shard {fields} output keys do not exactly match locked inputs')
    scored.sort_values('job_key').to_csv(out_dir / 'scores.csv', index=False, lineterminator='\n')
    summary['fields'] = fields
    summary['expected_jobs'] = len(expected)
    summary['output_job_keys_exact'] = True
    summary['evaluated_jobs'] = int(scored['status'].eq('evaluated').sum())
    summary['error_jobs'] = int(scored['status'].ne('evaluated').sum())
    summary['detector_code_sha256'] = manifest['detector_code_sha256']
    summary['detector_config_sha256'] = manifest['detector_config_sha256']
    (out_dir / 'phase36_shard_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--blind-dir', required=True, type=pathlib.Path)
    ap.add_argument('--out', required=True, type=pathlib.Path)
    ap.add_argument('--fields', required=True, help='Comma-separated field names')
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    fields = [field.strip() for field in args.fields.split(',') if field.strip()]
    print(json.dumps(score_fields(args.blind_dir, args.out, fields, args.workers), indent=2), flush=True)
