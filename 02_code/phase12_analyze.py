"""Summarize exploratory Phase 12 competitor trade-offs on Phase 11 conditional flags."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def summarize(scores_csv: Path, out_md: Path):
    d = pd.read_csv(scores_csv, dtype={'source_id': str, 'trial': str})
    p10 = d[d['p10_flag'].eq(True)].copy()
    is_e = p10['truth'].eq('ellis')
    e = p10[is_e]
    n = p10[~is_e]

    rules = [
        ('P10 baseline', pd.Series(True, index=p10.index)),
        ('LOVO leverage refit only', p10['lovo_pass'].eq(True)),
        ('Scan BIC >= 0 (k=2,3)', p10['scan_best_bic_minus_ellis'] >= 0.0),
        ('Scan Δχ² >= 0 (k=2,3)', p10['scan_best_minus_ellis'] >= 0.0),
        ('Smooth BIC >= 0', p10['smooth_bic_minus_ellis'] >= 0.0),
        ('Smooth Δχ² >= 0', p10['smooth_minus_ellis'] >= 0.0),
        ('LOVO + Scan BIC >= 0', p10['lovo_pass'].eq(True) & (p10['scan_best_bic_minus_ellis'] >= 0.0)),
        ('LOVO + Scan BIC >= 0 + Smooth BIC >= 0',
         p10['lovo_pass'].eq(True) & (p10['scan_best_bic_minus_ellis'] >= 0.0) & (p10['smooth_bic_minus_ellis'] >= 0.0)),
        ('LOVO + Scan Δχ² >= 0 + Smooth Δχ² >= 0',
         p10['lovo_pass'].eq(True) & (p10['scan_best_minus_ellis'] >= 0.0) & (p10['smooth_minus_ellis'] >= 0.0)),
        ('LOVO + Scan BIC >= -5 + Smooth BIC >= -5',
         p10['lovo_pass'].eq(True) & (p10['scan_best_bic_minus_ellis'] >= -5.0) & (p10['smooth_bic_minus_ellis'] >= -5.0)),
    ]

    lines = [
        '# Phase 12 Exploratory Competitor Evaluation (Development-Only on Phase 11 P10 Flags)',
        '',
        f'> **Warning:** Retrospective development analysis on Phase 11 conditional flags (`n_P9={len(d)}`, `n_P10={len(p10)}`, Ellis P10=`{len(e)}`, Non-Ellis P10=`{len(n)}`). NOT an independent validation rate.',
        '',
        '## Rule Comparison (Nested Within Phase 10)',
        '',
        '| Candidate rule | Ellis retained | Non-Ellis surviving | multivisit_confound | visit_artifact | scan_correlated |',
        '| --- | --- | --- | --- | --- | --- |',
    ]

    for label, mask in rules:
        sub = p10[mask]
        es = int(sub['truth'].eq('ellis').sum())
        ns = int(sub['truth'].ne('ellis').sum())
        mv = int(sub['truth'].eq('multivisit_confound').sum())
        va = int(sub['truth'].eq('visit_artifact').sum())
        sc = int(sub['truth'].eq('scan_correlated').sum())
        epct = f'{100*es/len(e):.1f}%' if len(e) else 'n/a'
        npct = f'{100*ns/len(n):.1f}%' if len(n) else 'n/a'
        lines.append(f'| {label} | {es}/{len(e)} ({epct}) | {ns}/{len(n)} ({npct}) | {mv} | {va} | {sc} |')

    lines += [
        '',
        '## Per-Case Non-Ellis P10 Survivors',
        '',
        '| cohort | source_id | trial | truth | lovo_pass | min_delta | worst_reasons | scan2_Δχ² | scan3_Δχ² | scan_best_ΔBIC | smooth_Δχ² | smooth_ΔBIC |',
        '| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |',
    ]
    for r in n.sort_values(['truth', 'cohort', 'source_id', 'trial']).itertuples():
        lines.append(
            f'| {r.cohort} | {r.source_id} | {r.trial} | {r.truth} | {bool(r.lovo_pass)} | '
            f'{r.lovo_min_delta:.2f} | {r.lovo_worst_reasons} | {r.scan2_minus_ellis:+.2f} | '
            f'{r.scan3_minus_ellis:+.2f} | {r.scan_best_bic_minus_ellis:+.2f} | '
            f'{r.smooth_minus_ellis:+.2f} | {r.smooth_bic_minus_ellis:+.2f} |'
        )

    lines += [
        '',
        '## Dropped True Ellis P10 Cases (If Any Under Combined Rule: LOVO + Scan BIC>=0 + Smooth BIC>=0)',
        '',
    ]
    dropped_e = e[~(e['lovo_pass'].eq(True) & (e['scan_best_bic_minus_ellis'] >= 0.0) & (e['smooth_bic_minus_ellis'] >= 0.0))]
    if dropped_e.empty:
        lines.append('_No true Ellis P10 cases dropped under LOVO + Scan BIC>=0 + Smooth BIC>=0._')
    else:
        lines += [
            '| cohort | source_id | trial | lovo_pass | min_delta | scan2_ΔBIC | scan3_ΔBIC | smooth_ΔBIC |',
            '| --- | --- | --- | --- | --- | --- | --- | --- |',
        ]
        for r in dropped_e.itertuples():
            lines.append(
                f'| {r.cohort} | {r.source_id} | {r.trial} | {bool(r.lovo_pass)} | '
                f'{r.lovo_min_delta:.2f} | {r.scan2_bic_minus_ellis:+.2f} | '
                f'{r.scan3_bic_minus_ellis:+.2f} | {r.smooth_bic_minus_ellis:+.2f} |'
            )

    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text('\n'.join(lines) + '\n')
    print(f'WROTE {out_md}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--scores', required=True)
    ap.add_argument('--out-md', required=True)
    args = ap.parse_args()
    summarize(Path(args.scores), Path(args.out_md))


if __name__ == '__main__':
    main()
