"""Phase 35 Part B final aggregator: reporting populations, field counts, coverage, and shared-field dependence bounds."""

from __future__ import annotations

import argparse
import collections
import csv
import json
import math
import pathlib
import sys
import zipfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase28_stage_b as B28
import phase32_common as C32
import phase35_part_b_stage_a as A35B

BENCH_T0_LO = 3050
BENCH_T0_HI = 3500
BENCH_TE = 120
RHO_GRID = (0.0, 0.01, 0.05, 0.10, 0.25, 0.50, 1.0)


def shared_field_sensitivity(field_counts: dict[str, int]) -> list[dict]:
    """Compute design-effect UB_95 = 1 - 0.05^(1/N_eff(rho)) for intraclass correlation rho."""
    ms = [int(v) for v in field_counts.values() if int(v) > 0]
    n_tot = sum(ms)
    k_fields = len(ms)
    if n_tot <= 0 or k_fields <= 0:
        return []
    m_w = sum(m * m for m in ms) / n_tot
    rows = []
    for rho in RHO_GRID:
        deff = 1.0 + (m_w - 1.0) * rho
        n_eff = n_tot / deff
        ub95 = 1.0 - (0.05 ** (1.0 / n_eff))
        rows.append({
            'rho': rho,
            'n_stars': n_tot,
            'n_fields': k_fields,
            'weighted_mean_cluster_size': round(m_w, 3),
            'design_effect': round(deff, 4),
            'n_eff': round(n_eff, 3),
            'one_sided_95_ub': ub95,
        })
    return rows


def load_p33_complete_by_field(repo_root: pathlib.Path = pathlib.Path('.')) -> dict[str, int]:
    """Load exact per-field complete star counts for the 2,548 Phase 33 stars (commissioning + 29 batches)."""
    counts: collections.Counter[str] = collections.Counter()
    prog = json.loads((repo_root / '03_validation/phase33/expansion/PROGRESS_SUMMARY.json').read_text())
    comm_ptr = json.loads((repo_root / '03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json').read_text())
    with zipfile.ZipFile(repo_root / comm_ptr['archive_path']) as zf:
        csum = json.loads(zf.read('real_search/summary.json').decode())
        ccoh = {r['gaia_source_id']: r['field'] for r in csv.DictReader(ln.decode() for ln in zf.open('cohort_lock.csv'))}
        for sid in csum['complete_source_ids']:
            counts[ccoh[sid]] += 1
    for b in prog['by_batch']:
        bp = b['batch']
        if bp.startswith('/tmp/'):
            continue
        p = repo_root / bp
        bsum = json.loads((p / 'real_search/summary.json').read_text())
        with (p / 'cohort_lock.csv').open() as fh:
            bcoh = {r['gaia_source_id']: r['field'] for r in csv.DictReader(fh)}
        for sid in bsum['complete_source_ids']:
            counts[bcoh[sid]] += 1
    assert sum(counts.values()) == 2548, f'Expected 2548 P33 complete stars, got {sum(counts.values())}'
    return dict(sorted(counts.items()))


def load_p32_complete_by_field() -> dict[str, int]:
    # From Phase 32 REPORT.md (97 complete stars across 4 cones, incl. 20 negative-b)
    return {'G040p14': 37, 'G060p14': 40, 'G040m14': 12, 'G060m14': 8}


def aggregate(
    stage_a_dir: str | pathlib.Path,
    batch_roots: list[str | pathlib.Path],
    out_dir: str | pathlib.Path,
    repo_root: pathlib.Path = pathlib.Path('.'),
) -> dict:
    stage_a_dir = pathlib.Path(stage_a_dir)
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    excl, excl_meta = A35B.build_exclusions(repo_root)
    B28.verify_sha_lock(stage_a_dir, 'STAGE_A_LOCK.sha256')
    sa_summary = json.loads((stage_a_dir / 'stage_a_summary.json').read_text())

    seen: set[str] = set()
    enrolled_by_field: collections.Counter[str] = collections.Counter()
    complete_by_field: collections.Counter[str] = collections.Counter()
    sealed_by_field: collections.Counter[str] = collections.Counter()
    incomplete_by_field: collections.Counter[str] = collections.Counter()
    bench_cov_by_field: collections.Counter[str] = collections.Counter()
    complete_ids: set[str] = set()
    sealed_ids: set[str] = set()
    incomplete_ids: set[str] = set()
    candidate_ids: set[str] = set()
    candidate_rows: list[dict] = []
    batch_rows: list[dict] = []
    stop_triggered = False
    n_jobs_total = n_jobs_eval = n_jobs_err = n_outstanding = n_flags_total = 0
    n_ruwe = n_ruwe_unk = n_nss = n_bin = 0
    n_bench_120_any = 0

    for raw in sorted(batch_roots):
        d = pathlib.Path(raw)
        if not (d / 'STAGE_A_LOCK.sha256').is_file():
            continue
        B28.verify_sha_lock(d, 'STAGE_A_LOCK.sha256')
        coh_rows = list(csv.DictReader((d / 'cohort_lock.csv').open()))
        fmap = {r['gaia_source_id']: r['field'] for r in coh_rows}
        ids = set(fmap)
        assert not (ids & seen) and not (ids & excl), f'Duplicate or historical ID in {d}'
        seen |= ids
        for sid, f in fmap.items():
            enrolled_by_field[f] += 1

        sp = d / 'real_search' / 'summary.json'
        if not sp.is_file():
            batch_rows.append({'batch': str(d), 'enrolled': len(ids), 'status': 'NOT_SCORED'})
            continue
        s = json.loads(sp.read_text())
        if s.get('candidate_stop_triggered'):
            stop_triggered = True
        cs = set(s['complete_source_ids'])
        ss = set(s['candidate_source_ids'])
        assert cs <= ids and ss <= ids
        sc_df = pd.read_csv(d / 'real_search' / 'scores.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})
        flag_df = sc_df[sc_df['candidate'].fillna(False).astype(bool)]
        assert set(flag_df['gaia_source_id']) == ss
        if len(flag_df):
            candidate_rows.extend(flag_df.to_dict('records'))

        wb_path = d / 'joint_qualified_window_bands.csv'
        qual_ids: set[str] = set()
        if wb_path.is_file():
            wb_df = pd.read_csv(wb_path, dtype={'gaia_source_id': str})
            qual_ids = set(wb_df['gaia_source_id'])
            bsub = wb_df[
                wb_df['tE_days'].astype(float).eq(BENCH_TE)
                & wb_df['t0_tcb'].astype(float).between(BENCH_T0_LO, BENCH_T0_HI)
            ]
            for sid in set(bsub['gaia_source_id']) & cs:
                bench_cov_by_field[fmap[sid]] += 1
                n_bench_120_any += 1

        b_sealed = ids - qual_ids
        b_incomp = qual_ids - cs
        for sid in cs:
            complete_by_field[fmap[sid]] += 1
        for sid in b_sealed:
            sealed_by_field[fmap[sid]] += 1
        for sid in b_incomp:
            incomplete_by_field[fmap[sid]] += 1

        complete_ids |= cs
        sealed_ids |= b_sealed
        incomplete_ids |= b_incomp
        candidate_ids |= ss
        n_jobs_total += int(s['full']['jobs'] + s['windows']['jobs'])
        n_jobs_eval += int(s['full']['evaluated'] + s['windows']['evaluated'])
        n_jobs_err += int(s['full']['errors'] + s['windows']['errors'])
        n_flags_total += int(s['full']['flags'] + s['windows']['flags'])
        n_outstanding += int(s.get('outstanding_jobs', 0))
        n_ruwe += int(s.get('diag_n_ruwe', 0))
        n_ruwe_unk += int(s.get('diag_ruwe_unknown', 0))
        n_nss += int(s.get('diag_nss', 0))
        n_bin += int(s.get('diag_binary', 0))
        batch_rows.append({
            'batch': d.name,
            'enrolled': len(ids),
            'qualified': len(qual_ids),
            'complete': len(cs),
            'sealed': len(b_sealed),
            'incomplete': len(b_incomp),
            'flags': len(ss),
            'outstanding_jobs': int(s.get('outstanding_jobs', 0)),
            'candidate_stop_triggered': bool(s.get('candidate_stop_triggered', False)),
            'status': 'CANDIDATE_STOP' if s.get('candidate_stop_triggered') else 'REAL_EVALUATED',
        })

    # Reconcile three reporting populations
    p33_by_field = load_p33_complete_by_field(repo_root)
    p32_by_field = load_p32_complete_by_field()
    primary_by_field = {f: p33_by_field.get(f, 0) + complete_by_field.get(f, 0) for f in sorted(A35B.FIELDS)}
    secondary_by_field = {**primary_by_field}
    for f, v in p32_by_field.items():
        secondary_by_field[f] = secondary_by_field.get(f, 0) + v

    n_p35 = len(complete_ids)
    n_primary = sum(primary_by_field.values())
    n_secondary = sum(secondary_by_field.values())
    n_desc = n_secondary + 115  # Phase 30/31 bright isolated ASAS-SN V3 + Gaia DR4
    is_null = (len(candidate_ids) == 0 and n_flags_total == 0)

    def pop_entry(name: str, n: int, f_counts: dict[str, int] | None):
        sens = shared_field_sensitivity(f_counts) if (is_null and f_counts) else []
        cone_ub = C32.exact_one_sided_95_ub(sum(1 for v in f_counts.values() if v > 0)) if (is_null and f_counts) else None
        return {
            'population': name,
            'complete_stars': n,
            'flags': n_flags_total,
            'reached_2995': bool(n >= 2995),
            'one_sided_95_iid_ub_selected_star': C32.exact_one_sided_95_ub(n) if (is_null and n > 0) else None,
            'cone_level_95_ub': cone_ub,
            'shared_field_sensitivity': sens,
        }

    # Per-field table (20 northern cones)
    ft_rows = []
    for f in sorted(A35B.FIELDS):
        ft_rows.append({
            'field': f,
            'p35_enrolled': enrolled_by_field.get(f, 0),
            'p35_complete': complete_by_field.get(f, 0),
            'p35_sealed': sealed_by_field.get(f, 0),
            'p35_incomplete': incomplete_by_field.get(f, 0),
            'p35_bench_120_3050_3500': bench_cov_by_field.get(f, 0),
            'p33_complete': p33_by_field.get(f, 0),
            'primary_p33_plus_p35': primary_by_field.get(f, 0),
        })
    ft_df = pd.DataFrame(ft_rows)
    ft_df.to_csv(out_dir / 'by_field_summary.csv', index=False)
    pd.DataFrame(batch_rows).to_csv(out_dir / 'by_batch_summary.csv', index=False)
    if candidate_rows:
        pd.DataFrame(candidate_rows).to_csv(out_dir / 'candidate_jobs.csv', index=False)
    else:
        pd.DataFrame(columns=['field', 'gaia_source_id', 'ztf_oid', 'band', 'mode', 't0_tcb', 'tE_days', 'dchi2_joint_point']).to_csv(out_dir / 'candidate_jobs.csv', index=False)

    # Save shared-field sensitivity CSV for Primary population (and P35 alone)
    sens_rows = []
    for label, fc in (('p35_part_b_alone', dict(complete_by_field)), ('primary_p33_plus_p35', primary_by_field), ('secondary_all_gaia_ztf', secondary_by_field)):
        for r in shared_field_sensitivity(fc) if is_null else []:
            sens_rows.append({'population': label, **r})
    pd.DataFrame(sens_rows).to_csv(out_dir / 'shared_field_sensitivity.csv', index=False)

    # Plot summary
    _plot_summary(ft_df, primary_by_field, is_null, out_dir / 'part_b_summary.png', out_dir / 'part_b_summary.svg')

    summary = {
        'experiment': 'Phase 35 Part B — prospective northern Gaia DR4 + ZTF DR completion search (frozen Detector v5)',
        'exclusions': excl_meta,
        'stage_a_enrolled_total': int(sa_summary.get('enrolled_total', 0)),
        'stage_a_shortfalls': sa_summary.get('field_shortfalls', {}),
        'batches_seen': len(batch_rows),
        'enrolled_processed': len(seen),
        'complete_new': n_p35,
        'sealed_new': len(sealed_ids),
        'incomplete_new': len(incomplete_ids),
        'benchmark_120d_3050_3500_complete_stars': n_bench_120_any,
        'candidate_stop_triggered': stop_triggered,
        'candidate_stars': len(candidate_ids),
        'candidate_source_ids': sorted(candidate_ids),
        'jobs_evaluated_plus_errored': n_jobs_total,
        'jobs_evaluated': n_jobs_eval,
        'jobs_errors': n_jobs_err,
        'jobs_outstanding': n_outstanding,
        'flags_total': n_flags_total,
        'diagnostics_non_gating': {
            'ruwe_gt_1p4': n_ruwe,
            'ruwe_unknown': n_ruwe_unk,
            'nss_multiplicity': n_nss,
            'phase31_binary_excess': n_bin,
        },
        'populations': {
            'p35_part_b_alone': pop_entry('Phase 35 Part B alone (20 cones)', n_p35, dict(complete_by_field)),
            'primary_same_20_cones': pop_entry('Primary: Phase 33 + Phase 35 Part B (same 20 cones)', n_primary, primary_by_field),
            'secondary_all_gaia_ztf': pop_entry('Secondary: Phase 32 + Phase 33 + Phase 35 Part B (all Gaia+ZTF)', n_secondary, secondary_by_field),
            'descriptive_all_surveys': pop_entry('Descriptive: P30/31 ASAS-SN + P32 + P33 + P35 Part B', n_desc, None),
        },
        'detection_claim': False,
        'survey_ready': False,
        'scientific_status': (
            'UNEXPLAINED_CANDIDATE_HALTED_FOR_INDEPENDENT_VETTING' if not is_null
            else ('EXPLICIT_NULL_MILESTONE_2995_REACHED' if n_primary >= 2995 else 'EXPLICIT_NULL_BELOW_2995')
        ),
        'caveat': (
            'For zero flags, 1 - 0.05^(1/N) is strictly the one-sided 95% bound on the selected-star flag probability '
            'under independent, equal-probability trials. An all-zero bootstrap cannot estimate shared-field dependence; '
            'see shared_field_sensitivity.csv for design-effect bounds across rho. Neither result establishes a physical '
            'wormhole abundance limit or survey readiness. A fully scored star does not imply uniform sensitivity at all peak times.'
        ),
    }
    (out_dir / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: v for k, v in summary.items() if k != 'populations'}, indent=2), flush=True)
    return summary


def _plot_summary(ft_df: pd.DataFrame, primary_by_field: dict[str, int], is_null: bool, png_path: pathlib.Path, svg_path: pathlib.Path) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.4), gridspec_kw={'width_ratios': [1.45, 1.0]})
    fig.patch.set_facecolor('white')
    xs = np.arange(len(ft_df))
    ax1.bar(xs, ft_df['p35_complete'], label='Complete (scored)', color='#2d8a6e')
    ax1.bar(xs, ft_df['p35_sealed'], bottom=ft_df['p35_complete'], label='Cadence-sealed', color='#94a3b8')
    ax1.bar(xs, ft_df['p35_incomplete'], bottom=ft_df['p35_complete'] + ft_df['p35_sealed'], label='Incomplete', color='#d97706')
    ax1.axhline(27, color='#dc2626', ls='--', lw=1.2, label='Cap (27/field)')
    ax1.set_xticks(xs)
    ax1.set_xticklabels(ft_df['field'], rotation=55, ha='right', fontsize=7.6)
    ax1.set_ylabel('New stars (Phase 35 Part B)')
    ax1.set_title('Phase 35 Part B outcome per northern cone')
    ax1.legend(loc='upper right', fontsize=7.8)
    ax1.grid(axis='y', color='#e2e8f0', lw=0.7)

    if is_null and sum(primary_by_field.values()) > 0:
        sens = shared_field_sensitivity(primary_by_field)
        rhos = [r['rho'] for r in sens]
        ubs = [r['one_sided_95_ub'] * 100.0 for r in sens]
        ax2.plot(rhos, ubs, 'o-', color='#1b6ca8', lw=2.0, ms=6)
        ax2.set_xscale('symlog', linthresh=0.01)
        ax2.set_xlabel('Assumed within-field correlation ρ')
        ax2.set_ylabel('One-sided 95% UB on flag prob. (%)')
        ax2.set_title(f'Primary (P33+P35, N={sum(primary_by_field.values())}) dependence sensitivity')
        ax2.grid(True, color='#e2e8f0', lw=0.7)
        ax2.text(0.04, 0.90, f'IID (ρ=0): {ubs[0]:.3f}%\nCone-only (ρ=1): {ubs[-1]:.2f}%',
                 transform=ax2.transAxes, va='top', fontsize=8.2,
                 bbox=dict(boxstyle='round,pad=0.35', facecolor='#f8fafc', edgecolor='#cbd5e1'))
    else:
        ax2.text(0.5, 0.5, 'CANDIDATE STOP TRIGGERED\nNo zero-flag bound plotted.\nSee candidate_jobs.csv.',
                 transform=ax2.transAxes, ha='center', va='center', fontsize=10, color='#b83b3b', fontweight='bold')
        ax2.set_axis_off()

    fig.suptitle('Phase 35 Part B — Prospective Northern Completion Search (Frozen Detector v5)', fontsize=10.5, fontweight='bold', y=0.98)
    fig.text(0.5, 0.01, 'Selected-star flag probability bound only (NOT physical wormhole abundance or survey readiness).', ha='center', fontsize=7.6, color='#475569')
    plt.tight_layout(rect=[0, 0.04, 1, 0.93])
    fig.savefig(png_path, dpi=150)
    fig.savefig(svg_path)
    plt.close(fig)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage-a-dir', required=True, type=pathlib.Path)
    ap.add_argument('--batches-root', required=True, type=pathlib.Path)
    ap.add_argument('--out', required=True, type=pathlib.Path)
    args = ap.parse_args()
    roots = sorted(p for p in args.batches_root.iterdir() if p.is_dir() and (p / 'STAGE_A_LOCK.sha256').is_file())
    aggregate(args.stage_a_dir, roots, args.out)
