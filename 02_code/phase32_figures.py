"""Generate Phase 32 4-panel summary figure: ZTF DR + Gaia DR4 RUWE scaling & combined 95% IID UB."""

from __future__ import annotations

import json
import pathlib

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def make_figure(p32_dir: str | pathlib.Path, p31_dir: str | pathlib.Path, out_path: str | pathlib.Path) -> None:
    p32 = pathlib.Path(p32_dir)
    p31 = pathlib.Path(p31_dir)
    sb = json.loads((p32 / 'stage_b_summary.json').read_text())
    sc = json.loads((p32 / 'sim_gate' / 'summary.json').read_text())
    sd = json.loads((p32 / 'real_search' / 'summary.json').read_text())
    s31 = json.loads((p31 / 'real_search' / 'summary.json').read_text())
    bdiag = pd.read_csv(p32 / 'real_search' / 'binary_ruwe_diagnostic.csv')
    jw = pd.read_csv(p32 / 'joint_qualified_windows.csv')

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.2), dpi=160)
    fig.suptitle(
        f"Phase 32 — Public ZTF DR (zg/zr) + Gaia DR4 RUWE/NSS Search (N={sd['qualified_stars_p32']}/{sd['enrolled_stars']} New, "
        f"Combined N={sd['combined_unique_isolated_stars']} Isolated |b|=14°)",
        fontsize=12.5, fontweight='bold',
    )

    # Panel A: Per-field yield & t0 peak distribution
    ax = axes[0, 0]
    fields = list(sb['by_field'].keys())
    enrolled = [sb['by_field'][f]['enrolled'] for f in fields]
    qual = [sb['by_field'][f]['qualified_stars'] for f in fields]
    x = np.arange(len(fields))
    ax.bar(x - 0.18, enrolled, 0.34, label='Enrolled (f16≥0.80, n2=0)', color='#94a3b8')
    ax.bar(x + 0.18, qual, 0.34, label='Joint-rich (WINDOWS_99)', color='#2563eb')
    for i, (e, q) in enumerate(zip(enrolled, qual)):
        ax.text(i + 0.18, q + 1.0, f'{q}/{e}', ha='center', va='bottom', fontsize=8.5, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(fields)
    ax.set_ylim(0, max(enrolled) * 1.25)
    ax.set_ylabel('Unique Stars')
    ax.set_title(f"A. Stage B ZTF+Gaia Yield ({sb['unique_joint_rich_windows']} win, {sb['joint_rich_window_bands_total']} win-bands)")
    ax.legend(fontsize=8, loc='upper right')
    ax.grid(axis='y', alpha=0.25)

    # Panel B: Stage C Detector v5 validation across zg & zr
    ax = axes[0, 1]
    labels = ['Bright\nθ4,10', 'Bright\nθ4', 'Isolated\nf16≥0.8', 'Dim\nWing', 'Ideal\nEllis', 'Real Neg\nFP']
    def frac(s: str) -> float:
        a, b = s.split('/')
        return 100.0 * float(a) / max(float(b), 1.0)
    vals = [
        frac(sc['sim_ellis_bright_th4_th10']),
        frac(sc['sim_ellis_bright_th4']),
        frac(sc['sim_ellis_crowded_f16_ge_0p80']),
        frac(sc['sim_ellis_dim_wing']),
        frac(sc['ideal_sanity_ellis']),
        frac(sc['real_timing_neg_controls_fp']),
    ]
    colors = ['#0284c7', '#0284c7', '#0d9488', '#7c3aed', '#16a34a', '#dc2626']
    bars = ax.bar(labels, vals, color=colors, width=0.62)
    raw_lbls = [
        sc['sim_ellis_bright_th4_th10'],
        sc['sim_ellis_bright_th4'],
        sc['sim_ellis_crowded_f16_ge_0p80'],
        sc['sim_ellis_dim_wing'],
        sc['ideal_sanity_ellis'],
        sc['real_timing_neg_controls_fp'],
    ]
    for bar, rl in zip(bars, raw_lbls):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 2.0, rl, ha='center', va='bottom', fontsize=8.5, fontweight='bold')
    ax.axhline(50, color='#475569', ls='--', lw=0.9, label='50% Gate (θ4,10 / iso)')
    ax.axhline(30, color='#64748b', ls=':', lw=0.9, label='30% Gate (θ4)')
    ax.set_ylim(0, 128)
    ax.set_ylabel('Flag Rate (%)')
    ax.set_title(
        f"B. Stage C Detector v5 Gate ({sc['total_trials']} trials, {sc['errors']} err, "
        f"zg {sc['by_band']['zg']['bright_th4_th10']} / zr {sc['by_band']['zr']['bright_th4_th10']})"
    )
    ax.legend(fontsize=7.6, loc='upper center', ncol=2)
    ax.grid(axis='y', alpha=0.25)

    # Panel C: Catalog Gaia DR4 RUWE vs offline Phase 31 null_red_chi2_AL diagnostic
    ax = axes[1, 0]
    ruwe_vals = bdiag['gaia_ruwe'].to_numpy(float)
    rchi_vals = np.maximum(bdiag['null_red_chi2_AL'].to_numpy(float), 1e-2)
    ok = np.isfinite(ruwe_vals) & np.isfinite(rchi_vals)
    nss = bdiag['nss_multiplicity_flag'].to_numpy(bool)
    ax.scatter(ruwe_vals[ok & (~nss)], rchi_vals[ok & (~nss)], s=26, alpha=0.7, color='#3b82f6', label='Normal (NSS=False)')
    if (ok & nss).any():
        ax.scatter(ruwe_vals[ok & nss], rchi_vals[ok & nss], s=55, marker='D', color='#dc2626', edgecolor='k', lw=0.5, label='NSS Multiplicity')
    ax.axvline(1.4, color='#ef4444', ls='--', lw=1.0, label='RUWE = 1.4')
    ax.axhline(5.0, color='#f59e0b', ls='--', lw=1.0, label='null_red_χ²_AL = 5.0')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_ylim(0.03, 25.0)
    ax.set_xlabel('Gaia DR4 Catalog RUWE')
    ax.set_ylabel('Offline null_red_χ²_AL')
    rb = sd['ruwe_vs_binary_diag']
    ax.set_title(f"C. RUWE vs AL-Excess ({rb['both_ruwe_and_p31']} both, {rb['ruwe_only']} RUWE-only, {rb['p31_only']} P31-only)")
    ax.legend(fontsize=7.8, loc='lower right')
    ax.grid(True, which='both', alpha=0.2)

    # Panel D: Exact one-sided 95% IID UB scaling progression (P29 -> P30 -> P31 -> P32 -> Combined -> Target)
    ax = axes[1, 1]
    stages = ['P29\n(ASAS-SN\nN=3)', 'P30\n(ASAS-SN\nN=33)', 'P31\n(ASAS-SN\nN=115)', f"P32\n(ZTF DR\nN={sd['qualified_stars_p32']})", f"P31+P32\nCombined\nN={sd['combined_unique_isolated_stars']}", 'Survey\nTarget\nN=2,995']
    ubs = [
        63.2,
        8.68,
        float(s31['exact_onesided_95_iid_ub_total_pct']),
        float(sd['exact_onesided_95_iid_ub_p32_pct']) if sd['exact_onesided_95_iid_ub_p32_pct'] is not None else 0.0,
        float(sd['exact_onesided_95_iid_ub_combined_pct']) if sd['exact_onesided_95_iid_ub_combined_pct'] is not None else 0.0,
        0.10,
    ]
    c_bars = ['#94a3b8', '#64748b', '#0284c7', '#0d9488', '#1d4ed8', '#16a34a']
    bars = ax.bar(stages, ubs, color=c_bars, width=0.62)
    ax.set_yscale('log')
    ax.set_ylim(0.05, 130)
    for bar, val in zip(bars, ubs):
        ax.text(bar.get_x() + bar.get_width() / 2, val * 1.18, f'{val:.2f}%', ha='center', va='bottom', fontsize=8.2, fontweight='bold')
    ax.set_ylabel('Exact 1-sided 95% IID UB (%)')
    ax.set_title(
        f"D. 95% IID UB Progression (0 dets across {sd['combined_unique_isolated_stars']} stars; target 0.10%)"
        if sd['combined_candidate_stars'] == 0
        else f"D. 95% IID UB Progression ({sd['combined_candidate_stars']} candidates pending vetting)"
    )
    ax.grid(axis='y', which='both', alpha=0.25)

    # Subtitle note on t0 range
    if len(jw):
        t0_min, t0_max = int(jw['t0_tcb'].min()), int(jw['t0_tcb'].max())
        fig.text(
            0.5, 0.01,
            f"Note: ZTF DR + Gaia DR4 WINDOWS_99 overlap covers t0_tcb = [{t0_min}, {t0_max}] d | "
            f"Survey-ready: {sd['survey_ready']} | Detection claim: {sd['detection_claim']}",
            ha='center', fontsize=8.5, color='#334155',
        )

    fig.tight_layout(rect=(0, 0.03, 1, 0.94))
    out = pathlib.Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print(f'[FIG] Saved {out} ({out.stat().st_size} bytes)')


if __name__ == '__main__':
    make_figure(
        '03_validation/phase32/results',
        '03_validation/phase31/results',
        '03_validation/phase32/results/phase32_ztf_ruwe_results.png',
    )
