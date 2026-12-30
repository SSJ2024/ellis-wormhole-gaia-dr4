"""Generate Phase 31 4-panel summary figure: full-mission unlocking, Stage C V+g gate, binary/AL excess diagnostic, and UB scaling."""
import collections, csv, json, math, pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

P30_RES = pathlib.Path('03_validation/phase30/results')
P31_RES = pathlib.Path('03_validation/phase31/results')


def make_figure(out_path=None):
    out_path = pathlib.Path(out_path or (P31_RES / 'phase31_full_mission_results.png'))

    sb = json.loads((P31_RES / 'stage_b_summary.json').read_text())
    sim_sum = json.loads((P31_RES / 'sim_gate' / 'summary.json').read_text())
    sim_rows = sorted(list(csv.DictReader((P31_RES / 'sim_gate' / 'summary.csv').open())), key=lambda r: r['suite'])
    real_sum = json.loads((P31_RES / 'real_search' / 'summary.json').read_text())
    bdiag = list(csv.DictReader((P31_RES / 'real_search' / 'binary_diagnostic_flags.csv').open()))
    v4_rows = list(csv.DictReader((P31_RES / 'real_search' / 'v4_diagnostic_comparison.csv').open()))

    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.4))
    plt.rcParams.update({'font.size': 9.1})

    # Panel A: Full-mission 2015-2019 joint-rich peaks (tE=120) vs P30 WINDOWS_14
    ax = axes[0, 0]
    t0s = sorted(int(k) for k in sb['by_t0_nonzero'].keys())
    counts_120 = [sb['by_t0_nonzero'][str(t)]['tE120'] for t in t0s]
    counts_60 = [sb['by_t0_nonzero'][str(t)]['tE60'] for t in t0s]
    years = [2010.0 + t / 365.25 for t in t0s]
    ax.bar(years, counts_120, width=0.11, color='#1f77b4', alpha=0.88, label='tE = 120 d joint-rich')
    ax.bar(years, counts_60, bottom=counts_120, width=0.11, color='#ff7f0e', alpha=0.88, label='tE = 60 d joint-rich')
    ax.axvspan(2010.0 + 2680 / 365.25, 2010.0 + 2900 / 365.25, color='#2ca02c', alpha=0.16, label='P30 WINDOWS_14 core')
    ax.axvline(2010.0 + 3440 / 365.25, color='#2ca02c', ls='--', lw=1.4, label='P30 3440 g window')
    ax.set_xlabel('Window center t0 (approx. year, 50-day grid 2015–2019)')
    ax.set_ylabel('Joint-rich source-windows (N = 120 cohort)')
    ax.set_title(
        f'A. Zero-Download WINDOWS_99 Unlock: '
        f'{sb["p30_previously_unsealed_stars"]} → {sb["p31_total_unique_qualified_stars"]}/120 stars'
    )
    ax.legend(fontsize=7.6, loc='upper left', frameon=True)
    ax.grid(True, axis='y', alpha=0.25)

    # Panel B: Stage C hash-locked validation gate across V & g
    ax = axes[0, 1]
    def pf(s):
        a, b = s.split('/')
        return int(a), int(b)
    b410_f, b410_n = pf(sim_sum['sim_ellis_bright_th4_th10'])
    b4_f, b4_n = pf(sim_sum['sim_ellis_bright_th4'])
    ci_f, ci_n = pf(sim_sum['sim_ellis_crowded_f16_ge_0p80'])
    extra = [
        dict(suite='GATE: bright_th4_10', flags=str(b410_f), n=str(b410_n), rate=str(b410_f / max(b410_n, 1))),
        dict(suite='GATE: bright_th4', flags=str(b4_f), n=str(b4_n), rate=str(b4_f / max(b4_n, 1))),
        dict(suite='GATE: iso_f16>=0.80', flags=str(ci_f), n=str(ci_n), rate=str(ci_f / max(ci_n, 1))),
    ]
    plot_rows = extra + sim_rows
    labels = [r['suite'].replace('sim_', '').replace('sanity_', 'ctrl_').replace('alt_single_nonagis_glitch', 'nonagis_glitch_v5') for r in plot_rows]
    rates = [100.0 * float(r['rate']) for r in plot_rows]
    colors = ['#2ca02c' if s.startswith('GATE:') else ('#1f77b4' if 'ellis' in s else '#7f7f7f') for s in labels]
    y = np.arange(len(labels))
    ax.barh(y, rates, color=colors, alpha=0.88)
    for yi, rr, row in zip(y, rates, plot_rows):
        ax.text(rr + 1.5, yi, f"{row['flags']}/{row['n']}", va='center', fontsize=7.6)
    ax.axvline(50.0, color='#d62728', ls='--', lw=1.2, label='50% bench floor')
    ax.axvline(30.0, color='#ff7f0e', ls=':', lw=1.2, label='30% θ4 floor')
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 122)
    ax.set_xlabel('Detector v5 flag / recovery rate (%)')
    ax.set_title(f'B. Stage C V+g 2015–2019 Gate ({sim_sum["total_trials"]} trials, {sim_sum["errors"]} err)')
    ax.legend(fontsize=7.3, loc='lower right', frameon=True)
    ax.grid(True, axis='x', alpha=0.25)

    # Panel C: Real-search residual & binary/astrometric-excess diagnostic
    ax = axes[1, 0]
    x_al, y_pt, col_c, mk_c = [], [], [], []
    for r in bdiag:
        al = max(float(r['null_red_chi2_AL']), 1e-3)
        pt = float(r['dchi2_joint_point'])
        is_flag = str(r['flag_binary_excess_diag']).lower() == 'true'
        is_v = r['band'] == 'V'
        x_al.append(al)
        y_pt.append(pt)
        col_c.append('#d62728' if is_flag else ('#1f77b4' if is_v else '#2ca02c'))
        mk_c.append('o' if is_v else 's')
    for x, yv, cc, mm in zip(x_al, y_pt, col_c, mk_c):
        ax.scatter([x], [yv], c=cc, marker=mm, s=36, alpha=0.78, edgecolors='white', linewidths=0.35)
    ax.axvline(5.0, color='#d62728', ls='--', lw=1.3, label='null_red_χ²_AL = 5 veto diag')
    ax.axhline(25.0, color='#9467bd', ls=':', lw=1.4, label='FWER Δχ²_joint_pt = 25 threshold')
    ax.scatter([], [], c='#1f77b4', marker='o', s=36, label='V-band clean (diag)')
    ax.scatter([], [], c='#2ca02c', marker='s', s=36, label='g-band clean (diag)')
    ax.scatter([], [], c='#d62728', marker='o', s=36, label=f'Binary/excess diag ({real_sum["binary_excess_diagnostic"]["curves_flagged_any"]} curves)')
    ax.set_xscale('log')
    ax.set_yscale('symlog', linthresh=50.0)
    ax.set_xlabel('Gaia DR4 null_red_χ²_AL = null_χ²_AL / max(n_AL−5, 1)')
    ax.set_ylabel('Δχ²_joint_point (Ellis vs Point-Lens, symlog)')
    ax.set_title(f'C. Full-Band Residuals & Binary Diagnostic ({real_sum["full_band_curves_scored_total"]} curves, 0 det)')
    ax.legend(fontsize=7.3, loc='upper left', frameon=True)
    ax.grid(True, which='both', alpha=0.25)

    # Panel D: Exact one-sided 95% IID UB scaling P29 -> P30 -> P31 -> N=2,995
    ax = axes[1, 1]
    n_p31 = int(real_sum['total_unique_stars_scored'])
    n_new = int(real_sum['newly_unlocked_stars_scored'])
    ns = np.array([3, 10, 33, max(n_p31, 1), 300, 1000, 2995])
    ubs = 100.0 * (1.0 - 0.05 ** (1.0 / ns))
    ax.plot(ns, ubs, '-o', color='#1f77b4', lw=2.0, label='Exact 1-sided 95% IID UB (0 det)')
    ax.scatter([3], [100.0 * (1.0 - 0.05 ** (1.0 / 3.0))], color='#d62728', s=75, zorder=5, label='P29 bulge (N=3, 63.2%)')
    ax.scatter([33], [100.0 * (1.0 - 0.05 ** (1.0 / 33.0))], color='#ff7f0e', s=80, zorder=5, label='P30 WINDOWS_14 (N=33, 8.68%)')
    if real_sum.get('exact_onesided_95_iid_ub_total_pct') is not None:
        ax.scatter([n_p31], [real_sum['exact_onesided_95_iid_ub_total_pct']], color='#2ca02c', s=105, zorder=6,
                   label=f'P31 WINDOWS_99 (N={n_p31}, {real_sum["exact_onesided_95_iid_ub_total_pct"]:.2f}%)')
    ax.axhline(0.1, color='#9467bd', ls=':', lw=1.3, label='0.1% survey-ready target (N=2,995)')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Unsealed isolated real stars (N)')
    ax.set_ylabel('95% IID upper bound on rate (%)')
    ax.set_title('D. Sample Scaling & v4 → v5 Artifact Suppression')
    ax.grid(True, which='both', alpha=0.25)
    ax.legend(fontsize=7.5, loc='upper right', frameon=True)

    gl_v4 = sim_sum.get('alt_single_nonagis_glitch_median_dchi2_AL_v4_diag', float('nan'))
    gl_v5 = sim_sum.get('alt_single_nonagis_glitch_median_dchi2_AL_v5', float('nan'))
    n_sup = real_sum.get('v4_suppressed_null_chi2_gt10x', 0)
    ub_new = real_sum.get('exact_onesided_95_iid_ub_new_only_pct')
    note = (
        f"New P31 stars: {n_new}/87 (95% UB {ub_new:.2f}%)\n"
        f"Combined unique: {n_p31}/120 ({real_sum['sealed_stars_remaining']} sealed)\n"
        f"Sim glitch med Δχ²_AL: {gl_v4:.1f} → {gl_v5:.2f}\n"
        f"v4→v5 real null χ²_AL ≥10× cut: {n_sup}/{len(v4_rows)}"
    )
    ax.text(0.04, 0.12, note, transform=ax.transAxes, fontsize=7.5,
            bbox=dict(boxstyle='round,pad=0.35', facecolor='#f7f7f7', edgecolor='#999999'))

    fig.suptitle('Phase 31: Zero-Download Full-Mission (2015–2019) Bright Isolated |b|=14° Search & Binary Diagnostic', fontsize=12.0, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_path, dpi=180)
    print(f'[FIG] Saved {out_path}')


if __name__ == '__main__':
    make_figure()
