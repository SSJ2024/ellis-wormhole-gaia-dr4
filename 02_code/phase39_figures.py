"""Generate Phase 39 publication-grade SVG figures and RESULTS_SHA256SUMS.txt."""

from __future__ import annotations

import hashlib
import json
import os
import pathlib
import sys

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('MPLBACKEND', 'Agg')

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

import phase38_exposure as E38
import phase39_bulge_feasibility as O4

OUT_DIR = ROOT / '03_validation/phase39/results'

plt.rcParams.update({
    'font.family': 'DejaVu Sans',
    'font.size': 9.5,
    'axes.titlesize': 10.5,
    'axes.labelsize': 9.5,
    'axes.grid': True,
    'grid.alpha': 0.28,
    'svg.fonttype': 'none',
})


def plot_u0_gap_and_kinematics(out_dir: pathlib.Path) -> pathlib.Path:
    o2 = json.loads((out_dir / 'objective2_summary.json').read_text())
    o4 = json.loads((out_dir / 'objective4_summary.json').read_text())
    p_gc = O4.GapClosedZTFParams(**o4['ztf_gapclosed_params'])

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))

    # Left: Full u0 in [0.10, 1.85] recovery curves (Phase 36 + Phase 39 Arm 2A closing the gap)
    ax = axes[0]
    ax.axvspan(0.35, 1.15, color='#fef3c7', alpha=0.55, label='Previously untested $u_0$ gap (0.35-1.15)')
    u_grid = np.linspace(0.05, 1.95, 200)
    for label, th, te, color, arm_low, arm_mid1, arm_mid2, arm_hi in [
        ('$a=10^5$ km ($\\theta_E=3.31$ mas, $t_E=115$ d)', 3.307842, 114.5477, '#1d4ed8',
         ('a100000_low', 0.225, 1.00, 1.00, 1.00),
         ('a100k_u0_035_075', 0.55), ('a100k_u0_075_115', 0.95),
         ('a100000_high', 1.50, 0.75, 0.55, 0.90)),
        ('$a=10^6$ km ($\\theta_E=15.35$ mas, $t_E=532$ d)', 15.353642, 531.6834, '#dc2626',
         ('a1000000_low', 0.225, 0.75, 0.55, 0.90),
         ('a1M_u0_035_075', 0.55), ('a1M_u0_075_115', 0.95),
         ('a1000000_high', 1.50, 0.05, 0.00, 0.15)),
    ]:
        y38 = E38._eval_ztf_efficiency(th, te, u_grid, E38.ZTF_EFF_PARAMS)
        y39 = O4.eval_gapclosed_ztf(th, te, u_grid, p_gc)
        ax.plot(u_grid, 100 * y38, color=color, linestyle=':', linewidth=1.4, alpha=0.75)
        ax.plot(u_grid, 100 * y39, color=color, linewidth=2.2, label=f'{label} (P39 fit)')

        # P36 outer anchors (circles)
        for _, ux, obs, lo, hi in (arm_low, arm_hi):
            ax.errorbar([ux], [100 * obs], yerr=[[100 * (obs - lo)], [100 * (hi - obs)]],
                        fmt='o', color=color, capsize=3, markersize=6, markerfacecolor='white', markeredgewidth=1.6)
        # P39 new gap anchors (filled squares)
        for aname, ux in (arm_mid1, arm_mid2):
            info = o2['arms'][aname]
            obs = info['ellis_rate']
            lo, hi = info['ellis_ci95']
            ax.errorbar([ux], [100 * obs], yerr=[[100 * (obs - lo)], [100 * (hi - obs)]],
                        fmt='s', color=color, capsize=3, markersize=6.5)

    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(-3, 108)
    ax.set_xlabel('Impact parameter $|u_0|$')
    ax.set_ylabel('Frozen Detector v5 recovery (%)')
    ax.set_title('Closing the $u_0 \\in (0.35, 1.15)$ gap (P36 circles, P39 squares)')
    ax.legend(loc='lower left', fontsize=7.8, framealpha=0.92)

    # Right: Arm 2B realistic Galactic population draws (observed vs P38 vs P39 gap-closed)
    ax = axes[1]
    arms = ['pop_halo_a1M', 'pop_halo_a100k', 'pop_disk_a100k']
    labels = ['Halo $a=10^6$ km\n($v_\\perp\\sim 371$ km/s)', 'Halo $a=10^5$ km\n($v_\\perp\\sim 254$ km/s)',
              'Disk $a=10^5$ km\n($v_\\perp\\sim 63$ km/s)']
    x = np.arange(len(arms))
    w = 0.26
    obs_r = [100 * o2['arms'][a]['ellis_rate'] for a in arms]
    err_lo = [100 * (o2['arms'][a]['ellis_rate'] - o2['arms'][a]['ellis_ci95'][0]) for a in arms]
    err_hi = [100 * (o2['arms'][a]['ellis_ci95'][1] - o2['arms'][a]['ellis_rate']) for a in arms]
    p38_r = [100 * o4['part4a_gapclosed_3234']['arm2b_out_of_sample_validation'][a]['p38_pred_rate'] for a in arms]
    p39_r = [100 * o4['part4a_gapclosed_3234']['arm2b_out_of_sample_validation'][a]['p39_gapclosed_pred_rate'] for a in arms]

    ax.bar(x - w, obs_r, w, color='#1d4ed8', label='Observed Detector v5 (16 trials/arm; 0/112 pt FP)')
    ax.errorbar(x - w, obs_r, yerr=[err_lo, err_hi], fmt='none', ecolor='#0f172a', capsize=3, linewidth=1.2)
    ax.bar(x, p38_r, w, color='#94a3b8', label='Phase 38 pre-gap model')
    ax.bar(x + w, p39_r, w, color='#059669', label='Phase 39 gap-closed model')
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 112)
    ax.set_ylabel('Recovery across $u_0 \\in [0.10, 1.85]$ (%)')
    ax.set_title('Out-of-sample realistic kinematics (real Gaia DR4 $D_S$)')
    ax.legend(loc='upper right', fontsize=7.8, framealpha=0.92)

    fig.tight_layout()
    dest = out_dir / 'u0_gap_and_kinematics.svg'
    fig.savefig(dest, format='svg')
    plt.close(fig)
    return dest


def plot_bulge_archival_audit(out_dir: pathlib.Path) -> pathlib.Path:
    funnel = pd.read_csv(out_dir / 'objective3a_bulge_survival_funnel.csv')
    o3 = json.loads((out_dir / 'objective3_summary.json').read_text())

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))

    # Left: Bulge G-mag histogram & BWSB survival + AL astrometric error
    ax = axes[0]
    x = np.arange(len(funnel))
    ax.bar(x, funnel['n_enrolled_ews'], color='#cbd5e1', edgecolor='#475569', label='Enrolled OGLE EWS bulge (N=1,679)')
    ax.bar(x, funnel['n_pass_bwsb_g18'], color='#2563eb', label='Usable BWSB $G \\leq 18.0$ (N=592, 35.3%)')
    ax.set_xticks(x)
    ax.set_xticklabels(funnel['g_bin'], rotation=20)
    ax.set_xlabel('Gaia $G$ magnitude bin')
    ax.set_ylabel('Number of bulge stars')
    ax.set_title('Archival Galactic bulge survival & Gaia AL noise vs $G$')

    ax2 = ax.twinx()
    ax2.grid(False)
    ax2.plot(x, funnel['med_al_err_mas'], color='#dc2626', marker='o', linewidth=2.0, label='Median Gaia AL error (mas)')
    ax2.set_ylabel('Median Gaia AL error (mas)', color='#dc2626')
    ax2.tick_params(axis='y', labelcolor='#dc2626')
    ax2.set_ylim(0.0, 0.80)

    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc='upper left', fontsize=7.6, framealpha=0.92)

    # Right: Empirical bulge recovery by G stratum (P39 frozen v5 halo a=10^6 km vs P22 fresh_benchmark)
    ax = axes[1]
    strata = ['bright_le16p5', 'mid_16p5_17p5', 'faint_17p5_18p0']
    g_lbls = ['Bright\n$G \\leq 16.5$', 'Mid\n$16.5 < G \\leq 17.5$', 'Faint\n$17.5 < G \\leq 18.0$']
    xb = np.arange(len(strata))
    w = 0.25

    v5_1m = [100 * o3['part3c_bulge_v5_transfer']['by_g_stratum'][s]['a1M_rate'] for s in strata]
    v5_100k = [100 * o3['part3c_bulge_v5_transfer']['by_g_stratum'][s]['a100k_rate'] for s in strata]
    p22_10 = [100 * o3['part3b_phase22_reaudit']['fresh_benchmark_by_thetaE_and_G']['thetaE_10mas']['by_g_bin'][k]['rate']
              for k in ('<=16.5', '16.5-17.5', '17.5-18.0')]
    p22_4 = [100 * o3['part3b_phase22_reaudit']['fresh_benchmark_by_thetaE_and_G']['thetaE_4mas']['by_g_bin'][k]['rate']
             for k in ('<=16.5', '16.5-17.5', '17.5-18.0')]

    ax.bar(xb - 1.5 * w, p22_10, w, color='#93c5fd', label='P22 v4 benchmark ($\\theta_E=10$ mas)')
    ax.bar(xb - 0.5 * w, v5_1m, w, color='#1d4ed8', label='P39 v5 bulge halo $a=10^6$ km (0/72 pt FP)')
    ax.bar(xb + 0.5 * w, p22_4, w, color='#fdba74', label='P22 v4 benchmark ($\\theta_E=4$ mas)')
    ax.bar(xb + 1.5 * w, v5_100k, w, color='#dc2626', label='P39 v5 bulge halo $a=10^5$ km (0/36)')
    ax.axhline(97.5, color='#059669', linestyle='--', linewidth=1.3, label='Northern $|b|=14^\\circ$ ZTF ref (97.5%)')
    ax.set_xticks(xb)
    ax.set_xticklabels(g_lbls)
    ax.set_ylim(0, 108)
    ax.set_ylabel('Empirical recovery rate (%)')
    ax.set_title('Galactic bulge efficiency drops sharply for $G > 16.5$ & $a=10^5$ km')
    ax.legend(loc='upper right', fontsize=7.4, framealpha=0.92)

    fig.tight_layout()
    dest = out_dir / 'bulge_archival_audit.svg'
    fig.savefig(dest, format='svg')
    plt.close(fig)
    return dest


def plot_genuine_bulge_feasibility(out_dir: pathlib.Path) -> pathlib.Path:
    feas = pd.read_csv(out_dir / 'objective4_genuine_bulge_feasibility.csv')

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))
    order = [
        'bulge_idealized_p38_upper_bound',
        'bulge_bright_g165_full_5p0yr',
        'bulge_bwsb_g18_full_5p0yr',
        'bulge_bright_g165_ews_2p1yr',
        'northern_full_5p5yr_gapclosed',
        'bulge_bwsb_g18_ews_2p2yr',
        'northern_ztf_current_gapclosed',
    ]
    short_labels = {
        'bulge_idealized_p38_upper_bound': 'P38 idealized bulge*\n(untested transfer, 5.5 yr)',
        'bulge_bright_g165_full_5p0yr': 'Bright bulge $G\\leq 16.5$\n(full 5.0 yr archival)',
        'bulge_bwsb_g18_full_5p0yr': 'General bulge $G\\leq 18$\n(full 5.0 yr archival)',
        'bulge_bright_g165_ews_2p1yr': 'Bright bulge $G\\leq 16.5$\n(archived EWS 2.1 yr)',
        'northern_full_5p5yr_gapclosed': 'Northern $|b|=14^\\circ$\n(full 5.5 yr, gap-closed)',
        'bulge_bwsb_g18_ews_2p2yr': 'General bulge $G\\leq 18$\n(archived EWS 2.2 yr)',
        'northern_ztf_current_gapclosed': 'Current Northern ZTF\n(1.23 yr, gap-closed)',
    }

    for ax, (a_km, title) in zip(axes, [
        (1.0e6, 'Halo $a = 10^6$ km ($n_{0,95} = 0.1\\ \\mathrm{pc}^{-3}$)'),
        (1.0e5, 'Halo $a = 10^5$ km ($n_{0,95} = 0.1\\ \\mathrm{pc}^{-3}$)'),
    ]):
        sub = feas[(feas['population_model'] == 'halo_isothermal') & (np.isclose(feas['throat_radius_km'], a_km))]
        sub = sub.set_index('architecture').loc[order].reset_index()
        y = np.arange(len(sub))
        h = 0.36
        usable = sub['usable_stars_for_n0_0p1'].to_numpy(float)
        enrolled = sub['enrolled_preselected_for_n0_0p1'].to_numpy(float)

        colors_u = ['#94a3b8' if k == 'bulge_idealized_p38_upper_bound' else ('#059669' if 'bright_g165_full' in k else '#2563eb')
                    for k in sub['architecture']]
        ax.barh(y - h / 2, usable, h, color=colors_u, label='Usable stars required')
        ax.barh(y + h / 2, enrolled, h, color='#f97316', alpha=0.80, label='Pre-selected enrolled stars required')
        ax.set_xscale('log')
        ax.set_yticks(y)
        ax.set_yticklabels([short_labels[k] for k in sub['architecture']], fontsize=8.3)
        ax.invert_yaxis()
        ax.set_xlabel('Stars required for 95% detection probability ($n_0 = 0.1\\ \\mathrm{pc}^{-3}$)')
        ax.set_title(title)
        for yi, (u_val, e_val) in enumerate(zip(usable, enrolled)):
            ax.text(max(u_val, e_val) * 1.15, yi, f'{u_val:,.0f} / {e_val:,.0f}', va='center', fontsize=7.6)
        ax.set_xlim(1.0e3 if a_km == 1e6 else 5.0e4, 5.0e6 if a_km == 1e6 else 2.5e8)
        ax.legend(loc='lower right', fontsize=7.8, framealpha=0.92)

    fig.tight_layout()
    dest = out_dir / 'genuine_bulge_feasibility.svg'
    fig.savefig(dest, format='svg')
    plt.close(fig)
    return dest


def write_results_sha256sums(out_dir: pathlib.Path) -> pathlib.Path:
    targets = sorted(p for p in out_dir.iterdir() if p.is_file() and p.name != 'RESULTS_SHA256SUMS.txt')
    lines = []
    for p in targets:
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        lines.append(f'{digest}  {p.name}')
    dest = out_dir / 'RESULTS_SHA256SUMS.txt'
    dest.write_text('\n'.join(lines) + '\n')
    return dest


def main() -> None:
    plot_u0_gap_and_kinematics(OUT_DIR)
    plot_bulge_archival_audit(OUT_DIR)
    plot_genuine_bulge_feasibility(OUT_DIR)
    write_results_sha256sums(OUT_DIR)
    print('[P39] Figures and RESULTS_SHA256SUMS.txt generated.', flush=True)


if __name__ == '__main__':
    main()
