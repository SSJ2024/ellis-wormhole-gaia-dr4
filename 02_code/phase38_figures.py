"""Phase 38 publication-quality SVG figures and checksum manifest builder."""

from __future__ import annotations

import argparse
import hashlib
import math
import pathlib
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import phase38_exposure as E38

plt.rcParams.update({
    'font.size': 10,
    'axes.titlesize': 11,
    'axes.labelsize': 10,
    'legend.fontsize': 8.5,
    'axes.grid': True,
    'grid.alpha': 0.25,
    'svg.hashsalt': 'phase38-ellis-v1',
})


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def plot_distance_and_exposure(data_dir: pathlib.Path, out_dir: pathlib.Path) -> pathlib.Path:
    """Plot Gaia DR4 distance distribution of the 3,234 stars and exposure contribution by distance."""
    cat = pd.read_csv(data_dir / 'searched_stars_3234.csv')
    contrib = pd.read_csv(out_dir / 'distance_bin_exposure_contrib.csv')

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

    # Left: Gaia DR4 EDSD distance histogram by survey
    ax = axes[0]
    bins = np.linspace(0.0, 8.0, 33)
    ztf_d = cat.loc[cat['survey'] == 'ZTF', 'd_edsd_median_kpc'].clip(upper=8.0)
    asa_d = cat.loc[cat['survey'] == 'ASAS-SN', 'd_edsd_median_kpc'].clip(upper=8.0)
    ax.hist(ztf_d, bins=bins, density=True, alpha=0.65, color='#2563eb',
            label=f'Gaia+ZTF (N={len(ztf_d):,}, med={ztf_d.median():.2f} kpc)')
    ax.hist(asa_d, bins=bins, density=True, histtype='step', linewidth=2.0, color='#dc2626',
            label=f'Gaia+ASAS-SN (N={len(asa_d)}, med={asa_d.median():.2f} kpc)')
    ax.axvline(2.0, color='#374151', linestyle='--', linewidth=1.3, label='Phase 36/37 benchmark (2.0 kpc)')
    ax.set_xlabel('Gaia DR4 EDSD median source distance $D_S$ (kpc, clipped at 8)')
    ax.set_ylabel('Probability density')
    ax.set_title('Real Gaia DR4 source distances (3,234 searched stars)')
    ax.legend(frameon=True, facecolor='white', framealpha=0.9)

    # Right: Star count fraction vs effective exposure fraction by distance bin (halo & disk, a=10^5 km)
    ax = axes[1]
    halo = contrib[contrib['population_model'] == 'halo_isothermal']
    disk = contrib[contrib['population_model'] == 'galactic_disk']
    x = np.arange(len(halo))
    w = 0.26
    ax.bar(x - w, 100.0 * halo['star_fraction'], width=w, color='#94a3b8', label='Fraction of stars')
    ax.bar(x, 100.0 * halo['exposure_100k_fraction'], width=w, color='#2563eb', label='Halo exposure share ($a=10^5$ km)')
    ax.bar(x + w, 100.0 * disk['exposure_100k_fraction'], width=w, color='#059669', label='Disk exposure share ($a=10^5$ km)')
    ax.set_xticks(x)
    ax.set_xticklabels(halo['distance_bin_kpc'].tolist())
    ax.set_xlabel('Source distance bin $D_S$ (kpc)')
    ax.set_ylabel('Percentage of total (%)')
    ax.set_title('Distant giants dominate halo exposure; disk peaks at 1–3.5 kpc')
    ax.legend(frameon=True, facecolor='white', framealpha=0.9)

    fig.tight_layout()
    dest = out_dir / 'distance_distribution.svg'
    fig.savefig(dest, format='svg')
    plt.close(fig)
    return dest


def plot_abundance_limits(out_dir: pathlib.Path) -> pathlib.Path:
    """Plot 95% CL local wormhole number-density upper limits n_{0,95}(a) across population models."""
    df = pd.read_csv(out_dir / 'exposure_and_limits.csv')
    sub = df[df['cohort'] == 'all_surveys']

    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.7))

    # Left: Empirical-anchored limits across all 4 Galactic population models + anchor zone shading
    ax = axes[0]
    styles = {
        'halo_isothermal': ('#1d4ed8', '-', 'Halo isothermal ($v_c=220$ km/s)'),
        'uniform_local_v220': ('#7c3aed', '--', 'Uniform local ($v_{\\rm rms}=220$ km/s)'),
        'uniform_local_v50': ('#d97706', '-.', 'Uniform local ($v_{\\rm rms}=50$ km/s)'),
        'galactic_disk': ('#059669', '-', 'Galactic disk (thin+thick, $\\sigma=35$ km/s)'),
    }
    ax.axvspan(1.0e4, 1.0e6, color='#e0f2fe', alpha=0.55, label='Phase 36/37 tested anchor range')
    for mname, (color, ls, label) in styles.items():
        m = sub[(sub['population_model'] == mname) & (sub['efficiency_mode'] == 'empirical_anchored')]
        ax.loglog(m['throat_radius_km'], m['n0_95_pc3'], color=color, linestyle=ls, linewidth=2.1, label=label)
    ax.axhline(E38.LOCAL_STELLAR_DENSITY_PC3, color='#dc2626', linestyle=':', linewidth=1.6,
               label='Local stellar density ($n_\\star \\approx 0.1\\,{\\rm pc}^{-3}$)')
    ax.set_xlim(1.0e3, 1.0e7)
    ax.set_ylim(1.0e-2, 1.0e7)
    ax.set_xlabel('Ellis wormhole throat radius $a$ (km)')
    ax.set_ylabel('95% CL upper limit $n_{0,95}$ ($\\mathrm{pc}^{-3}$)')
    ax.set_title('95% CL abundance upper limits (3,234 stars, 0 detections)')
    ax.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.92, fontsize=8.0)

    # Right: Efficiency-model envelope (conservative tested-only vs empirical vs matched u_max=2.0 ceiling)
    ax = axes[1]
    ax.axvspan(1.0e4, 1.0e6, color='#e0f2fe', alpha=0.55)
    for mname, color, name_short in (('halo_isothermal', '#1d4ed8', 'Halo'), ('galactic_disk', '#059669', 'Disk')):
        emp = sub[(sub['population_model'] == mname) & (sub['efficiency_mode'] == 'empirical_anchored')]
        cons = sub[(sub['population_model'] == mname) & (sub['efficiency_mode'] == 'conservative_tested_only')]
        ceil = sub[(sub['population_model'] == mname) & (sub['efficiency_mode'] == 'idealized_ceiling')]
        ax.loglog(emp['throat_radius_km'], emp['n0_95_pc3'], color=color, linewidth=2.2, label=f'{name_short}: empirical (u0 in [0,2])')
        cons_fin = cons[np.isfinite(cons['n0_95_pc3'])]
        ax.loglog(cons_fin['throat_radius_km'], cons_fin['n0_95_pc3'], color=color, linestyle='--', linewidth=1.4, label=f'{name_short}: tested u0 strata CI-lo only')
        ax.loglog(ceil['throat_radius_km'], ceil['n0_95_pc3'], color=color, linestyle=':', linewidth=1.5, label=f'{name_short}: idealized $\\varepsilon=1$ (u0 in [0,2])')
    ax.axhline(E38.LOCAL_STELLAR_DENSITY_PC3, color='#dc2626', linestyle=':', linewidth=1.4)
    ax.set_xlim(1.0e3, 1.0e7)
    ax.set_ylim(1.0e-2, 1.0e7)
    ax.set_xlabel('Ellis wormhole throat radius $a$ (km)')
    ax.set_ylabel('Model-conditional bound $n_{0,95}$ ($\\mathrm{pc}^{-3}$)')
    ax.set_title('Sensitivity bracket: tested-$u_0$ CI-lo vs empirical vs $\\varepsilon=1$ ($u_0\\leq 2$)')
    ax.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.92, fontsize=7.6)

    fig.tight_layout()
    dest = out_dir / 'abundance_limits.svg'
    fig.savefig(dest, format='svg')
    plt.close(fig)
    return dest


def plot_feasibility_scaling(out_dir: pathlib.Path) -> pathlib.Path:
    """Plot model-conditional 95% sensitivity reach vs star count (3,234 to 10^6) across 3 architectures."""
    feas = pd.read_csv(out_dir / 'feasibility_scaling.csv')

    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6))
    arch_styles = {
        'current_ztf_b14_1p23yr': ('#dc2626', '--', 'o', 'Current Northern $|b|=14^\\circ$ Gaia+ZTF (1.23 yr)'),
        'full_dr4_b14_5p5yr': ('#d97706', '-.', 's', 'Full 5.5 yr overlap at $|b|=14^\\circ$'),
        'deep_bulge_5p5yr': ('#1d4ed8', '-', '^', 'Deep bulge ($D_S=7.5$ kpc, 5.5 yr; idealized transfer*)'),
    }

    for ax, (mname, title) in zip(axes, (
        ('halo_isothermal', 'Halo isothermal ($v_c=220$ km/s, $a=10^6$ km)'),
        ('galactic_disk', 'Galactic disk ($\\sigma=35$ km/s, $a=10^5$ km)'),
    )):
        target_a = 1.0e6 if mname == 'halo_isothermal' else 1.0e5
        sub = feas[(feas['population_model'] == mname) & (np.isclose(feas['throat_radius_km'], target_a, rtol=1e-3))]
        for arch, (color, ls, mk, label) in arch_styles.items():
            a_sub = sub[sub['architecture'] == arch].sort_values('n_stars')
            ax.loglog(a_sub['n_stars'], a_sub['n0_95_pc3'], color=color, linestyle=ls, marker=mk,
                      linewidth=2.0, markersize=6, label=label)
        ax.axhline(0.1, color='#111827', linestyle=':', linewidth=1.3, label='Local stellar density ($0.1\\,{\\rm pc}^{-3}$)')
        ax.axhline(1.0e-4, color='#6b7280', linestyle=':', linewidth=1.1, label='$10^{-4}\\,{\\rm pc}^{-3}$ benchmark')
        ax.axvline(3234, color='#9ca3af', linestyle='--', linewidth=1.0)
        ax.set_xlabel('Number of searched stars $N$')
        ax.set_ylabel('Projected model-conditional $n_{0,95}$ ($\\mathrm{pc}^{-3}$)')
        ax.set_title(title)
        ax.set_xlim(2.5e3, 1.5e6)
        ax.legend(loc='lower left', frameon=True, facecolor='white', framealpha=0.92, fontsize=7.6)

    fig.tight_layout()
    dest = out_dir / 'feasibility_scaling.svg'
    fig.savefig(dest, format='svg')
    plt.close(fig)
    return dest


def write_results_checksums(out_dir: pathlib.Path) -> pathlib.Path:
    out_dir = pathlib.Path(out_dir)
    files = sorted(
        p.name for p in out_dir.iterdir()
        if p.is_file() and p.name != 'RESULTS_SHA256SUMS.txt'
    )
    lock_path = out_dir / 'RESULTS_SHA256SUMS.txt'
    lock_path.write_text(''.join(f'{sha256_file(out_dir / name)}  {name}\n' for name in files))
    return lock_path


def main() -> None:
    parser = argparse.ArgumentParser(description='Generate Phase 38 SVG figures and checksum manifest.')
    parser.add_argument('--data-dir', type=pathlib.Path, default=ROOT / '03_validation/phase38/data')
    parser.add_argument('--out-dir', type=pathlib.Path, default=ROOT / '03_validation/phase38/results')
    args = parser.parse_args()
    plot_distance_and_exposure(args.data_dir, args.out_dir)
    plot_abundance_limits(args.out_dir)
    plot_feasibility_scaling(args.out_dir)
    write_results_checksums(args.out_dir)
    print('[P38] Figures and RESULTS_SHA256SUMS.txt generated.', flush=True)


if __name__ == '__main__':
    main()
