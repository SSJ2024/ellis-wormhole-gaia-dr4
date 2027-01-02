"""Phase 40 publication-grade SVG figure generator (zero network calls)."""

from __future__ import annotations

import hashlib
import json
import pathlib

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / '03_validation/phase40/results'


def fig1_quality_funnel(aud: pd.DataFrame, cat: pd.DataFrame, aud_sum: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    fig.suptitle('Phase 40 Objective 1–4: Independent 100-Star Gaia DR4 + KMTNet Bulge Pilot', fontsize=13, fontweight='bold')

    # Panel A: Per-field unbiased survival funnel (out of 20 enrolled/field)
    ax = axes[0]
    fields = ['BLG02', 'BLG03', 'BLG14', 'BLG04', 'BLG33']
    x = np.arange(len(fields))
    w = 0.19
    bf = aud_sum['by_field']
    stages = [
        ('Gaia v5 OK', [bf[f]['n_gaia_v5_ok'] for f in fields], '#4c72b0'),
        ('KMT <=1"', [bf[f]['n_kmt_match_1as'] for f in fields], '#55a868'),
        ('Distant giant', [bf[f]['n_giant'] for f in fields], '#dd8452'),
        ('Usable (prim.)', [bf[f]['n_usable_giant_primary'] for f in fields], '#c44e52'),
    ]
    for i, (lbl, vals, col) in enumerate(stages):
        bars = ax.bar(x + (i - 1.5) * w, vals, width=w, label=lbl, color=col, alpha=0.92)
        for b in bars:
            h = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2, h + 0.3, f'{int(h)}', ha='center', va='bottom', fontsize=7)
    ax.set_xticks(x)
    ax.set_xticklabels([f'{f}\n({bf[f]["med_f4"]:.2f} f4)' for f in fields], fontsize=8.5)
    ax.set_ylim(0, 23.5)
    ax.set_ylabel('Stars (out of 20 enrolled per field)')
    ax.set_title('(a) Unbiased survival funnel by field')
    ax.legend(fontsize=7.5, loc='upper right', ncol=2)
    ax.grid(axis='y', alpha=0.25)

    # Panel B: Distance vs log(g) giant classification
    ax = axes[1]
    colors = {'confirmed_distant_giant': '#c44e52', 'foreground_star': '#4c72b0', 'ambiguous_or_intermediate': '#8c8c8c'}
    labels = {'confirmed_distant_giant': 'Distant giant', 'foreground_star': 'Foreground', 'ambiguous_or_intermediate': 'Ambiguous'}
    for gc in ('confirmed_distant_giant', 'ambiguous_or_intermediate', 'foreground_star'):
        sub = cat[cat['giant_class'] == gc]
        if len(sub):
            ax.scatter(sub['d_edsd_L250_kpc'], sub['logg'], s=38, alpha=0.85, c=colors[gc], label=f'{labels[gc]} ({len(sub)})', edgecolors='white', linewidth=0.4)
    ax.axvline(4.0, color='#333333', linestyle='--', linewidth=1.0, alpha=0.7)
    ax.axhline(3.5, color='#333333', linestyle=':', linewidth=1.0, alpha=0.7)
    ax.invert_yaxis()
    ax.set_xlabel('EDSD distance median (L = 2.5 kpc) [kpc]')
    ax.set_ylabel('Gaia DR4 log(g) [dex]')
    ax.set_title('(b) Giant purity (97/100 with GSP-Phot log g)')
    ax.legend(fontsize=8, loc='lower right')
    ax.grid(alpha=0.25)

    # Panel C: Actual Gaia+KMTNet temporal overlap distribution
    ax = axes[2]
    m_ok = aud['kmt_parse_status'].eq('ok')
    ov_g = aud.loc[m_ok & aud['giant_class'].eq('confirmed_distant_giant'), 'joint_overlap_yr'].to_numpy(float)
    ov_o = aud.loc[m_ok & ~aud['giant_class'].eq('confirmed_distant_giant'), 'joint_overlap_yr'].to_numpy(float)
    bins = np.linspace(0.0, 4.5, 19)
    ax.hist([ov_g, ov_o], bins=bins, stacked=True, color=['#c44e52', '#9db4d0'], edgecolor='white', label=['Distant giants', 'Other matched'])
    ax.axvline(2.11, color='#dd8452', linestyle='--', linewidth=1.4, label='P39 EWS (2.11 yr)')
    if len(ov_g):
        ax.axvline(float(np.median(ov_g)), color='#8b0000', linestyle='-', linewidth=1.4, label=f'Giant med ({np.median(ov_g):.2f} yr)')
    ax.set_xlabel('Actual Gaia DR4 + KMTNet overlap [yr]')
    ax.set_ylabel('Stars')
    ax.set_title('(c) Joint overlap duration (KMTNet 2016–2025 vs DR4)')
    ax.legend(fontsize=7.5, loc='upper left')
    ax.grid(axis='y', alpha=0.25)

    plt.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT / 'bulge_pilot_quality_funnel.svg')
    plt.close(fig)


def fig2_injections_duration(trials: pd.DataFrame, inj_sum: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.9))
    fig.suptitle('Phase 40 Objective 5–6: Blinded Frozen Detector v5 Recovery & Paired Duration Test', fontsize=12.5, fontweight='bold')

    # Panel A: Recovery rate with 95% CP CIs by arm
    ax = axes[0]
    order = [
        ('halo_a1M_full_fproxy', 'Halo 10^6 km\n(full, f_proxy)'),
        ('halo_a1M_full_unblended', 'Halo 10^6 km\n(full, f=1.0)'),
        ('dur_pair_full', 'Paired dur.\n(full baseline)'),
        ('dur_pair_trunc_2p11yr', 'Paired dur.\n(trunc 2.11 yr)'),
        ('disk_a1M_full_fproxy', 'Disk 10^6 km\n(full, f_proxy)'),
        ('halo_a100k_full_fproxy', 'Halo 10^5 km\n(full, f_proxy)'),
    ]
    arms = inj_sum['arms']
    present = [(k, lbl) for k, lbl in order if k in arms]
    y = np.arange(len(present))[::-1]
    for yi, (k, lbl) in zip(y, present):
        info = arms[k]
        rate = 100.0 * (info['ellis_rate'] or 0.0)
        lo = 100.0 * info['ellis_ci95'][0]
        hi = 100.0 * info['ellis_ci95'][1]
        col = '#c44e52' if 'trunc' not in k else '#dd8452'
        if '100k' in k:
            col = '#4c72b0'
        ax.barh(yi, rate, color=col, alpha=0.88, height=0.58)
        ax.errorbar(rate, yi, xerr=[[rate - lo], [hi - rate]], fmt='none', ecolor='#222222', elinewidth=1.4, capsize=4)
        ax.text(min(hi + 2.0, 102.0), yi, f"{info['ellis_k']}/{info['ellis_n']} ({rate:.1f}%)\nFP {info['point_fp_k']}/{info['point_fp_n']}",
                va='center', ha='left', fontsize=7.6)
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for _, lbl in present], fontsize=8.5)
    ax.set_xlim(0, 130)
    ax.set_xlabel('Ellis recovery rate (%) [95% CP CI]')
    ax.set_title('(a) Recovery & matched point-lens FP (Detector v5)')
    ax.grid(axis='x', alpha=0.25)

    # Panel B: theta_E vs u_0 for main halo a=10^6 km arm (detected vs missed)
    ax = axes[1]
    sub = trials[(trials['arm'] == 'halo_a1M_full_fproxy') & (trials['truth'] == 'ellis')].copy()
    det = sub[sub['candidate']]
    miss = sub[~sub['candidate']]
    if len(miss):
        ax.scatter(miss['true_u0'], miss['true_thetaE'], c='#8c8c8c', marker='x', s=44, alpha=0.85, label=f'Missed ({len(miss)})')
    if len(det):
        ax.scatter(det['true_u0'], det['true_thetaE'], c='#c44e52', marker='o', s=52, alpha=0.9, edgecolors='white', linewidth=0.5, label=f'Recovered ({len(det)})')
    ax.set_yscale('log')
    ax.set_xlabel('True impact parameter |u0|')
    ax.set_ylabel('True angular Einstein radius theta_E [mas]')
    ax.set_title('(b) Halo a = 10^6 km physical draws (real star D_S)')
    ax.legend(fontsize=8.5, loc='best')
    ax.grid(alpha=0.25, which='both')

    plt.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT / 'bulge_pilot_injections_and_duration.svg')
    plt.close(fig)


def fig3_feasibility_breakeven(feas_df: pd.DataFrame, feas_sum: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.9))
    fig.suptitle('Phase 40 Objective 7–8: Hierarchical Discovery Potential & Astra Break-Even Check', fontsize=12.5, fontweight='bold')

    # Panel A: Measured usable yield vs Astra break-even thresholds
    ax = axes[0]
    sc_map = {r['scenario']: r for r in feas_df.to_dict('records')}
    items = [
        ('Primary giant yield\n(unambig 1", RUWE<=1.4)', sc_map['halo_1M_primary_actual_ov_fproxy'], '#c44e52'),
        ('Relaxed giant yield\n(1", no RUWE cut)', sc_map['halo_1M_noruwe_actual_ov_fproxy'], '#dd8452'),
    ]
    x = np.arange(len(items))
    for xi, (lbl, r, col) in zip(x, items):
        pt = 100.0 * r['usable_yield']
        lo = 100.0 * r['yield_ci_lo']
        hi = 100.0 * r['yield_ci_hi']
        ax.bar(xi, pt, width=0.52, color=col, alpha=0.88)
        ax.errorbar(xi, pt, yerr=[[pt - lo], [hi - pt]], fmt='none', ecolor='#222222', elinewidth=1.5, capsize=5)
        ax.text(xi, hi + 2.0, f'{pt:.1f}%\n[{lo:.0f}–{hi:.0f}%]', ha='center', va='bottom', fontsize=8.5, fontweight='bold')
    ax.axhline(61.2, color='#1f77b4', linestyle='--', linewidth=1.6, label='Astra 2.11 yr break-even (61.2%)')
    ax.axhline(24.7, color='#2ca02c', linestyle=':', linewidth=1.8, label='Astra 5.0 yr break-even (24.7%)')
    ax.set_xticks(x)
    ax.set_xticklabels([it[0] for it in items], fontsize=9)
    ax.set_ylim(0, 100)
    ax.set_ylabel('Unbiased usable-star yield (%)')
    ax.set_title('(a) Measured yield vs Astra conditional thresholds')
    ax.legend(fontsize=8, loc='upper right')
    ax.grid(axis='y', alpha=0.25)

    # Panel B: Enrolled stars required (95% det, n0=0.1 pc^-3) with hierarchical 95% bootstrap CIs
    ax = axes[1]
    show = [
        ('halo_1M_primary_actual_ov_fproxy', 'Bulge actual ov.\n(f_proxy, L=2.5)'),
        ('halo_1M_primary_actual_ov_unblended', 'Bulge actual ov.\n(unblended)'),
        ('halo_1M_noruwe_actual_ov_fproxy', 'Bulge no-RUWE\n(actual ov.)'),
        ('halo_1M_primary_5yr_extrap_fproxy', 'Bulge 5.0 yr\n(extrap.*)'),
        ('halo_1M_primary_fixed75_actual_ov', 'Bulge fixed 7.5 kpc\n(sensitivity)'),
    ]
    y = np.arange(len(show))[::-1]
    for yi, (key, lbl) in zip(y, show):
        r = sc_map.get(key)
        if not r or not r['enrolled_req_95_pt']:
            continue
        pt = float(r['enrolled_req_95_pt'])
        lo = float(r['enrolled_req_95_p025']) if pd.notna(r['enrolled_req_95_p025']) else pt
        hi = float(r['enrolled_req_95_p975']) if pd.notna(r['enrolled_req_95_p975']) else pt
        ax.scatter(pt, yi, color='#c44e52', s=64, zorder=4)
        ax.plot([lo, hi], [yi, yi], color='#c44e52', linewidth=2.2, alpha=0.85, zorder=3)
        ax.text(pt, yi + 0.22, f'{int(round(pt)):,}', ha='center', va='bottom', fontsize=7.6)
    ax.axvline(46632, color='#1f77b4', linestyle='--', linewidth=1.6, label='Northern |b|=14° full 5.5 yr (46,632)')
    ax.axvline(13506, color='#2ca02c', linestyle=':', linewidth=1.6, label='P39 bright bulge 5.0 yr (13,506)')
    ax.set_xscale('log')
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for _, lbl in show], fontsize=8.5)
    ax.set_xlabel('Enrolled bright stars required (95% det., n0 = 0.1 pc^-3)')
    ax.set_title('(b) Enrolled-star requirement [95% field+star bootstrap]')
    ax.legend(fontsize=7.6, loc='lower right')
    ax.grid(axis='x', alpha=0.25, which='both')

    plt.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT / 'bulge_pilot_feasibility_breakeven.svg')
    plt.close(fig)


def write_checksums() -> None:
    files = sorted(
        p for p in OUT.iterdir()
        if p.is_file()
        and p.name != 'RESULTS_SHA256SUMS.txt'
        and not p.name.startswith('v10_gap_')
    )
    lines = []
    for p in files:
        h = hashlib.sha256()
        with p.open('rb') as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b''):
                h.update(chunk)
        lines.append(f'{h.hexdigest()}  {p.name}')
    (OUT / 'RESULTS_SHA256SUMS.txt').write_text('\n'.join(lines) + '\n')
    print(f'[P40-FIG] Wrote RESULTS_SHA256SUMS.txt ({len(lines)} files)', flush=True)


def main() -> None:
    aud = pd.read_csv(OUT / 'objective4_audit_100stars.csv', dtype={'gaia_source_id': str})
    cat = pd.read_csv(OUT / 'cohort_100_catalog.csv', dtype={'gaia_source_id': str})
    aud_sum = json.loads((OUT / 'objective4_audit_summary.json').read_text())
    trials = pd.read_csv(OUT / 'objective5_trials.csv', dtype={'gaia_source_id': str})
    inj_sum = json.loads((OUT / 'objective5_summary.json').read_text())
    feas_df = pd.read_csv(OUT / 'objective7_feasibility_bootstrap.csv')
    feas_sum = json.loads((OUT / 'objective7_8_summary.json').read_text())

    fig1_quality_funnel(aud, cat, aud_sum)
    fig2_injections_duration(trials, inj_sum)
    fig3_feasibility_breakeven(feas_df, feas_sum)
    write_checksums()
    print('[P40-FIG] All 3 SVG figures generated cleanly.')


if __name__ == '__main__':
    main()
