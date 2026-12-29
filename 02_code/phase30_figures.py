"""Generate Phase 30 summary figure: isolation/overlap vs P29, Stage C Detector v5 gate, and v5 vs v4 artifact suppression."""
import collections, csv, json, math, pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

P29_RES = pathlib.Path('03_validation/phase29/results')
P30_RES = pathlib.Path('03_validation/phase30/results')


def make_figure(out_path=None):
    out_path = pathlib.Path(out_path or (P30_RES / 'phase30_isolated_v5_results.png'))

    # Crowding comparison: P29 bulge vs P30 intermediate-latitude
    c29 = [float(r['f_frac_16as']) for r in csv.DictReader((P29_RES / 'crowding_gaia_24as.csv').open())]
    c30 = [float(r['f_frac_16as']) for r in csv.DictReader((P30_RES / 'crowding_gaia_24as.csv').open())]

    # Temporal overlap (100-day TCB bins across 120 stars)
    gaia_bins = collections.defaultdict(set)
    with (P30_RES / 'gaia_transits.csv').open() as f:
        for r in csv.DictReader(f):
            t = float(r['al_tcb_day'])
            gaia_bins[int(t // 100) * 100].add((r['source_id'], math.floor(t)))
    av_bins = collections.defaultdict(set)
    ag_bins = collections.defaultdict(set)
    with (P30_RES / 'asassn_times.csv').open() as f:
        for r in csv.DictReader(f):
            tcb = float(r['mjd']) - 55197.0
            if 1600 <= tcb <= 3800:
                if r['band'] == 'V':
                    av_bins[int(tcb // 100) * 100].add((r['gaia_source_id'], math.floor(tcb)))
                elif r['band'] == 'g':
                    ag_bins[int(tcb // 100) * 100].add((r['gaia_source_id'], math.floor(tcb)))

    bins = list(range(1600, 3800, 100))
    years = [2010.0 + (b + 50) / 365.25 for b in bins]
    g_ps = [len(gaia_bins[b]) / 120.0 for b in bins]
    v_ps = [len(av_bins[b]) / 120.0 for b in bins]
    ag_ps = [len(ag_bins[b]) / 120.0 for b in bins]

    # Stage C summary
    sim_rows = list(csv.DictReader((P30_RES / 'sim_gate' / 'summary.csv').open()))
    sim_rows.sort(key=lambda r: r['suite'])
    sim_sum = json.loads((P30_RES / 'sim_gate' / 'summary.json').read_text())

    # Stage D summary
    real_sum = json.loads((P30_RES / 'real_search' / 'summary.json').read_text())
    s0 = json.loads((P30_RES / 'stage0_audit.json').read_text())

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.2))
    plt.rcParams.update({'font.size': 9.2})

    # Panel A: Isolation improvement
    ax = axes[0, 0]
    bf = np.linspace(0, 1.0, 21)
    ax.hist(c29, bins=bf, alpha=0.60, color='#d62728', edgecolor='white', label=f'P29 bulge (N={len(c29)}, med={np.median(c29):.3f})')
    ax.hist(c30, bins=bf, alpha=0.72, color='#2ca02c', edgecolor='white', label=f'P30 |b|=14° (N={len(c30)}, med={np.median(c30):.3f})')
    ax.axvline(0.80, color='#1f77b4', ls='--', lw=1.6, label='P30 isolation floor (0.80)')
    ax.set_xlabel('Target flux fraction within 16" (Gaia DR4 G)')
    ax.set_ylabel('Enrolled stars')
    ax.set_title('A. Breaking Bulge Crowding: 16" Aperture Flux Fraction')
    ax.legend(fontsize=8.0, loc='upper center', frameon=True)
    ax.grid(True, alpha=0.25)

    # Panel B: Temporal overlap
    ax = axes[0, 1]
    ax2 = ax.twinx()
    ax2.plot(years, v_ps, '-o', color='#2ca02c', lw=1.8, ms=4, label='ASAS-SN V3 V')
    ax2.plot(years, ag_ps, '-s', color='#1f77b4', lw=1.8, ms=4, label='ASAS-SN V3 g')
    ax.plot(years, g_ps, '-^', color='#d62728', lw=2.2, ms=5.5, label='Gaia DR4 (v5 CCD guard)')
    ax.axvspan(2017.2, 2018.1, color='#d62728', alpha=0.07, label='2017 peak')
    ax.set_xlabel('Year (approx., 100-day TCB bins)')
    ax.set_ylabel('Gaia DR4 distinct days / star', color='#d62728')
    ax2.set_ylabel('ASAS-SN V3 distinct nights / star')
    ax.set_title('B. Signal-Blind Survey Overlap (N=120, |b|=14°)')
    ax.set_ylim(0, max(g_ps) * 1.28 if g_ps else 1)
    ax2.set_ylim(0, max(max(v_ps), max(ag_ps)) * 1.28 if (v_ps or ag_ps) else 1)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.6, loc='upper left', frameon=True)
    ax.grid(True, alpha=0.25)

    # Panel C: Stage C hash-locked validation gate
    ax = axes[1, 0]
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
    ax.set_xlim(0, 120)
    ax.set_xlabel('Detector v5 flag / recovery rate (%)')
    ax.set_title(f'C. Stage C Hash-Locked Gate ({sim_sum["total_trials"]} trials, {sim_sum["errors"]} err)')
    ax.legend(fontsize=7.3, loc='lower right', frameon=True)
    ax.grid(True, axis='x', alpha=0.25)

    # Panel D: Artifact suppression (v4 -> v5) and 95% IID UB scaling
    ax = axes[1, 1]
    n_p30 = int(real_sum['unsealed_stars'])
    ns = np.array([3, 10, 30, max(n_p30, 1), 300, 1000, 2995])
    ubs = 100.0 * (1.0 - 0.05 ** (1.0 / ns))
    ax.plot(ns, ubs, '-o', color='#1f77b4', lw=2.0, label='Exact 1-sided 95% IID UB (0 det)')
    ax.scatter([3], [100.0 * (1.0 - 0.05 ** (1.0 / 3.0))], color='#d62728', s=80, zorder=5, label='P29 bulge (N=3, 63.2%)')
    if n_p30 > 0 and real_sum.get('exact_onesided_95_iid_ub_pct') is not None:
        ax.scatter([n_p30], [real_sum['exact_onesided_95_iid_ub_pct']], color='#2ca02c', s=95, zorder=6,
                   label=f'P30 |b|=14° (N={n_p30}, {real_sum["exact_onesided_95_iid_ub_pct"]:.2f}%)')
    ax.axhline(0.1, color='#9467bd', ls=':', lw=1.3, label='0.1% survey-ready target (N=2,995)')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Unsealed isolated real stars (N)')
    ax.set_ylabel('95% IID upper bound on rate (%)')
    ax.set_title('D. Sample Scaling & v5 Non-AGIS Artifact Suppression')
    ax.grid(True, which='both', alpha=0.25)
    ax.legend(fontsize=7.6, loc='upper right', frameon=True)
    # Inset text summarizing Stage 0 + Stage C glitch suppression
    gl_v4 = sim_sum.get('alt_single_nonagis_glitch_median_dchi2_AL_v4_diag', float('nan'))
    gl_v5 = sim_sum.get('alt_single_nonagis_glitch_median_dchi2_AL_v5', float('nan'))
    p29_v = [r for r in s0['p29_unsealed_3star_replay'] if r['gaia_source_id'] == '4065901468740408448' and r['band'] == 'V'][0]
    note = (
        f"Detector v5 guard: cf ∈ {{0, 8192}}, n_ccd ≥ 2\n"
        f"P29 b310 V Δχ²_AL: {p29_v['dchi2_AL_null_v4']:.1f} → {p29_v['dchi2_AL_null_v5']:.3f}\n"
        f"Sim glitch med Δχ²_AL: {gl_v4:.1f} → {gl_v5:.2f}"
    )
    ax.text(0.04, 0.06, note, transform=ax.transAxes, fontsize=7.6,
            bbox=dict(boxstyle='round,pad=0.35', facecolor='#f7f7f7', edgecolor='#999999'))

    fig.suptitle('Phase 30: Bright Isolated |b|=14° ASAS-SN V3 + Gaia DR4 Search & Detector v5 Validation', fontsize=12.0, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_path, dpi=180)
    print(f'[FIG] Saved {out_path}')


if __name__ == '__main__':
    make_figure()
