"""Generate Phase 29 summary figure: temporal overlap (P28 vs P29), Gaia 16" crowding, and Stage C sim gate."""
import collections, csv, json, math, pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

P28_RES = pathlib.Path('03_validation/phase28/results')
P29_RES = pathlib.Path('03_validation/phase29/results')


def make_figure(out_path=None):
    out_path = pathlib.Path(out_path or (P29_RES / 'phase29_overlap_crowding_sim.png'))
    # Load Gaia DR4 paired transit dates (from P28 locked table)
    gaia_bins = collections.defaultdict(set)
    with (P28_RES / 'gaia_transits.csv').open() as f:
        for r in csv.DictReader(f):
            t = float(r['al_tcb_day'])
            gaia_bins[int(t // 100) * 100].add((r['source_id'], math.floor(t)))

    # Load VVVX Ks dates (from P28 locked table)
    vvv_bins = collections.defaultdict(set)
    with (P28_RES / 'ir_times.csv').open() as f:
        for r in csv.DictReader(f):
            if r['in_nominated_tile'] == 'True':
                tcb = float(r['mjdobs']) - 55197.0
                vvv_bins[int(tcb // 100) * 100].add((r['gaia_source_id'], math.floor(tcb)))

    # Load ASAS-SN V3 dates (from P29 Stage B locked table — no mag/flux!)
    av_bins = collections.defaultdict(set)
    ag_bins = collections.defaultdict(set)
    with (P29_RES / 'asassn_times.csv').open() as f:
        for r in csv.DictReader(f):
            tcb = float(r['mjd']) - 55197.0
            if 1600 <= tcb <= 3800:
                if r['band'] == 'V':
                    av_bins[int(tcb // 100) * 100].add((r['gaia_source_id'], math.floor(tcb)))
                elif r['band'] == 'g':
                    ag_bins[int(tcb // 100) * 100].add((r['gaia_source_id'], math.floor(tcb)))

    bins = list(range(1600, 3800, 100))
    years = [2010.0 + (b + 50) / 365.25 for b in bins]
    g_per_star = [len(gaia_bins[b]) / 75.0 for b in bins]
    v_per_star = [len(vvv_bins[b]) / 75.0 for b in bins]
    av_per_star = [len(av_bins[b]) / 75.0 for b in bins]
    ag_per_star = [len(ag_bins[b]) / 75.0 for b in bins]

    # Crowding fractions
    crowd = list(csv.DictReader((P29_RES / 'crowding_gaia_24as.csv').open()))
    ff_by_tile = {
        t: [float(r['f_frac_16as']) for r in crowd if r['tile'] == t]
        for t in ('b310', 'b295', 'b296')
    }

    # Sim summary
    sim_rows = list(csv.DictReader((P29_RES / 'sim_gate' / 'summary.csv').open()))
    sim_rows.sort(key=lambda r: r['suite'])

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), gridspec_kw={'width_ratios': [1.35, 1.0, 1.2]})
    plt.rcParams.update({'font.size': 9.5})

    # Panel A: Temporal overlap
    ax = axes[0]
    ax2 = ax.twinx()
    ax2.bar(years, v_per_star, width=0.22, alpha=0.22, color='#8c564b', label='VVVX Ks (P28, 2015 peak)')
    ax2.plot(years, av_per_star, '-o', color='#2ca02c', lw=1.8, ms=4, label='ASAS-SN V3 V (P29)')
    ax2.plot(years, ag_per_star, '-s', color='#1f77b4', lw=1.8, ms=4, label='ASAS-SN V3 g (P29)')
    ax.plot(years, g_per_star, '-^', color='#d62728', lw=2.2, ms=5.5, label='Gaia DR4 AL+G')
    ax.axvspan(2017.2, 2018.1, color='#d62728', alpha=0.07, label='Gaia peak (2017)')
    ax.set_xlabel('Year (approx., 100-day TCB bins)')
    ax.set_ylabel('Gaia DR4 distinct days / star', color='#d62728')
    ax2.set_ylabel('Ground distinct nights / star')
    ax.set_title('A. Survey Overlap (75 Stars, b310/b295/b296)')
    ax.set_ylim(0, max(g_per_star) * 1.25)
    ax2.set_ylim(0, max(max(v_per_star), max(av_per_star), max(ag_per_star)) * 1.25)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.5, loc='upper left', frameon=True)
    ax.grid(True, alpha=0.25)

    # Panel B: Gaia DR4 16" flux dilution
    ax = axes[1]
    bins_f = np.linspace(0, 1.0, 11)
    colors = {'b310': '#1f77b4', 'b295': '#ff7f0e', 'b296': '#2ca02c'}
    for tile in ('b310', 'b295', 'b296'):
        ax.hist(ff_by_tile[tile], bins=bins_f, alpha=0.55, color=colors[tile], edgecolor='white', label=f'{tile} (med={np.median(ff_by_tile[tile]):.2f})')
    ax.axvline(0.5, color='#d62728', ls='--', lw=1.6, label='f_target/f_tot = 0.50')
    ax.set_xlabel('Target flux fraction within 16" (Gaia DR4 G)')
    ax.set_ylabel('Witness count (out of 75)')
    ax.set_title('B. ASAS-SN 16" Aperture Crowding')
    ax.legend(fontsize=7.8, loc='upper right', frameon=True)
    ax.grid(True, alpha=0.25)

    # Panel C: Stage C hash-locked synthetic validation (including exact benchmark gate slices)
    ax = axes[2]
    sim_summary = json.loads((P29_RES / 'sim_gate' / 'summary.json').read_text())
    def parse_frac(s):
        a, b = s.split('/')
        return int(a), int(b)
    b410_f, b410_n = parse_frac(sim_summary['sim_ellis_bright_th4_th10'])
    b4_f, b4_n = parse_frac(sim_summary['sim_ellis_bright_th4'])
    ci_f, ci_n = parse_frac(sim_summary['sim_ellis_crowded_f16_ge_0p50'])
    extra = [
        dict(suite='GATE: bright_th4_10', flags=str(b410_f), n=str(b410_n), rate=str(b410_f / b410_n)),
        dict(suite='GATE: bright_th4', flags=str(b4_f), n=str(b4_n), rate=str(b4_f / b4_n)),
        dict(suite='GATE: crowd_f16>=0.5', flags=str(ci_f), n=str(ci_n), rate=str(ci_f / ci_n)),
    ]
    plot_rows = extra + sim_rows
    labels = [r['suite'].replace('sim_', '').replace('sanity_', 'ctrl_') for r in plot_rows]
    rates = [100.0 * float(r['rate']) for r in plot_rows]
    bar_colors = ['#2ca02c' if s.startswith('GATE:') else ('#1f77b4' if 'ellis' in s else '#7f7f7f') for s in labels]
    y = np.arange(len(labels))
    ax.barh(y, rates, color=bar_colors, alpha=0.88)
    for yi, rr, row in zip(y, rates, plot_rows):
        ax.text(rr + 1.5, yi, f"{row['flags']}/{row['n']}", va='center', fontsize=7.8)
    ax.axvline(50.0, color='#d62728', ls='--', lw=1.3, label='50% bench floor')
    ax.axvline(30.0, color='#ff7f0e', ls=':', lw=1.3, label='30% θ4 floor')
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(0, 120)
    ax.set_xlabel('Detector v4 recovery / flag rate (%)')
    ax.set_title('C. Hash-Locked Stage C Validation')
    ax.legend(fontsize=7.3, loc='lower right', frameon=True)
    ax.grid(True, axis='x', alpha=0.25)

    fig.suptitle('Phase 29: ASAS-SN Sky Patrol V3 + Gaia DR4 Overlap, Bulge Crowding & Validation Gate', fontsize=11.5, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_path, dpi=180)
    print(f'[FIG] Saved {out_path}')


if __name__ == '__main__':
    make_figure()
