"""Phase 28 publication-quality coverage & anti-phase figure (timing metadata only, zero fluxes/centroids)."""
import argparse, pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def run(results_dir):
    rd = pathlib.Path(results_dir)
    it = pd.read_csv(rd / 'ir_times.csv', dtype={'gaia_source_id': str})
    gt = pd.read_csv(rd / 'gaia_transits.csv', dtype={'source_id': str})
    jw = pd.read_csv(rd / 'joint_windows.csv', dtype={'gaia_source_id': str})

    fig, axes = plt.subplots(3, 1, figsize=(11.5, 9.2), sharex=True)
    fig.suptitle('Phase 28: VIRAC2 Ks vs Gaia DR4 Cadence Anti-Phase (75 Unexamined Stars, Timing Metadata Only)', fontsize=13, fontweight='bold', y=0.98)

    # Timeline in TCB days since J2010.0 (MJD - 55197)
    bins = np.arange(100, 3801, 40)
    bin_centers = 0.5 * (bins[:-1] + bins[1:])
    years = 2010.0 + bin_centers / 365.25

    for ax, tile in zip(axes, ('b310', 'b295', 'b296')):
        sub_ir = it[(it['tile'] == tile) & (it['in_nominated_tile'] == True)].copy()
        sub_ir['tcb'] = sub_ir['mjdobs'] - 55197.0
        sub_ir['day'] = np.floor(sub_ir['tcb']).astype(int)
        # Distinct clean nights per 40-day bin, averaged across the 25 stars
        ir_star_days = sub_ir[['gaia_source_id', 'day']].drop_duplicates()
        ir_hist, _ = np.histogram(ir_star_days['day'], bins=bins)
        ir_mean = ir_hist / 25.0

        tile_sids = set(jw[jw['tile'] == tile]['gaia_source_id'].unique())
        sub_g = gt[gt['source_id'].isin(tile_sids)].copy()
        sub_g['day'] = np.floor(sub_g['al_tcb_day']).astype(int)
        g_star_days = sub_g[['source_id', 'day']].drop_duplicates()
        g_hist, _ = np.histogram(g_star_days['day'], bins=bins)
        g_mean = g_hist / 25.0

        # Shade locked nominated t0=2000, tE=120 window (1880..2120) and exploratory Gaia peak (2640..2880)
        ax.axvspan(2010.0 + 1880/365.25, 2010.0 + 2120/365.25, color='#f5c26b', alpha=0.35, label='Best locked window (t0=2000, tE=120 d; max 5 Gaia days)')
        ax.axvspan(2010.0 + 2640/365.25, 2010.0 + 2880/365.25, color='#5dade2', alpha=0.25, label='Exploratory Gaia peak (t0=2760, tE=120 d; 0-2 IR nights)')

        ax.bar(years, ir_mean, width=36/365.25, color='#c0392b', alpha=0.72, label='VIRAC2 Ks clean nights / star / 40 d')
        ax.set_ylabel('Mean IR nights / 40 d', color='#922b21', fontsize=10)
        ax.tick_params(axis='y', labelcolor='#922b21')
        ax.set_ylim(0, max(16, ir_mean.max() * 1.25))

        ax2 = ax.twinx()
        ax2.plot(years, g_mean, color='#1b4f72', linewidth=2.2, marker='o', markersize=3.2, label='Gaia DR4 paired AL+G days / star / 40 d')
        ax2.set_ylabel('Mean Gaia days / 40 d', color='#1b4f72', fontsize=10)
        ax2.tick_params(axis='y', labelcolor='#1b4f72')
        ax2.set_ylim(0, max(5.5, g_mean.max() * 1.35))

        # Annotate exact locked counts
        tw = jw[jw['tile'] == tile]
        ir_ok = int((tw['ir_rich_same_tile'] == True).sum())
        max_ir = int(tw['inside_same_tile'].max())
        max_g = int(tw['al_inside'].max())
        ax.set_title(f'Tile {tile} (25 stars): IR-rich={ir_ok}/350 (max {max_ir} nights) | Gaia-rich=0/350 (max {max_g}/6 days) | Joint-rich=0/350', fontsize=10.5, loc='left')
        ax.grid(axis='x', linestyle=':', alpha=0.5)
        if tile == 'b310':
            h1, l1 = ax.get_legend_handles_labels()
            h2, l2 = ax2.get_legend_handles_labels()
            ax.legend(h1 + h2, l1 + l2, loc='upper left', fontsize=8.0, framealpha=0.9)

    axes[-1].set_xlabel('Calendar year (approx. 2010.0 + TCB_day / 365.25)', fontsize=11)
    axes[-1].set_xlim(2010.2, 2020.4)
    fig.text(0.5, 0.008, 'Real-sky coverage metadata only: VIRAC2 mag was never queried; Gaia fluxes/centroids were never parsed. All 75 stars complete (0 HTTP unknown).', ha='center', fontsize=8.5, style='italic', color='#444444')
    plt.tight_layout(rect=[0, 0.025, 1, 0.955])
    out_p = rd / 'phase28_coverage_antiphase.png'
    fig.savefig(out_p, dpi=160)
    plt.close(fig)
    print(f'Saved {out_p}')

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', type=pathlib.Path, default=pathlib.Path('03_validation/phase28/results'))
    args = ap.parse_args()
    run(args.results)
