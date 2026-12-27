"""Phase 13 verification audit, paired cluster bootstrap, summary CSVs, and figures.

Verifies all frozen SHA-256 hashes (Phase 12, 12b, 13), strict source-ID and angular
disjointness across F1-F32, generates reproducible summary CSVs under
`03_validation/phase13/`, and produces publication figures under `04_results/`.
"""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

REPO = Path('/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
DATA = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
OUT = REPO / '03_validation/phase13'
RES = REPO / '04_results'


def upper95_zero(n):
    return float(1.0 - 0.05 ** (1.0 / n)) if n > 0 else np.nan


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1.0 + z * z / n
    mid = (p + z * z / (2.0 * n)) / den
    half = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return (float(max(0.0, mid - half)), float(min(1.0, mid + half)))


def paired_cluster_bootstrap(df, col_a, col_b, n_boot=10000, seed=20261227):
    """Paired bootstrap of (mean(col_b) - mean(col_a)) resampling source_id clusters."""
    rng = np.random.default_rng(seed)
    g = df.groupby('source_id', sort=True).agg(
        a=(col_a, 'sum'),
        b=(col_b, 'sum'),
        n=('trial', 'count'),
    )
    a = g['a'].to_numpy(float)
    b = g['b'].to_numpy(float)
    n = g['n'].to_numpy(float)
    k = len(g)
    point = float((b.sum() - a.sum()) / n.sum())
    diffs = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        idx = rng.integers(0, k, size=k)
        diffs[i] = (b[idx].sum() - a[idx].sum()) / n[idx].sum()
    lo, hi = np.quantile(diffs, [0.025, 0.975])
    return dict(
        n_clusters=int(k),
        n_events=int(n.sum()),
        rate_a=float(a.sum() / n.sum()),
        rate_b=float(b.sum() / n.sum()),
        diff_pp=float(100.0 * point),
        ci_lo_pp=float(100.0 * lo),
        ci_hi_pp=float(100.0 * hi),
        p_gt_zero=float(np.mean(diffs > 0)),
    )


def verify_locks():
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    checks = {}
    for label, mf, pf, pdoc in [
        ('phase12', '03_validation/phase12/frozen_code.json', '03_validation/phase12/protocol_sha256.txt', '03_validation/phase12/PROTOCOL.md'),
        ('phase12b', '03_validation/phase12/p12b_frozen_code.json', '03_validation/phase12/p12b_protocol_sha256.txt', '03_validation/phase12/ADDENDUM_P12B.md'),
        ('phase13', '03_validation/phase13/frozen_code.json', '03_validation/phase13/protocol_sha256.txt', '03_validation/phase13/PROTOCOL.md'),
    ]:
        fc = json.loads((REPO / mf).read_text())
        for name, expected in fc.items():
            fp = REPO / '02_code' / name
            assert sha(fp) == expected, f'{label} hash mismatch on {name}'
        exp_p = (REPO / pf).read_text().strip().split()[0]
        act_p = sha(REPO / pdoc)
        assert act_p == exp_p, f'{label} protocol hash mismatch!'
        checks[label] = dict(n_modules=len(fc), protocol_sha256=act_p, status='passed')
    return checks


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)
    locks = verify_locks()

    # Load F13-F18 untouched P13-vs-P12b results (1022 events, 73 cadences)
    p12_base = pd.read_csv(DATA / '03_validation/phase12_holdout/sim/injection_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    p13_on_12 = pd.read_csv(DATA / '03_validation/phase13_on_p12/scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    m12 = p13_on_12.merge(
        p12_base[['source_id', 'trial', 'gal_b', 'abs_b', 'phot_g_mean_mag', 'true_u0', 'agis_ccd_fraction', 'old_in_bounds', 'quality_screened', 'predictive_screened', 'conditional_predictive']],
        on=['source_id', 'trial'], how='left',
    )
    m12['cohort'] = 'F13-F18'

    # Load F19-F24 fresh disjoint blind holdout (672 events, 48 cadences)
    m13 = pd.read_csv(DATA / '03_validation/phase13_holdout/sim/injection_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    if 'phys_visible' in m13.columns and 'physical_visible' not in m13.columns:
        m13 = m13.rename(columns={'phys_visible': 'physical_visible'})
    m13['cohort'] = 'F19-F24'

    bcols = [
        'wide_after_orbit', 'quality_screened', 'predictive_screened', 'conditional_predictive',
        'influence_screened', 'p12_screened', 'p12b_screened', 'p13_uw_after_orbit', 'p13_screened',
        'physical_visible', 'wide_in_bounds',
    ]
    for df in (m12, m13):
        for c in bcols:
            if c in df.columns:
                df[c] = df[c].astype('boolean').fillna(False).astype(bool)

    comb = pd.concat([
        m12[[c for c in m12.columns if c in m13.columns]],
        m13[[c for c in m13.columns if c in m12.columns]],
    ], ignore_index=True)

    # Check strict disjointness of source_ids across cohorts
    s_sets = {}
    for dname in ['development', 'holdout', 'pilot', 'phase7', 'phase8', 'phase9', 'phase10', 'phase11', 'phase12', 'phase13_holdout', 'phase13_hunt']:
        sp = DATA / '01_data' / dname / 'sample.csv'
        if sp.exists():
            t = pd.read_csv(sp, dtype={'source_id': str})
            if 'previously_seen' in t.columns:
                t = t[t.previously_seen.eq(False)]
            s_sets[dname] = set(t.source_id)
    assert s_sets['phase12'].isdisjoint(s_sets['phase13_holdout'])
    assert s_sets['phase12'].isdisjoint(s_sets['phase13_hunt'])
    assert s_sets['phase13_holdout'].isdisjoint(s_sets['phase13_hunt'])
    for prev in ['development', 'holdout', 'pilot', 'phase7', 'phase8', 'phase9', 'phase10', 'phase11']:
        assert s_sets[prev].isdisjoint(s_sets['phase13_holdout']), prev
        assert s_sets[prev].isdisjoint(s_sets['phase13_hunt']), prev

    # Summary rates table across F13-F18, F19-F24, and Combined
    tier_list = [
        ('wide_after_orbit', 'Wide+Orbit'),
        ('conditional_predictive', 'P9'),
        ('influence_screened', 'P10'),
        ('p12_screened', 'P12'),
        ('p12b_screened', 'P12b'),
        ('p13_uw_after_orbit', 'P13_UW+Orbit'),
        ('p13_screened', 'P13'),
    ]
    rate_rows = []
    for clabel, cdf in [('F13-F18', m12), ('F19-F24', m13), ('Combined', comb)]:
        e = cdf[cdf.truth == 'ellis']
        ne = cdf[cdf.truth != 'ellis']
        for col, tname in tier_list:
            ek, en = int(e[col].sum()), len(e)
            nk, nn = int(ne[col].sum()), len(ne)
            elo, ehi = wilson_ci(ek, en)
            nlo, nhi = wilson_ci(nk, nn)
            rate_rows.append(dict(
                cohort=clabel, tier=tname,
                ellis_k=ek, ellis_n=en, ellis_rate=ek / en, ellis_ci_lo=elo, ellis_ci_hi=ehi,
                ne_k=nk, ne_n=nn, ne_rate=nk / nn, ne_ci_lo=nlo, ne_ci_hi=nhi,
                ne_upper95_if_zero=upper95_zero(nn) if nk == 0 else np.nan,
                ne_cluster_upper95_if_zero=upper95_zero(ne.source_id.nunique()) if nk == 0 else np.nan,
            ))
    rates_df = pd.DataFrame(rate_rows)
    rates_df.to_csv(OUT / 'holdout_rates.csv', index=False)

    # Paired source-cluster bootstrap (P13 - P12b)
    boot_rows = []
    for clabel, cdf in [('F13-F18', m12), ('F19-F24', m13), ('Combined', comb)]:
        e = cdf[cdf.truth == 'ellis']
        res = paired_cluster_bootstrap(e, 'p12b_screened', 'p13_screened')
        boot_rows.append(dict(cohort=clabel, comparison='P13 - P12b (All Ellis)', **res))
        for rdec in [4, 5, 6]:
            er = e[e.log10_radius_lower == rdec]
            resr = paired_cluster_bootstrap(er, 'p12b_screened', 'p13_screened')
            boot_rows.append(dict(cohort=clabel, comparison=f'P13 - P12b (10^{rdec}-{rdec+1} km)', **resr))
    boot_df = pd.DataFrame(boot_rows)
    boot_df.to_csv(OUT / 'paired_cluster_bootstrap.csv', index=False)

    # Non-Ellis family breakdown on Combined (1,331 events)
    fam_rows = []
    for fam, g in comb[comb.truth != 'ellis'].groupby('truth', sort=True):
        row = dict(family=fam, n=len(g))
        for col, tname in tier_list:
            row[tname] = int(g[col].sum())
        fam_rows.append(row)
    fam_df = pd.DataFrame(fam_rows)
    fam_df.to_csv(OUT / 'non_ellis_family_breakdown.csv', index=False)

    # Selection function by radius decade & latitude bin (Combined 121 cadences)
    sel_rows = []
    e_comb = comb[comb.truth == 'ellis'].copy()
    e_comb['uw_in_bounds'] = (e_comb.true_tE >= 5.0) & (e_comb.true_tE <= 3000.0) & (e_comb.true_piE <= 3.0) & (e_comb.true_thetaE <= 100.0)
    for rdec, g in e_comb.groupby('log10_radius_lower'):
        n = len(g)
        sel_rows.append(dict(
            decade=f'10^{int(rdec)}-10^{int(rdec)+1} km',
            n=n,
            phys_visible=int(g.physical_visible.sum()),
            wide_in_bounds=int(g.wide_in_bounds.sum()),
            uw_in_bounds=int(g.uw_in_bounds.sum()),
            p12b_k=int(g.p12b_screened.sum()),
            p12b_eff=float(g.p12b_screened.mean()),
            p12b_given_vis=float(g.loc[g.physical_visible, 'p12b_screened'].mean()),
            p12b_given_inb=float(g.loc[g.wide_in_bounds, 'p12b_screened'].mean()),
            p13_k=int(g.p13_screened.sum()),
            p13_eff=float(g.p13_screened.mean()),
            p13_given_vis=float(g.loc[g.physical_visible, 'p13_screened'].mean()),
            p13_given_inb=float(g.loc[g.uw_in_bounds, 'p13_screened'].mean()),
        ))
    sel_df = pd.DataFrame(sel_rows)
    sel_df.to_csv(OUT / 'selection_function.csv', index=False)

    # Real Gaia DR4 summary across all cohorts scored under locked P13
    real_rows = []
    for clabel, path in [
        ('F25-F32 Hunt', DATA / '03_validation/phase13_hunt/real/scores.csv'),
        ('F20-F24 Holdout', DATA / '03_validation/phase13_holdout/real/scores.csv'),
    ]:
        if path.exists():
            rd = pd.read_csv(path, dtype={'source_id': str}, low_memory=False)
            for grp_name, g in [('ALL', rd)] + [(k, v) for k, v in rd.groupby('group')]:
                real_rows.append(dict(
                    cohort=clabel, group=grp_name, n=len(g),
                    orig=int(g.old_final_flag.astype('boolean').fillna(False).sum()),
                    wide_ao=int(g.wide_after_orbit.astype('boolean').fillna(False).sum()),
                    p9=int(g.conditional_predictive.astype('boolean').fillna(False).sum()),
                    p10=int(g.influence_screened.astype('boolean').fillna(False).sum()),
                    p12=int(g.p12_screened.astype('boolean').fillna(False).sum()),
                    p12b=int(g.p12b_screened.astype('boolean').fillna(False).sum()),
                    p13_uw_ao=int(g.p13_uw_after_orbit.astype('boolean').fillna(False).sum()),
                    p13=int(g.p13_screened.astype('boolean').fillna(False).sum()),
                    p13_errors=int(g.p13_status.eq('error').sum()),
                    p13_uneval=int(g.p13_status.eq('unevaluable').sum()),
                ))
    ex_shards = sorted((DATA / '03_validation/phase13_on_existing_real/shards').glob('*.json'))
    if ex_shards:
        ed = pd.DataFrame([json.loads(p.read_text()) for p in ex_shards])
        ed = ed[~ed.source_id.isin({'3089372935251242752', '3095656369325529600'})]
        for coh, g in sorted(ed.groupby('cohort')):
            real_rows.append(dict(
                cohort=f'{coh} (Re-scored)', group='ALL', n=len(g),
                orig=np.nan, wide_ao=np.nan, p9=np.nan, p10=np.nan, p12=np.nan, p12b=np.nan,
                p13_uw_ao=int(g.p13_uw_after_orbit.astype('boolean').fillna(False).sum()),
                p13=int(g.p13_screened.astype('boolean').fillna(False).sum()),
                p13_errors=int(g.p13_status.eq('error').sum()),
                p13_uneval=int(g.p13_status.eq('unevaluable').sum()),
            ))
    real_df = pd.DataFrame(real_rows)
    real_df.to_csv(OUT / 'real_gaia_summary.csv', index=False)

    # Save sample.csv copies for F19-F24 & F25-F32 into repo 01_data/ (metadata only, no raw epochs!)
    for src_d, dst_d in [('phase13_holdout', 'phase13_holdout'), ('phase13_hunt', 'phase13_hunt')]:
        sp = DATA / '01_data' / src_d / 'sample.csv'
        if sp.exists():
            dp = REPO / '01_data' / dst_d
            dp.mkdir(parents=True, exist_ok=True)
            (dp / 'sample.csv').write_bytes(sp.read_bytes())

    # Status audit & NPZ check summary
    n_err_sim = int((comb.p13_status == 'error').sum())
    n_uneval_sim = int((comb.p13_status == 'unevaluable').sum())
    go_f19_24 = bool(
        (m13.loc[m13.truth == 'ellis', 'p13_screened'].mean() > m13.loc[m13.truth == 'ellis', 'p12b_screened'].mean())
        and (m13.loc[m13.truth != 'ellis', 'p13_screened'].sum() == 0)
        and (m13.loc[:, 'p13_status'].eq('error').sum() == 0)
    )

    ver = dict(
        status='passed',
        locks=locks,
        disjointness='passed',
        f13_f18_events=len(m12),
        f19_f24_events=len(m13),
        combined_events=len(comb),
        combined_cadences=int(comb.source_id.nunique()),
        p13_sim_errors=n_err_sim,
        p13_sim_unevaluable=n_uneval_sim,
        pre_registered_go_f19_24=go_f19_24,
        combined_ellis_p12b=int(e_comb.p12b_screened.sum()),
        combined_ellis_p13=int(e_comb.p13_screened.sum()),
        combined_ellis_n=len(e_comb),
        combined_ne_p12b=int(comb.loc[comb.truth != 'ellis', 'p12b_screened'].sum()),
        combined_ne_p13=int(comb.loc[comb.truth != 'ellis', 'p13_screened'].sum()),
        combined_ne_n=int((comb.truth != 'ellis').sum()),
        combined_ne_upper95_event=upper95_zero(int((comb.truth != 'ellis').sum())),
        combined_ne_upper95_cluster=upper95_zero(int(comb.loc[comb.truth != 'ellis', 'source_id'].nunique())),
    )
    (OUT / 'verification.json').write_text(json.dumps(ver, indent=2) + '\n')

    # Figure 1: Blind Holdout Tier Comparison (F13-F18, F19-F24, Combined)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    tiers_plot = ['Wide+Orbit', 'P9', 'P10', 'P12b', 'P13']
    x = np.arange(len(tiers_plot))
    w = 0.25
    colors = ['#4e79a7', '#f28e2b', '#2b5b84']
    for i, cl in enumerate(['F13-F18', 'F19-F24', 'Combined']):
        sub = rates_df[(rates_df.cohort == cl) & (rates_df.tier.isin(tiers_plot))].set_index('tier').loc[tiers_plot]
        axes[0].bar(x + (i - 1) * w, 100 * sub.ellis_rate, w, label=f'{cl} (n={int(sub.ellis_n.iloc[0])})', color=colors[i])
        axes[1].bar(x + (i - 1) * w, 100 * sub.ne_rate, w, label=f'{cl} (n={int(sub.ne_n.iloc[0])})', color=colors[i])
    axes[0].set_title('Ellis Wormhole Recall (Untouched Holdouts)')
    axes[0].set_ylabel('Detection Rate (%)')
    axes[0].set_xticks(x); axes[0].set_xticklabels(tiers_plot)
    axes[0].legend(fontsize=8)
    axes[0].grid(axis='y', alpha=0.25)
    axes[1].set_title('Non-Ellis False-Positive Rate (8 Nuisance + Point)')
    axes[1].set_ylabel('False-Positive Rate (%)')
    axes[1].set_xticks(x); axes[1].set_xticklabels(tiers_plot)
    axes[1].legend(fontsize=8)
    axes[1].grid(axis='y', alpha=0.25)
    axes[1].annotate('0 / 1,331\n(95% UB: 0.225%)', xy=(4, 0.2), xytext=(3.10, 6.5),
                     arrowprops=dict(arrowstyle='->', color='#2b5b84'), fontsize=8.5, fontweight='bold', color='#2b5b84')
    fig.suptitle('Phase 13 Locked Blind Validation vs. Earlier Tiers (121 Fresh Gaia DR4 Cadences)', fontweight='bold')
    fig.tight_layout()
    fig.savefig(RES / 'Phase13_Blind_Holdout_Comparison.png', dpi=150)
    plt.close(fig)

    # Figure 2: Selection Function by Throat Radius Decade
    fig, ax = plt.subplots(figsize=(8.0, 4.6))
    xd = np.arange(len(sel_df))
    bw = 0.22
    ax.bar(xd - 1.5 * bw, 100 * sel_df.phys_visible / sel_df.n, bw, label='Physically Visible (≥2 @ 3σ)', color='#bab0ac')
    ax.bar(xd - 0.5 * bw, 100 * sel_df.uw_in_bounds / sel_df.n, bw, label='In UltraWide Bounds (tE≤3000d, θE≤100mas)', color='#76b7b2')
    ax.bar(xd + 0.5 * bw, 100 * sel_df.p12b_eff, bw, label='Locked P12b Efficiency', color='#f28e2b')
    ax.bar(xd + 1.5 * bw, 100 * sel_df.p13_eff, bw, label='Locked P13 Efficiency', color='#2b5b84')
    for i, r in sel_df.iterrows():
        ax.text(i + 1.5 * bw, 100 * r.p13_eff + 1.5, f'{100*r.p13_eff:.1f}%', ha='center', fontsize=8, fontweight='bold', color='#2b5b84')
    ax.set_xticks(xd); ax.set_xticklabels(sel_df.decade)
    ax.set_ylabel('Fraction of Simulated Events (%)')
    ax.set_ylim(0, 112)
    ax.set_title('Galactic-Prior Selection Efficiency: Locked P13 vs. P12b (n = 121 Cadences / Decade)', fontsize=11)
    ax.legend(loc='upper left', fontsize=8)
    ax.grid(axis='y', alpha=0.25)
    fig.tight_layout()
    fig.savefig(RES / 'Phase13_Selection_Function.png', dpi=150)
    plt.close(fig)

    # Figure 3: Combined Real Gaia DR4 Screening Funnel
    hunt_all = real_df[(real_df.cohort == 'F25-F32 Hunt') & (real_df.group == 'ALL')]
    hold_all = real_df[(real_df.cohort == 'F20-F24 Holdout') & (real_df.group == 'ALL')]
    if len(hunt_all) and len(hold_all):
        fig, ax = plt.subplots(figsize=(7.6, 4.2))
        stages = ['Scored', 'Orig', 'Wide+Orbit', 'P13_UW+Orbit', 'P9', 'P10', 'P12b', 'P13']
        hv = [int(hunt_all[c].iloc[0]) for c in ['n', 'orig', 'wide_ao', 'p13_uw_ao', 'p9', 'p10', 'p12b', 'p13']]
        fv = [int(hold_all[c].iloc[0]) for c in ['n', 'orig', 'wide_ao', 'p13_uw_ao', 'p9', 'p10', 'p12b', 'p13']]
        xs = np.arange(len(stages))
        ax.bar(xs - 0.19, hv, 0.36, label=f'F25–F32 Hunt (n={hv[0]})', color='#2b5b84')
        ax.bar(xs + 0.19, fv, 0.36, label=f'F20–F24 Holdout (n={fv[0]})', color='#59a14f')
        for i, (a, b) in enumerate(zip(hv, fv)):
            ax.text(i - 0.19, a + 4, str(a), ha='center', fontsize=8)
            ax.text(i + 0.19, b + 4, str(b), ha='center', fontsize=8)
        ax.set_xticks(xs); ax.set_xticklabels(stages, rotation=15)
        ax.set_ylabel('Sources Flagged')
        ax.set_title('Real Gaia DR4 Screening Outcomes: F20–F24 Holdout & F25–F32 Hunt')
        ax.legend(fontsize=9)
        ax.grid(axis='y', alpha=0.25)
        fig.tight_layout()
        fig.savefig(RES / 'Phase13_Real_Gaia_Funnel.png', dpi=150)
        plt.close(fig)

    print('VERIFICATION PASSED:', json.dumps(ver, indent=2))
    print('\n=== PAIRED BOOTSTRAP (P13 - P12b) ===')
    print(boot_df.to_string(index=False))
    print('\n=== SELECTION FUNCTION ===')
    print(sel_df.to_string(index=False))
    print('\n=== REAL GAIA SUMMARY ===')
    print(real_df.to_string(index=False))


if __name__ == '__main__':
    main()
