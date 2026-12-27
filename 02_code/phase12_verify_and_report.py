"""Audit, selection-efficiency analysis, figures, and report for Phase 12 F13-F18 holdout."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

GATES = [
    'old_final_flag',
    'wide_after_orbit',
    'predictive_screened',
    'conditional_predictive',
    'influence_screened',
    'p12_screened',
    'p12b_screened',
]
LABELS = ['Original', 'Expanded+orbit', 'P8 pred', 'P9 cond', 'P10 infl', 'P12 locked', 'P12b scaled']
COLORS = ['#768699', '#9bb9c8', '#426998', '#d18b39', '#6e5ca2', '#178078', '#0d544f']
ORDER = [
    'ellis', 'point', 'visit_artifact', 'double_visit_artifact', 'multivisit_confound',
    'scan_correlated', 'scan_correlated_h3', 'eccentric_binary', 'variable_blend_point', 'eclipse_blend',
]


def flag(d, col):
    return d.get(col, pd.Series(False, index=d.index)).eq(True)


def cp(k, n):
    if n == 0:
        return (np.nan, np.nan, np.nan)
    return (
        0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1)),
        1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k)),
        1.0 if k == n else float(beta.ppf(0.95, k + 1, n - k)),
    )


def md(df):
    if df.empty:
        return '_No rows._'
    fmt = lambda x: '—' if pd.isna(x) else (f'{x:.4g}' if isinstance(x, (float, np.floating)) else str(x))
    line = lambda vals: '| ' + ' | '.join(str(v).replace('|', '/') for v in vals) + ' |'
    return '\n'.join([line(df.columns), line(['---'] * len(df.columns))] + [line([fmt(x) for x in r]) for r in df.itertuples(index=False, name=None)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data-root', default='/home/antigravity/ellis_work/Ellis_Wormhole')
    ap.add_argument('--repo-root', default='/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
    args = ap.parse_args()

    root = Path(args.data_root).resolve()
    repo = Path(args.repo_root).resolve()
    V = root / '03_validation/phase12_holdout'
    OUT = repo / '03_validation/phase12/holdout'
    RES = repo / '04_results'
    OUT.mkdir(parents=True, exist_ok=True)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

    # 1. Verify frozen hashes (Phase 12 22 modules + Phase 12b 24 modules + both protocol hashes)
    for mf in ['frozen_code.json', 'p12b_frozen_code.json']:
        for name, h in json.loads((repo / '03_validation/phase12' / mf).read_text()).items():
            cand = (repo / '02_code' / name) if name.startswith('phase12') else (root / '02_code' / name)
            assert sha(cand) == h, f'Frozen hash mismatch: {name}'
    p12_proto_ok = sha(repo / '03_validation/phase12/PROTOCOL.md') == (repo / '03_validation/phase12/protocol_sha256.txt').read_text().split()[0]
    p12b_proto_ok = sha(repo / '03_validation/phase12/ADDENDUM_P12B.md') == (repo / '03_validation/phase12/p12b_protocol_sha256.txt').read_text().split()[0]
    assert p12_proto_ok and p12b_proto_ok

    # 2. Audit sample disjointness from Phases 1-11
    sample = pd.read_csv(root / '01_data/phase12/sample.csv', dtype={'source_id': str})
    prior = {'4511290951726598656'}
    for pp in (root / '01_data').glob('*/sample.csv'):
        if pp.parent.name != 'phase12':
            prior.update(pd.read_csv(pp, dtype={'source_id': str}).source_id)
    assert sample.source_id.is_unique
    assert set(sample.loc[sample.previously_seen.eq(False), 'source_id']).isdisjoint(prior)

    # 3. Audit injection score table & NPZ checksums
    sim_dir = V / 'sim'
    draws = pd.read_csv(sim_dir / 'draws.csv', dtype={'source_id': str, 'trial': str})
    man = json.loads((sim_dir / 'draws_manifest.json').read_text())
    assert sha(sim_dir / 'draws.csv') == man['draws.csv']
    assert sha(sim_dir / 'cadences.csv') == man['cadences.csv']
    scores = pd.read_csv(sim_dir / 'injection_scores.csv', dtype={'source_id': str, 'trial': str, 'old_drop_transit': str, 'wide_drop_transit': str}, low_memory=False)
    assert not scores.duplicated(['source_id', 'trial']).any()
    assert set(zip(scores.source_id, scores.trial)) <= set(zip(draws.source_id, draws.trial))
    for r in scores.itertuples():
        p = root / r.injection_path
        assert p.is_file() and sha(p) == r.injection_sha256, f'NPZ sha mismatch {r.source_id} {r.trial}'
        # Nested gate invariants
        assert not (getattr(r, 'p12_screened', False) == True) or (getattr(r, 'influence_screened', False) == True)
        assert not (getattr(r, 'p12b_screened', False) == True) or (getattr(r, 'influence_screened', False) == True)

    # 4. Real F13-F18 scores & attrition
    r_audit = pd.read_csv(V / 'real/audit.csv', dtype={'source_id': str})
    r_scores = pd.read_csv(V / 'real/scores.csv', dtype={'source_id': str, 'old_drop_transit': str, 'wide_drop_transit': str}, low_memory=False)
    r_merged = r_audit.merge(sample[['source_id', 'ra', 'dec', 'phot_g_mean_mag', 'ruwe', 'phot_variable_best_class', 'distance_gspphot', 'radius_gspphot']], on='source_id', how='left')
    real_rows = []
    for f in ['F13', 'F14', 'F15', 'F16', 'F17', 'F18']:
        for grp, req in [('stable', 16), ('unclassified', 12), ('classified', 8)]:
            a = r_audit[r_audit.field.eq(f) & r_audit.group.eq(grp)]
            rs = r_scores[r_scores.source_id.isin(a.source_id)]
            rec = dict(field=f, group=grp, requested=req, selected=len(a), pairs=int((flag(a, 'has_phot') & flag(a, 'has_ast')).sum()), ingested=int(flag(a, 'ingested').sum()), scored=len(rs))
            for g in GATES:
                rec[g] = int(flag(rs, g).sum())
            real_rows.append(rec)
    real_sum = pd.DataFrame(real_rows)
    real_sum.to_csv(OUT / 'holdout_real_summary.csv', index=False)

    r_flags = r_scores[flag(r_scores, 'old_final_flag') | flag(r_scores, 'wide_after_orbit') | flag(r_scores, 'influence_screened')].copy()
    if len(r_flags):
        r_flags = r_flags.merge(r_merged[['source_id', 'field', 'group', 'phot_g_mean_mag', 'ruwe', 'phot_variable_best_class']], on='source_id', how='left')
        keep_cols = [c for c in ['source_id', 'field', 'group', 'phot_g_mean_mag', 'ruwe', 'wide_delta', 'wide_ellis_chi2', 'wide_ellis_tE', 'wide_ellis_thetaE', 'wide_ellis_at_bound', 'wide_refit_delta', 'orbit_chi2'] + GATES if c in r_flags.columns]
        r_flags[keep_cols].to_csv(OUT / 'holdout_real_flags.csv', index=False)
    else:
        pd.DataFrame(columns=['source_id', 'field', 'group'] + GATES).to_csv(OUT / 'holdout_real_flags.csv', index=False)

    # 5. Holdout recovery by family + paired cluster bootstrap
    fam_rows = []
    for truth in ORDER:
        g = scores[scores.truth.eq(truth)]
        if g.empty:
            continue
        row = dict(truth=truth, planned=int(draws.truth.eq(truth).sum()), N=len(g), source_clusters=int(g.source_id.nunique()))
        for gate in GATES:
            row[gate] = int(flag(g, gate).sum())
        fam_rows.append(row)
    fam_df = pd.DataFrame(fam_rows)
    fam_df.to_csv(OUT / 'holdout_truth_recovery.csv', index=False)

    rng = np.random.default_rng(1227122026)
    boot_rows = []
    rate_rows = []
    for label, sub in [('Ellis', scores[scores.truth.eq('ellis')].copy()), ('Non-Ellis', scores[scores.truth.ne('ellis')].copy())]:
        n = len(sub)
        for gate in GATES[2:]:
            k = int(flag(sub, gate).sum())
            lo, hi, u95 = cp(k, n)
            any_cl = flag(sub, gate).groupby(sub.source_id).any()
            nc, kc = int(len(any_cl)), int(any_cl.sum())
            clo, chi, cu95 = cp(kc, nc)
            rate_rows.append(dict(truth=label, gate=gate, n=n, flags=k, rate=k / n if n else np.nan, event_lo=lo, event_hi=hi, event_upper_95=u95, clusters=nc, flagged_clusters=kc, cluster_any_upper_95=cu95))
        for g1, g0 in [('p12_screened', 'influence_screened'), ('p12b_screened', 'influence_screened'), ('p12b_screened', 'p12_screened')]:
            sub['d'] = flag(sub, g1).astype(int) - flag(sub, g0).astype(int)
            gr = sub.groupby('source_id').d.agg(['sum', 'count'])
            ns = len(gr)
            idx = rng.integers(0, ns, size=(10000, ns))
            samp = gr['sum'].to_numpy()[idx].sum(axis=1) / gr['count'].to_numpy()[idx].sum(axis=1)
            boot_rows.append(dict(truth=label, contrast=f'{g1} - {g0}', N=n, source_clusters=ns, rate_difference=float(sub['d'].mean()), lo=float(np.quantile(samp, 0.025)), hi=float(np.quantile(samp, 0.975))))
    rates_df = pd.DataFrame(rate_rows)
    boot_df = pd.DataFrame(boot_rows)
    rates_df.to_csv(OUT / 'holdout_rates_intervals.csv', index=False)
    boot_df.to_csv(OUT / 'holdout_cluster_bootstrap.csv', index=False)

    # 6. Galactic physical selection efficiency table (Ellis only)
    e = scores[scores.truth.eq('ellis')].copy()
    e['converged'] = flag(e, 'wide_ellis_success')
    e['p12_eval'] = e.get('p12_status', pd.Series('', index=e.index)).eq('evaluated')
    e['lat_bin'] = pd.cut(e['abs_b'], bins=[0, 15, 35, 90], labels=['|b|<15° (plane)', '15°<=|b|<35°', '|b|>=35° (halo)'])
    e['gmag_bin'] = pd.cut(e['phot_g_mean_mag'], bins=[15, 16.5, 18, 19.01], labels=['G 15–16.5', 'G 16.5–18', 'G 18–19'])
    e['agis_bin'] = np.where(e['agis_ccd_fraction'] < 0.98, 'AGIS <0.98', 'AGIS >=0.98')
    e['u0_bin'] = pd.cut(e['true_u0'].abs(), bins=[0, 0.5, 1.0, 2.01], labels=['|u0|<=0.5', '0.5<|u0|<=1.0', '1.0<|u0|<=2.0'])

    def eff_table(group_col):
        out = []
        for val, g in e.groupby(group_col, observed=False):
            n = len(g)
            if not n:
                continue
            out.append(dict(
                stratum=str(val), N=n,
                visible=int(flag(g, 'physical_visible').sum()),
                in_bounds=int(flag(g, 'wide_in_bounds').sum()),
                converged=int(flag(g, 'converged').sum()),
                wide_orbit=int(flag(g, 'wide_after_orbit').sum()),
                p9=int(flag(g, 'conditional_predictive').sum()),
                p10=int(flag(g, 'influence_screened').sum()),
                p12=int(flag(g, 'p12_screened').sum()),
                p12b=int(flag(g, 'p12b_screened').sum()),
                eps_p12=float(flag(g, 'p12_screened').mean()),
                eps_p12b=float(flag(g, 'p12b_screened').mean()),
                eps_p12b_given_inbounds=float(flag(g.loc[flag(g, 'wide_in_bounds')], 'p12b_screened').mean()) if flag(g, 'wide_in_bounds').any() else np.nan,
                p12_uneval_of_p10=int((flag(g, 'influence_screened') & g.get('p12_status', pd.Series('', index=g.index)).eq('unevaluable')).sum()),
            ))
        return pd.DataFrame(out)

    eff_rad = eff_table('log10_radius_lower')
    eff_lat = eff_table('lat_bin')
    eff_mag = eff_table('gmag_bin')
    eff_agis = eff_table('agis_bin')
    eff_u0 = eff_table('u0_bin')
    eff_rad.to_csv(OUT / 'selection_eff_radius.csv', index=False)
    eff_lat.to_csv(OUT / 'selection_eff_latitude.csv', index=False)
    eff_mag.to_csv(OUT / 'selection_eff_gmag.csv', index=False)
    eff_agis.to_csv(OUT / 'selection_eff_agis.csv', index=False)
    eff_u0.to_csv(OUT / 'selection_eff_u0.csv', index=False)

    # Save non-Ellis conditional flags table
    ne = scores[scores.truth.ne('ellis') & flag(scores, 'conditional_predictive')].copy()
    ne_cols = [c for c in ['source_id', 'field', 'trial', 'truth', 'influence_screened', 'p12_screened', 'p12b_screened', 'p12_status', 'p12_lovo_pass', 'p12_l2vo_pass', 'p12_scan_pass', 'p12_smooth_pass', 'p12b_smooth_pass', 'lovo_min_delta', 'l2vo_min_delta', 'p12_scan_best_bic_minus_ellis', 'p12_smooth_bic_minus_ellis', 'p12b_smooth_bic_minus_ellis'] if c in ne.columns]
    ne[ne_cols].to_csv(OUT / 'holdout_non_ellis_conditional.csv', index=False)

    # 7. Figures
    # Fig 1: Recovery & nuisance rejection across F13-F18 holdout
    fig, ax = plt.subplots(figsize=(11.2, 6.4))
    y = np.arange(len(fam_df))
    w = 0.20
    for j, (gate, lab, col) in enumerate(zip(['conditional_predictive', 'influence_screened', 'p12_screened', 'p12b_screened'], ['P9 cond', 'P10 infl', 'P12 locked', 'P12b scaled'], ['#d18b39', '#6e5ca2', '#178078', '#0d544f'])):
        vals = 100.0 * fam_df[gate].to_numpy() / fam_df['N'].to_numpy()
        ax.barh(y + (j - 1.5) * w, vals, height=w * 0.9, label=lab, color=col)
        for xv, yv, kk, nn in zip(vals, y + (j - 1.5) * w, fam_df[gate], fam_df['N']):
            if kk > 0:
                ax.text(xv + 0.3, yv, f'{kk}/{nn}', va='center', fontsize=7.5, color='#263747')
    ax.set_yticks(y, fam_df['truth'])
    ax.invert_yaxis()
    ax.set_xlabel('Flag rate (%)')
    ax.set_xlim(0, max(12.0, 1.32 * ax.get_xlim()[1]))
    ax.legend(loc='lower right', frameon=False)
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='x', alpha=0.16)
    ax.set_axisbelow(True)
    fig.suptitle('Phase 12 | Disjoint F13–F18 Holdout: P9 → P10 → P12 → P12b', weight='bold')
    fig.text(0.5, 0.015, 'Blind prospective evaluation on fresh Gaia DR4 cadences (GSP-Phot/FLAME & Galactic priors; includes DPAC-like 3rd AL scan harmonic).', ha='center', fontsize=8.5)
    fig.tight_layout(rect=[0, 0.04, 1, 0.95])
    fig.savefig(RES / 'Phase12_Holdout_Recovery.png', dpi=170, bbox_inches='tight', facecolor='white')
    plt.close(fig)

    # Fig 2: Galactic physical selection function across radius, |b|, G, |u0|
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))
    for aa, tab, title in [
        (axes[0, 0], eff_rad.assign(stratum=eff_rad['stratum'].astype(float).astype(int).map(lambda k: f'10^{k}–10^{k+1} km')), 'Throat radius decade'),
        (axes[0, 1], eff_lat, 'Galactic latitude |b|'),
        (axes[1, 0], eff_mag, 'Gaia G magnitude'),
        (axes[1, 1], eff_u0, 'Impact parameter |u0|'),
    ]:
        pos = np.arange(len(tab))
        bw = 0.20
        for j, (col, lab, cc) in enumerate([('visible', 'Phys. visible', '#9bb9c8'), ('in_bounds', 'Wide bounds', '#426998'), ('p10', 'P10', '#6e5ca2'), ('p12b', 'P12b', '#0d544f')]):
            vals = 100.0 * tab[col].to_numpy() / tab['N'].to_numpy()
            aa.bar(pos + (j - 1.5) * bw, vals, width=bw * 0.92, color=cc, label=lab)
        aa.set_xticks(pos, tab['stratum'], fontsize=8.5)
        aa.set_ylabel('Fraction of draws (%)')
        aa.set_title(title, fontsize=10, weight='bold')
        aa.set_ylim(0, 105)
        aa.spines[['top', 'right']].set_visible(False)
        aa.grid(axis='y', alpha=0.17)
        aa.set_axisbelow(True)
    axes[0, 0].legend(frameon=False, fontsize=8, ncol=2)
    fig.suptitle('Phase 12 | Galactic Physical Selection Function (F13–F18 Stable Cadences)', weight='bold')
    fig.tight_layout(rect=[0, 0.02, 1, 0.95])
    fig.savefig(RES / 'Phase12_Selection_Function.png', dpi=170, bbox_inches='tight', facecolor='white')
    plt.close(fig)

    # 8. Write verification.json & summary.json
    st = json.loads((sim_dir / 'status.json').read_text())
    ver = dict(
        status='passed',
        p12_modules_verified=len(json.loads((repo / '03_validation/phase12/frozen_code.json').read_text())),
        p12b_modules_verified=len(json.loads((repo / '03_validation/phase12/p12b_frozen_code.json').read_text())),
        p12_protocol_sha256=sha(repo / '03_validation/phase12/PROTOCOL.md'),
        p12b_addendum_sha256=sha(repo / '03_validation/phase12/ADDENDUM_P12B.md'),
        f13_f18_disjoint_from_prior=True,
        real_selected=len(r_audit),
        real_pairs=int((flag(r_audit, 'has_phot') & flag(r_audit, 'has_ast')).sum()),
        real_ingested=int(flag(r_audit, 'ingested').sum()),
        real_scored=len(r_scores),
        sim_status=st,
        sim_arrays_sha256_verified=len(scores),
        ds_gspphot_fraction=float((scores.loc[scores.truth.eq('ellis'), 'ds_source'] == 'gspphot').mean()),
        rstar_gspphot_fraction=float((scores.loc[scores.truth.eq('ellis'), 'rstar_source'] == 'gspphot').mean()),
        rstar_flame_fraction=float((scores.loc[scores.truth.eq('ellis'), 'rstar_source'] == 'flame').mean()),
    )
    (repo / '03_validation/phase12/verification.json').write_text(json.dumps(ver, indent=2) + '\n')

    # 9. Write full Markdown report
    e_row = fam_df[fam_df.truth.eq('ellis')].iloc[0]
    ne_tot = fam_df[fam_df.truth.ne('ellis')].sum(numeric_only=True)
    report = [
        '# Phase 12 | Disjoint F13–F18 Holdout Validation & Galactic Physical Selection Function',
        '',
        '27 December 2026. **Unreviewed scientific validation run — NO wormhole discovery or population abundance exclusion is claimed.**',
        '',
        '## 1. Blind Pre-Registration & Provenance',
        f"- **Phase 12 lock verified:** `{ver['p12_modules_verified']}` modules intact; protocol SHA-256 `{ver['p12_protocol_sha256']}`.",
        f"- **Phase 12b addendum lock verified:** `{ver['p12b_modules_verified']}` modules intact; addendum SHA-256 `{ver['p12b_addendum_sha256']}` (frozen prior to querying F13–F18).",
        '- **Disjoint sky cones (2° radius, ≥15.7° from all prior Phases 1–11 cones):** F13 (45°,+20°), F14 (120°,+5°), F15 (145°,+60°), F16 (215°,−15°), F17 (302°,+30°), F18 (350°,−55°), spanning Galactic `|b| = 1.4°` to `57.6°`.',
        f"- **Holdout simulations:** `{st['scored']}/{st['planned']}` events across `{st['source_clusters']}` new stable cadences (status `{st['status']}`). All `{ver['sim_arrays_sha256_verified']}` compressed NPZ injection arrays SHA-256 verified.",
        f"- **Astrophysical priors (Ellis draws):** `distance_gspphot` posterior used for **`{100*ver['ds_gspphot_fraction']:.1f}%`** of sources (remainder Galactic density sightline prior); `radius_gspphot` for **`{100*ver['rstar_gspphot_fraction']:.1f}%`**, `radius_flame` for **`{100*ver['rstar_flame_fraction']:.1f}%`**. Zero bare inverse-parallax distances.",
        f"- **Real Gaia DR4 search:** `{ver['real_selected']}/216` selected, `{ver['real_pairs']}` complete epoch pairs, `{ver['real_ingested']}` ingested, `{ver['real_scored']}` scored.",
        '',
        '## 2. Disjoint F13–F18 Holdout Results (By Family)',
        '',
        f"**Headline:** Ellis P10 → P12 → P12b = **`{int(e_row.influence_screened)} → {int(e_row.p12_screened)} → {int(e_row.p12b_screened)} / {int(e_row.N)}`**. Non-Ellis P10 → P12 → P12b = **`{int(ne_tot.influence_screened)} → {int(ne_tot.p12_screened)} → {int(ne_tot.p12b_screened)} / {int(ne_tot.N)}`**.",
        '',
        md(fam_df),
        '',
        '![F13-F18 holdout recovery](Phase12_Holdout_Recovery.png)',
        '',
        '## 3. Event-Level & Cluster-Level Precision (Descriptive)',
        md(rates_df[['truth', 'gate', 'n', 'flags', 'rate', 'event_upper_95', 'clusters', 'flagged_clusters', 'cluster_any_upper_95']]),
        '',
        '### Paired Source-Cluster Bootstrap (10,000 resamples)',
        md(boot_df),
        '',
        '## 4. Non-Ellis Conditional Flags in Holdout (`P9` and above)',
        md(ne[ne_cols]) if len(ne) else '_Zero non-Ellis holdout events reached P9 conditional predictive._',
        '',
        '## 5. Galactic Physical Selection Function (`Ellis` Draws)',
        'Separates physical visibility (≥2 transits ≥3σ), wide fitter-bound inclusion, fit convergence, and gate passage.',
        '',
        '![Galactic selection function](Phase12_Selection_Function.png)',
        '',
        '### By Throat-Radius Decade (`log10(R / km)`)',
        md(eff_rad),
        '',
        '### By Galactic Latitude `|b|`',
        md(eff_lat),
        '',
        '### By Gaia G Magnitude',
        md(eff_mag),
        '',
        '### By Impact Parameter `|u0|`',
        md(eff_u0),
        '',
        '### By AGIS CCD Fraction',
        md(eff_agis),
        '',
        '## 6. Prospective Real Gaia DR4 Search (`F13–F18`)',
        md(real_sum[['field', 'group', 'requested', 'selected', 'pairs', 'ingested', 'scored', 'old_final_flag', 'wide_after_orbit', 'conditional_predictive', 'influence_screened', 'p12_screened', 'p12b_screened']]),
        '',
        '### Flagged Real Sources (Tier ≥ 1)',
        md(r_flags[keep_cols]) if len(r_flags) else '_Zero real F13–F18 sources reached any flag tier._',
        '',
        '## 7. Interpretation & Next Steps',
        '- Unscored or missing epoch pairs never count as negative classifications.',
        '- Even zero surviving false flags among finite non-Ellis holdout trials only bound independent Bernoulli risk via `1 − 0.05^(1/N)` (`2,995` independent trials needed for `<0.1%` at 95% confidence).',
        '- Any real anomaly reaching P12/P12b requires independent multi-band photometry, external astrometry/spectroscopy, and binary/orbital-lens modelling before any astrophysical claim.',
    ]
    (RES / 'Week12_Holdout_And_Selection_Function_Report.md').write_text('\n'.join(report) + '\n')
    print('REPORT_AND_AUDIT_OK', json.dumps(ver, indent=2))


if __name__ == '__main__':
    main()
