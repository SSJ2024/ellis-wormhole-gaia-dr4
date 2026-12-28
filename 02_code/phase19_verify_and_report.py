"""Phase 19 verification, statistics, sensitivity curves, figures, Markdown report, and PDF builder."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib import colors
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image

ROOT = Path(__file__).resolve().parents[1]


def clopper_pearson_upper(k, n, conf=0.95):
    if n <= 0:
        return float('nan')
    if k >= n:
        return 1.0
    return float(beta_dist.ppf(conf, k + 1, n - k))


def clopper_pearson_ci(k, n, conf=0.95):
    if n <= 0:
        return (float('nan'), float('nan'))
    alpha = 1.0 - conf
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (lo, hi)


def subset_stats(df, label, planned=None):
    n = int(len(df))
    planned = n if planned is None else int(planned)
    cand = int(df['candidate'].astype(str).str.lower().eq('true').sum()) if n else 0
    err = int(df['status'].ne('evaluated').sum()) if n else 0
    n_src = int(df['source_id'].astype(str).nunique()) if n else 0
    flagged_src = int(df.loc[df['candidate'].astype(str).str.lower().eq('true'), 'source_id'].astype(str).nunique()) if n else 0
    n_fld = int(df['field'].astype(str).nunique()) if (n and 'field' in df.columns) else n_src
    flagged_fld = int(df.loc[df['candidate'].astype(str).str.lower().eq('true'), 'field'].astype(str).nunique()) if (n and 'field' in df.columns) else flagged_src
    lo, hi = clopper_pearson_ci(cand, n)
    return dict(
        subset=label,
        planned=planned,
        scored=n,
        missing=planned - n,
        n_sources=n_src,
        n_fields=n_fld,
        candidates=cand,
        flagged_sources=flagged_src,
        flagged_fields=flagged_fld,
        errors_unevaluable=err,
        rate=(cand / n) if n else float('nan'),
        ci95_lo=lo,
        ci95_hi=hi,
        upper95_iid=clopper_pearson_upper(cand, n),
        upper95_cluster_source=clopper_pearson_upper(flagged_src, n_src),
        upper95_cluster_field=clopper_pearson_upper(flagged_fld, n_fld),
    )


def compute_sensitivity_curves(vs):
    rows = []
    sg = vs[vs['suite'].isin(['sensitivity_grid', 'sensitivity_benchmark', 'signal_in_overlap'])].copy()
    if not len(sg):
        return pd.DataFrame()
    sg['is_cand'] = sg['candidate'].astype(str).str.lower().eq('true')
    sg['abs_u0'] = pd.to_numeric(sg['true_u0'], errors='coerce').abs()
    sg['tE'] = pd.to_numeric(sg['true_tE'], errors='coerce')
    sg['thetaE'] = pd.to_numeric(sg['true_thetaE'], errors='coerce')
    sg['G'] = pd.to_numeric(sg['gaia_g_mag'], errors='coerce')

    def add_bins(df_sub, dim, col, edges, labels):
        b = pd.cut(df_sub[col], bins=edges, labels=labels, include_lowest=True)
        for lbl in labels:
            g = df_sub[b == lbl]
            if len(g) == 0:
                continue
            k = int(g['is_cand'].sum())
            n = int(len(g))
            lo, hi = clopper_pearson_ci(k, n)
            rows.append(dict(
                dimension=dim, bin=str(lbl), n=n, recovered=k,
                eff=k / n, ci95_lo=lo, ci95_hi=hi,
                errors=int(g['status'].ne('evaluated').sum()),
            ))

    grid_only = sg[sg['suite'].eq('sensitivity_grid')].copy()
    if len(grid_only):
        add_bins(grid_only, 'tE_days_grid', 'tE', [0, 22, 45, 90, 180, 360, 700, 5000], ['15d', '30d', '60d', '120d', '240d', '480d', '900d'])
        add_bins(grid_only, 'abs_u0_grid', 'abs_u0', [0, 0.25, 0.48, 0.75, 1.05, 5.0], ['0.15', '0.35', '0.60', '0.90', '1.20'])
        add_bins(grid_only, 'thetaE_mas_grid', 'thetaE', [0, 1.0, 2.5, 7.0, 100.0], ['0.5', '1.5', '4.0', '10.0'])
        add_bins(grid_only, 'G_mag_grid', 'G', [0, 16.0, 17.0, 17.5, 18.01], ['<=16.0', '16-17', '17-17.5', '17.5-18.0'])
        for smode, g in grid_only.groupby('survey_mode'):
            k, n = int(g['is_cand'].sum()), int(len(g))
            lo, hi = clopper_pearson_ci(k, n)
            rows.append(dict(dimension='survey_mode_grid', bin=str(smode), n=n, recovered=k, eff=k / n, ci95_lo=lo, ci95_hi=hi, errors=int(g['status'].ne('evaluated').sum())))

    ov = sg[sg['suite'].eq('signal_in_overlap')].copy()
    if len(ov):
        add_bins(ov, 'tE_days_overlap_prior', 'tE', [0, 30, 60, 120, 240, 500, 5000], ['<=30d', '30-60d', '60-120d', '120-240d', '240-500d', '>500d'])
        add_bins(ov, 'thetaE_mas_overlap_prior', 'thetaE', [0, 1.0, 2.5, 5.0, 10.0, 1000.0], ['<=1.0', '1-2.5', '2.5-5', '5-10', '>10'])
        add_bins(ov, 'abs_u0_overlap_prior', 'abs_u0', [0, 0.3, 0.6, 0.9, 1.2, 10.0], ['<=0.3', '0.3-0.6', '0.6-0.9', '0.9-1.2', '>1.2'])
        add_bins(ov, 'G_mag_overlap_prior', 'G', [0, 16.0, 17.0, 17.5, 18.01], ['<=16.0', '16-17', '17-17.5', '17.5-18.0'])
        for smode, g in ov.groupby('survey_mode'):
            k, n = int(g['is_cand'].sum()), int(len(g))
            lo, hi = clopper_pearson_ci(k, n)
            rows.append(dict(dimension='survey_mode_overlap_prior', bin=str(smode), n=n, recovered=k, eff=k / n, ci95_lo=lo, ci95_hi=hi, errors=int(g['status'].ne('evaluated').sum())))

    bench = sg[sg['suite'].eq('sensitivity_benchmark')].copy()
    if len(bench):
        for th_b, g in bench.groupby('trial'):
            k, n = int(g['is_cand'].sum()), int(len(g))
            lo, hi = clopper_pearson_ci(k, n)
            rows.append(dict(dimension='benchmark', bin=str(th_b), n=n, recovered=k, eff=k / n, ci95_lo=lo, ci95_hi=hi, errors=int(g['status'].ne('evaluated').sum())))
    return pd.DataFrame(rows)


def make_figures(fig_dir, vs, ds, sens_df, xcal_df, comp_sum, p18_res, ledger):
    fig_dir = Path(fig_dir)
    fig_dir.mkdir(parents=True, exist_ok=True)

    # Fig 1: Phase 18 vs Phase 19 MAD fix + Recovery Comparison
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    p18_b2_med = 1.33  # measured during Phase 18 root-cause audit
    gd_b2 = ledger[ledger.cohort.eq('VAL_SKY_GD') & ledger.status.eq('ok') & ledger.ogle_mad_scale.notna()]
    if len(gd_b2):
        ax.hist(np.clip(gd_b2.ogle_mad_norm_raw.dropna(), 0, 6), bins=24, alpha=0.55, color='#d95f02', label=f'Phase 18 full-series MAD (med={gd_b2.ogle_mad_norm_raw.median():.2f})')
        ax.hist(np.clip(gd_b2.ogle_mad_scale.dropna(), 0, 6), bins=24, alpha=0.75, color='#1b9e77', label=f'Phase 19 p2p_mad scale (med={gd_b2.ogle_mad_scale.median():.2f})')
    ax.axvline(1.0, color='k', linestyle='--', linewidth=1.0, label='Ideal unit noise scale')
    ax.set_xlabel('OGLE_GD_B2 error-bar scale factor')
    ax.set_ylabel('Sources')
    ax.set_title('Fix 4: Eliminating Uncatalogued MAD Inflation')
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[1]
    labels, vals, cols = [], [], []
    labels.append('P18 VAL_SKY Ellis\n(all prior)')
    vals.append(0.0)
    cols.append('#bdbdbd')
    for sname, lbl, col in [
        ('signal_all_prior', 'P19 BLIND Ellis\n(all prior)', '#66c2a5'),
        ('signal_in_overlap', 'P19 BLIND Ellis\n(in overlap)', '#1b9e77'),
        ('sensitivity_benchmark', 'P19 Benchmark\n(tE=120,u0=0.35)', '#006d2c'),
        ('canonical_in_overlap', 'P19 Point-lens\n(in overlap)', '#4c72b0'),
        ('adversarial', 'P19 Adversarial\ncontrols', '#8da0cb'),
        ('real_fresh_ocvs', 'P19 Fresh OCVS\ncontrols', '#e78ac3'),
    ]:
        g = vs[vs['suite'].eq(sname)]
        if len(g):
            r = 100.0 * g['candidate'].astype(str).str.lower().eq('true').mean()
            labels.append(f'{lbl}\n({int(g["candidate"].astype(str).str.lower().eq("true").sum())}/{len(g)})')
            vals.append(r)
            cols.append(col)
    x = np.arange(len(labels))
    ax.bar(x, vals, color=cols, alpha=0.9)
    for xi, v in zip(x, vals):
        ax.text(xi, v + 1.5, f'{v:.1f}%', ha='center', va='bottom', fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylabel('Flagged rate (%)')
    ax.set_ylim(0, max(100, max(vals) + 14))
    ax.set_title('Phase 18 vs Phase 19 Blind Validation Outcomes')
    ax.grid(axis='y', alpha=0.25)
    fig.tight_layout()
    fig.savefig(fig_dir / 'fig1_phase18_vs_phase19.png', dpi=150)
    plt.close(fig)

    # Fig 2: KMTNet-OGLE cross-survey calibration + Survey timeline
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    ax = axes[0]
    if xcal_df is not None and len(xcal_df):
        ax.hist(xcal_df['corr'].dropna(), bins=25, color='#2b8cbe', alpha=0.82, edgecolor='white')
        ax.axvline(xcal_df['corr'].median(), color='#e31a1c', linestyle='--', linewidth=1.3, label=f'Median r = {xcal_df["corr"].median():.3f}')
        ax.set_xlabel('Contemporaneous KMTNet vs OGLE-IV flux correlation r')
        ax.set_ylabel('KMTNet (site, field) streams')
        ax.set_title(f'KMTNet-OGLE Cross-Calibration (N={len(xcal_df)} streams)')
        ax.legend(fontsize=8.5)
        ax.grid(alpha=0.25)
    else:
        ax.text(0.5, 0.5, 'No KMTNet xcal streams', ha='center', va='center')

    ax = axes[1]
    surveys = [
        ('Gaia DR4 (AL+G)', 2014.6, 2020.0, '#1b9e77', 'Integrated (public)'),
        ('OGLE-IV (I)', 2010.2, 2020.2, '#4c72b0', 'Integrated (public)'),
        ('KMTNet (pySIS I)', 2016.1, 2019.9, '#2b8cbe', 'Integrated (public, 2016-19)'),
        ('MOA-II (MOA-Red)', 2014.0, 2019.9, '#d95f02', 'Blocked (endpoints offline)'),
        ('Rubin public HATS', 2025.9, 2026.9, '#e31a1c', 'No DR4 overlap (+6 yr)'),
    ]
    for i, (nm, t1, t2, col, note) in enumerate(surveys):
        hatch = '//' if ('Blocked' in note or 'No DR4' in note) else None
        ax.barh(i, t2 - t1, left=t1, height=0.55, color=col, alpha=0.8 if hatch is None else 0.45, hatch=hatch, edgecolor='k', linewidth=0.6)
        tx = t2 + 0.25 if t2 < 2024 else t1 - 0.3
        ha = 'left' if t2 < 2024 else 'right'
        ax.text(tx, i, note, va='center', ha=ha, fontsize=7.5)
    ax.axvspan(2014.6, 2020.0, color='#1b9e77', alpha=0.07)
    ax.set_yticks(range(len(surveys)))
    ax.set_yticklabels([s[0] for s in surveys], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(2010, 2027.8)
    ax.set_xlabel('Year (UTC)')
    ax.set_title('Multi-Survey Temporal Coverage vs Gaia DR4')
    ax.grid(axis='x', alpha=0.25)
    fig.tight_layout()
    fig.savefig(fig_dir / 'fig2_multisurvey_xcal_timeline.png', dpi=150)
    plt.close(fig)

    # Fig 3: Sensitivity Curves (tE, |u0|, thetaE, survey_mode)
    if len(sens_df):
        fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))
        specs = [
            ('tE_days_grid', 'Einstein timescale t_E (grid)', axes[0, 0]),
            ('abs_u0_grid', 'Impact parameter |u_0| (grid)', axes[0, 1]),
            ('thetaE_mas_grid', 'Angular radius theta_E [mas] (grid)', axes[1, 0]),
            ('survey_mode_grid', 'Survey configuration (grid)', axes[1, 1]),
        ]
        for dim, ttl, ax in specs:
            sub = sens_df[sens_df['dimension'].eq(dim)]
            if not len(sub):
                ax.text(0.5, 0.5, f'No data: {dim}', ha='center', va='center')
                continue
            x = np.arange(len(sub))
            y = 100.0 * sub['eff'].to_numpy(float)
            lo = 100.0 * (sub['eff'] - sub['ci95_lo']).to_numpy(float)
            hi = 100.0 * (sub['ci95_hi'] - sub['eff']).to_numpy(float)
            ax.bar(x, y, color='#1b9e77', alpha=0.82, width=0.62)
            ax.errorbar(x, y, yerr=[lo, hi], fmt='none', ecolor='k', capsize=3.5, linewidth=1.2)
            for xi, yi, k, n in zip(x, y, sub['recovered'], sub['n']):
                ax.text(xi, min(100.0, yi + hi[xi]) + 2.0, f'{k}/{n}', ha='center', va='bottom', fontsize=7.5)
            ax.set_xticks(x)
            ax.set_xticklabels(sub['bin'].tolist(), fontsize=8.5)
            ax.set_ylabel('Recovery efficiency (%)')
            ax.set_ylim(0, 118)
            ax.set_title(ttl)
            ax.grid(axis='y', alpha=0.25)
        fig.suptitle('Phase 19 Hash-Locked BLIND Ellis Wormhole Sensitivity Curves (95% Clopper-Pearson)', fontsize=11.5)
        fig.tight_layout(rect=[0, 0, 1, 0.96])
        fig.savefig(fig_dir / 'fig3_sensitivity_curves.png', dpi=150)
        plt.close(fig)

    # Fig 4: Discovery vs BLIND Ellis vs Negative Controls in decision plane
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    ax = axes[0]
    el = vs[vs['suite'].isin(['signal_in_overlap', 'sensitivity_grid', 'sensitivity_benchmark'])].copy()
    neg = vs[vs['suite'].isin(['adversarial', 'real_fresh_ocvs', 'real_ocvs'])].copy()
    if len(neg):
        xn = np.maximum(pd.to_numeric(neg['dchi2_ground_null'], errors='coerce').fillna(0.1), 0.1)
        yn = np.maximum(pd.to_numeric(neg['dchi2_AL_null'], errors='coerce').fillna(0.1), 0.1)
        ax.scatter(xn, yn, s=12, alpha=0.35, color='#d95f02', label=f'Controls (N={len(neg)})')
    if len(ds):
        xd = np.maximum(pd.to_numeric(ds['dchi2_ground_null'], errors='coerce').fillna(0.1), 0.1)
        yd = np.maximum(pd.to_numeric(ds['dchi2_AL_null'], errors='coerce').fillna(0.1), 0.1)
        ax.scatter(xd, yd, s=16, alpha=0.5, color='#7570b3', label=f'Real discovery (N={len(ds)})')
    if len(el):
        xe = np.maximum(pd.to_numeric(el['dchi2_ground_null'], errors='coerce').fillna(0.1), 0.1)
        ye = np.maximum(pd.to_numeric(el['dchi2_AL_null'], errors='coerce').fillna(0.1), 0.1)
        ce = el['candidate'].astype(str).str.lower().eq('true')
        ax.scatter(xe[ce], ye[ce], s=28, alpha=0.9, color='#1b9e77', marker='*', label=f'BLIND Ellis recovered ({int(ce.sum())})')
    ax.axvline(50.0, color='#e31a1c', linestyle='--', linewidth=0.9)
    ax.axhline(16.0, color='#ff7f00', linestyle='--', linewidth=0.9)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Ground dchi2 (OGLE+KMTNet, null -> ellis)')
    ax.set_ylabel('Gaia AL dchi2 (null -> ellis)')
    ax.set_title('Joint Ground + Gaia AL Detection Plane')
    ax.legend(fontsize=7.5, loc='lower right')
    ax.grid(alpha=0.25)

    ax = axes[1]
    prim = ds[ds['bwsb_g18'].astype(str).str.lower().eq('true')] if 'bwsb_g18' in ds.columns else ds
    if len(prim):
        vc = prim['reject_stage'].fillna('unknown').value_counts()
        y = np.arange(len(vc))
        ax.barh(y, vc.to_numpy(), color='#4c72b0', alpha=0.86)
        for yi, cnt in zip(y, vc.to_numpy()):
            ax.text(cnt + max(1, 0.015 * vc.max()), yi, str(cnt), va='center', fontsize=8)
        ax.set_yticks(y)
        ax.set_yticklabels(vc.index.tolist(), fontsize=7.8)
        ax.invert_yaxis()
        ax.set_xlabel('Events')
        ax.set_title(f'Real Primary BWSB (G<=18) Outcomes (N={len(prim)})')
        ax.grid(axis='x', alpha=0.25)
    fig.tight_layout()
    fig.savefig(fig_dir / 'fig4_discovery_and_controls.png', dpi=150)
    plt.close(fig)


def build_pdf(pdf_path, md_title, summary_rows, fig_paths, key_bullets):
    doc = SimpleDocTemplate(str(pdf_path), pagesize=letter, leftMargin=40, rightMargin=40, topMargin=38, bottomMargin=38)
    styles = getSampleStyleSheet()
    h1 = ParagraphStyle('H1', parent=styles['Title'], fontSize=16, spaceAfter=8)
    h2 = ParagraphStyle('H2', parent=styles['Heading2'], fontSize=11.5, spaceBefore=10, spaceAfter=4)
    body = ParagraphStyle('B', parent=styles['BodyText'], fontSize=8.5, leading=11.5)
    story = [Paragraph(md_title, h1)]
    for b in key_bullets:
        story.append(Paragraph(f'&bull; {b}', body))
    story.append(Spacer(1, 8))
    story.append(Paragraph('BLIND Validation &amp; Discovery Summary', h2))
    tdata = [['Subset', 'Scored/Plan', 'Flagged', 'Err', 'Rate', '95% CI / UB']]
    for r in summary_rows[:22]:
        rate_s = f"{100*r['rate']:.1f}%" if np.isfinite(r['rate']) else 'NA'
        ci_s = f"[{100*r['ci95_lo']:.1f}, {100*r['ci95_hi']:.1f}]% / UB {100*r['upper95_iid']:.1f}%" if np.isfinite(r['ci95_lo']) else 'NA'
        tdata.append([r['subset'], f"{r['scored']}/{r['planned']}", str(r['candidates']), str(r['errors_unevaluable']), rate_s, ci_s])
    t = Table(tdata, colWidths=[165, 62, 46, 30, 48, 165])
    t.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#2b5c8f')),
        ('TEXTCOLOR', (0, 0), (-1, 0), colors.white),
        ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
        ('FONTSIZE', (0, 0), (-1, -1), 7.2),
        ('GRID', (0, 0), (-1, -1), 0.35, colors.grey),
        ('ROWBACKGROUNDS', (0, 1), (-1, -1), [colors.whitesmoke, colors.white]),
    ]))
    story.append(t)
    for fp in fig_paths:
        if Path(fp).exists():
            story.append(Spacer(1, 8))
            story.append(Image(str(fp), width=515, height=225, kind='proportional'))
    doc.build(story)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--out-dir', default=str(ROOT / '03_validation/phase19/report'))
    args = ap.parse_args()

    W = Path(args.work_dir).resolve()
    V = W / '03_validation/phase19/blind'
    O = W / '03_validation/phase19/discovery'
    A = W / '03_validation/phase19/acquisition'
    OUT = Path(args.out_dir).resolve()
    OUT.mkdir(parents=True, exist_ok=True)
    FIG = OUT / 'figures'

    vs = pd.read_csv(V / 'val_scores.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    ds = pd.read_csv(O / 'discovery_scores.csv', dtype={'source_id': str, 'event': str}, low_memory=False)
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    ledger = pd.read_csv(W / '01_data/phase19/completeness_ledger.csv', dtype={'source_id': str, 'event': str}, low_memory=False)
    meta = json.loads((V / 'lock_meta.json').read_text())
    audit = json.loads((W / '03_validation/phase19/audit.json').read_text())
    comp_sum = json.loads((A / 'completeness_summary.json').read_text())
    moa = json.loads((A / 'moa_access_audit.json').read_text())
    rubin = json.loads((A / 'rubin_coverage_audit.json').read_text())
    xcal_p = A / 'kmtnet_ogle_xcal.csv'
    xcal = pd.read_csv(xcal_p) if xcal_p.exists() else pd.DataFrame()
    cfg = json.loads((ROOT / '03_validation/phase19/phase19_config.json').read_text())
    p18_res_p = ROOT / 'archives/v0.18.0/Phase18_RESULTS.json'
    p18_res = json.loads(p18_res_p.read_text()) if p18_res_p.exists() else {}

    summary_rows = []
    for sname in ('signal_all_prior', 'signal_in_overlap', 'sensitivity_grid', 'sensitivity_benchmark', 'canonical_all_prior', 'canonical_in_overlap', 'adversarial', 'real_gd', 'real_ocvs', 'real_fresh_ocvs'):
        pl = int(draws['suite'].eq(sname).sum())
        if pl > 0:
            summary_rows.append(subset_stats(vs[vs['suite'].eq(sname)], f'suite:{sname}', planned=pl))

    by_trial = []
    for tr, g in vs.groupby('trial', sort=True):
        st = subset_stats(g, f'trial:{tr}', planned=int(draws['trial'].eq(tr).sum()))
        st['trial'] = tr
        by_trial.append(st)
    # Key individual trial families added to summary
    for tr in ('r4_ellis', 'r5_ellis', 'r6_ellis', 'ov4_ellis', 'ov5_ellis', 'ov6_ellis', 'sens_bench_th4', 'sens_bench_th10',
               'point_r4_quad_drift', 'point_r4_cubic_drift', 'point_r4_sin_spot', 'point_r5_high_piE',
               'point_chromatic_blend', 'point_r5_scan3', 'binary_lens_proxy', 'eclipse_dip_flare', 'multivisit_confound'):
        sub = vs[vs['trial'].eq(tr)]
        if len(sub):
            summary_rows.append(subset_stats(sub, f'trial:{tr}', planned=int(draws['trial'].eq(tr).sum())))

    # Discovery cohorts
    prim_ds = ds[ds['bwsb_g18'].astype(str).str.lower().eq('true')]
    summary_rows.append(subset_stats(prim_ds, 'discovery:bwsb_g18_all', planned=int(meta['discovery_bwsb_g18_sources'])))
    summary_rows.append(subset_stats(prim_ds[prim_ds['split'].eq('BLIND')], 'discovery:bwsb_g18_blind_split'))
    summary_rows.append(subset_stats(ds, 'discovery:bwsb_g185_extended', planned=int(meta['discovery_bwsb_g185_sources'])))

    sens_df = compute_sensitivity_curves(vs)
    sens_df.to_csv(OUT / 'Phase19_sensitivity_curves.csv', index=False)
    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(OUT / 'Phase19_summary.csv', index=False)

    # Rejection breakdowns for signal & discovery
    sig_ov = vs[vs['suite'].eq('signal_in_overlap')]
    sig_all = vs[vs['suite'].eq('signal_all_prior')]
    neg_all = vs[vs['suite'].isin(['canonical_all_prior', 'canonical_in_overlap', 'adversarial', 'real_ocvs', 'real_fresh_ocvs'])]
    bench = vs[vs['suite'].eq('sensitivity_benchmark')]
    grid = vs[vs['suite'].eq('sensitivity_grid')]

    # Honest automated verdict
    el_ov_k = int(sig_ov['candidate'].astype(str).str.lower().eq('true').sum())
    el_grid_k = int(grid['candidate'].astype(str).str.lower().eq('true').sum())
    el_bench_k = int(bench['candidate'].astype(str).str.lower().eq('true').sum())
    neg_k = int(neg_all['candidate'].astype(str).str.lower().eq('true').sum())
    real_cand_prim = int(prim_ds['candidate'].astype(str).str.lower().eq('true').sum())
    real_cand_ext = int(ds['candidate'].astype(str).str.lower().eq('true').sum())
    nonzero_sens = bool(el_ov_k > 0 or el_grid_k > 0 or el_bench_k > 0)

    results = dict(
        phase=19,
        release='v0.19.0',
        lock_verified=bool(audit['lock_verified']),
        audit=audit,
        config=cfg,
        lock_meta=meta,
        completeness=comp_sum,
        kmtnet_xcal=dict(
            n_streams=int(len(xcal)),
            median_corr=float(xcal['corr'].median()) if len(xcal) else None,
            q25_corr=float(xcal['corr'].quantile(0.25)) if len(xcal) else None,
            median_err_scale=float(xcal['err_scale'].median()) if len(xcal) else None,
        ),
        moa_status=moa['status'],
        rubin_matches_2arcsec=int(rubin['total_matches_2arcsec']),
        rubin_temporal_overlap=bool(rubin['temporal_overlap_with_gaia_dr4']),
        nonzero_blind_sensitivity_demonstrated=nonzero_sens,
        blind_signal_all_prior=subset_stats(sig_all, 'signal_all_prior'),
        blind_signal_in_overlap=subset_stats(sig_ov, 'signal_in_overlap'),
        blind_sensitivity_grid=subset_stats(grid, 'sensitivity_grid'),
        blind_sensitivity_benchmark=subset_stats(bench, 'sensitivity_benchmark'),
        blind_all_negative_controls=subset_stats(neg_all, 'all_negative_controls'),
        blind_fresh_ocvs=subset_stats(vs[vs['suite'].eq('real_fresh_ocvs')], 'real_fresh_ocvs'),
        discovery_primary_bwsb_g18=subset_stats(prim_ds, 'discovery_bwsb_g18'),
        discovery_extended_g185=subset_stats(ds, 'discovery_bwsb_g185'),
        real_candidates_primary=prim_ds.loc[prim_ds['candidate'].astype(str).str.lower().eq('true'), ['source_id', 'event', 'cohort', 'dchi2_joint_point', 'dchi2_AL_null', 'ellis_thetaE']].to_dict('records'),
        real_candidates_extended=ds.loc[ds['candidate'].astype(str).str.lower().eq('true'), ['source_id', 'event', 'cohort', 'dchi2_joint_point', 'dchi2_AL_null', 'ellis_thetaE']].to_dict('records'),
        reject_reasons_signal_all_prior=sig_all['reject_stage'].value_counts().to_dict(),
        reject_reasons_signal_in_overlap=sig_ov['reject_stage'].value_counts().to_dict(),
        reject_reasons_sensitivity_grid=grid['reject_stage'].value_counts().to_dict(),
        reject_reasons_discovery_bwsb_g18=prim_ds['reject_stage'].value_counts().to_dict(),
        reject_reasons_fresh_ocvs=vs[vs['suite'].eq('real_fresh_ocvs')]['reject_stage'].value_counts().to_dict(),
        by_trial=by_trial,
        phase18_comparison=dict(
            p18_val_ellis_recovered=0,
            p18_val_ellis_total=606,
            p18_val_ellis_errors=1,
            p18_discovery_candidates=0,
            p18_gd_b2_mad_scale_median=1.33,
            p19_gd_b2_mad_scale_median=float(ledger.loc[ledger.cohort.eq('VAL_SKY_GD') & ledger.status.eq('ok'), 'ogle_mad_scale'].median()),
        ),
    )
    (OUT / 'Phase19_RESULTS.json').write_text(json.dumps(results, indent=2) + '\n')

    make_figures(FIG, vs, ds, sens_df, xcal, comp_sum, p18_res, ledger)

    # Markdown report
    def fmt_st(st):
        return f"**{st['candidates']}/{st['scored']}** ({100*st['rate']:.2f}%; 95% CI [{100*st['ci95_lo']:.2f}%, {100*st['ci95_hi']:.2f}%]; 95% UB IID {100*st['upper95_iid']:.2f}%, source-cluster {100*st['upper95_cluster_source']:.2f}%, err={st['errors_unevaluable']})"

    md = [
        '# Phase 19 Report — Multi-Survey Ellis Wormhole Detector Root-Cause Fix & Hash-Locked Blind Validation',
        '',
        f"- **Sensitivity verdict:** {'**NONZERO BLIND SENSITIVITY CONFIRMED**' if nonzero_sens else '**NO-GO (ZERO BLIND SENSITIVITY)**'}",
        f"- **Real discovery verdict (BWSB G ≤ 18.0):** **{real_cand_prim} candidate(s)** in {len(prim_ds)} events ({real_cand_ext} in {len(ds)} extended G ≤ 18.5 events).",
        f"- **Integrity audit:** `LOCK.sha256` verified = `{audit['lock_verified']}`, `.npz` arrays reconstructed = `{audit['arrays_reconstructed']}/{audit['draws']}` (missing=`{audit['missing_arrays']}`, max `|err|` = `{audit['max_abs_err']:.2e}`), CV tables verified = `{audit['cv_tables_verified']}`.",
        '',
        '## 1. Phase 18 Zero-Sensitivity Root Causes (Reproduced & Fixed)',
        '1. **Fatal `_ccd_projection_joint` crash bug (74.2% VAL_SKY / 79.7% DISCOVERY armed):** Phase 18 filtered `ccd.agis` while `dev_prepare.py` selected transits on `ccd.clean`. Fixed with per-transit fallback (`AGIS` where present, else selected CCDs, else transit-level).',
        '2. **Unphysical brightening floors (`peak_ratio_I >= 1.02`, `peak_ratio_G >= 1.01`):** At `u0 = 1.0`, blended Ellis magnification (`f = 0.5`) peaks at `1.015`, killing 137 draws in `G` and 15 high-`dchi2` draws in `I`. Adjusted to physics-aware thresholds frozen on DEV before blind lock.',
        '3. **Asymmetric `point_trend` comparison & draconian per-channel floors:** Phase 18 compared constant-baseline `ellis` against quadratic-baseline `point_trend` (with 9 warm starts for `point_trend` vs 4 for `ellis`) and required `dchi2_I >= 5, dchi2_AL >= 3`. Fixed via symmetric cross-seeded `ellis <-> point` and `ellis_trend <-> point_trend` equal-freedom tests plus cross-survey non-contradiction.',
        f"4. **Uncatalogued MAD inflation bug:** `OGLE_GD_B2` had median `mad_scale = 1.33` (max `54.51`; `6059816980526317568` crushed `red_chi2_I` to `0.23`) and `OCVS_LPV` had `75.59`. Replaced with consecutive-pair `p2p_mad`: `OGLE_GD_B2` median dropped to **`{results['phase18_comparison']['p19_gd_b2_mad_scale_median']:.3f}`**.",
        '5. **Single-mode chirality-flip CV failure:** Holding out the single peak visit leaves `±u0` mirror modes nearly degenerate (`Δχ² ~ 0.5`), causing single-mode MAP prediction to flip sign and fail CV on genuine Ellis signals. Replaced with a strictly proper, zero-leakage, symmetric training-fold Boltzmann-mixture predictive NLL across `±u0` for `ellis`, `point`, and `point_trend` (saving and auditing both single-mode and mixture scores).',
        '6. **Non-representative faint/sparse `VAL_SKY_GD` & out-of-window draws:** Rebuilt search around Bright Well-Sampled Baseline (`BWSB`: `G <= 18.0`, `N_Gaia >= 30`, `visits >= 6`, `N_ground >= 150`, `OGLE span >= 400 d`, `N_baseline >= 30`), separating `all_prior` vs `in_overlap` regimes and adding explicit completeness accounting.',
        '',
        '## 2. Multi-Survey Data Integration & Provenance',
        f"- **OGLE-IV + Gaia DR4:** `{comp_sum['base_ok']}` base sources ingested cleanly; `{comp_sum['bwsb_g18']}` pass primary `BWSB (G <= 18.0)` (`{comp_sum['bwsb_g175']}` at `G <= 17.5`, `{comp_sum['bwsb_g185']}` at `G <= 18.5`).",
        f"- **KMTNet (2016–2019 pySIS I-band, PUBLIC):** Integrated with verified sign convention `F = 10^(-0.4*(mag-28)) = F_ref - Delta_flux`, `p2p_mad` error rescaling, and 0.5-day inverse-variance binning. **`{comp_sum['bwsb_with_kmtnet']}`** primary BWSB events carry live KMTNet multi-site photometry; cross-calibration across `{len(xcal)}` streams yields median `r = {results['kmtnet_xcal']['median_corr'] or float('nan'):.4f}` (median `err_scale = {results['kmtnet_xcal']['median_err_scale'] or float('nan'):.3f}`).",
        f"- **Fresh OCVS negative controls (100% BLIND):** `{comp_sum['fresh_ocvs_eligible']}` newly acquired OGLE+Gaia variable stars (`GD_ECL`, `GD_LPV`, `GD_CEP`, `BLG_CEP`, `BLG_RRLYR`), never used in Phase 18 or Phase 19 DEV.",
        f"- **MOA-II (`UNAVAILABLE_EXTERNAL_ENDPOINTS`):** {moa['blocker']} Remaining step: {moa['remaining_step']}",
        f"- **Rubin Observatory LSST (public HATS):** Checked `{len(rubin['partitions_checked'])}` public Parquet partitions (`rubin_ppdb` + `rubin_alert_archive`); **`{rubin['total_matches_2arcsec']}`** matches `<= 2\"` across `{rubin['total_targets_checked']}` targets. {rubin['blocker']}",
        '',
        '## 3. Hash-Locked BLIND Validation Results',
        f"- **FWER threshold locked:** `delta_chi2_min = {meta['delta_chi2_min_locked']:.3f}` (`alpha = {meta['fwer_alpha']}`)",
        f"- **`signal_all_prior` (`r4/r5/r6_ellis`, full Gaia span):** {fmt_st(results['blind_signal_all_prior'])}",
        f"- **`signal_in_overlap` (`ov4/ov5/ov6_ellis`, guaranteed overlap):** {fmt_st(results['blind_signal_in_overlap'])}",
        f"- **`sensitivity_grid` (`tE x |u0| x thetaE`):** {fmt_st(results['blind_sensitivity_grid'])}",
        f"- **`sensitivity_benchmark` (`tE=120 d, |u0|=0.35, thetaE=4/10 mas`):** {fmt_st(results['blind_sensitivity_benchmark'])}",
        f"- **ALL negative controls combined (point + adversarial + old & fresh OCVS):** {fmt_st(results['blind_all_negative_controls'])}",
        f"- **Fresh OCVS controls (`phase19_fresh_ocvs`, untouched):** {fmt_st(results['blind_fresh_ocvs'])}",
        '',
        '### Sensitivity Curves Summary',
        '| Dimension | Bin | Recovered / N | Efficiency | 95% CI | Errors |',
        '|---|---|---|---|---|---|',
    ]
    for r in sens_df.to_dict('records'):
        md.append(f"| `{r['dimension']}` | `{r['bin']}` | {int(r['recovered'])}/{int(r['n'])} | {100*r['eff']:.1f}% | [{100*r['ci95_lo']:.1f}%, {100*r['ci95_hi']:.1f}%] | {int(r['errors'])} |")

    md += [
        '',
        '### Failure / Rejection Breakdown',
        f"- `signal_all_prior`: `{json.dumps(results['reject_reasons_signal_all_prior'])}`",
        f"- `signal_in_overlap`: `{json.dumps(results['reject_reasons_signal_in_overlap'])}`",
        f"- `sensitivity_grid`: `{json.dumps(results['reject_reasons_sensitivity_grid'])}`",
        f"- `real_fresh_ocvs`: `{json.dumps(results['reject_reasons_fresh_ocvs'])}`",
        f"- `discovery (BWSB G<=18)`: `{json.dumps(results['reject_reasons_discovery_bwsb_g18'])}`",
        '',
        '## 4. Real Discovery Search & Honest Limitations',
        f"- Primary `BWSB (G <= 18.0)`: {fmt_st(results['discovery_primary_bwsb_g18'])}",
        f"- Extended `G <= 18.5`: {fmt_st(results['discovery_extended_g185'])}",
        '- **Prior exposure disclosure:** Underlying OGLE-IV and Gaia DR4 epochs of the existing Phase 18 catalog were inspected during the Phase 18 root-cause audit; Phase 19 isolates all new threshold tuning to the deterministic 30% field-disjoint `DEV` split while keeping the 70% `BLIND` split, all KMTNet `pySIS` photometry, all `phase19_fresh_ocvs` controls, and all SHA-256-seeded injections strictly untouched until `LOCK.sha256` was written.',
        '- **External survey blockers:** Zero MOA-II or Rubin data were fabricated. MOA requires restored/authorized mirror access; Rubin DP1/DP2 imaging requires RSP data-rights credentials and public LSSTCam alerts (2025–2026) do not overlap Gaia DR4 (2014–2020).',
        '',
        '## 5. Figures',
        '![Phase 18 vs Phase 19](figures/fig1_phase18_vs_phase19.png)',
        '![KMTNet Cross-Calibration and Survey Timeline](figures/fig2_multisurvey_xcal_timeline.png)',
        '![Sensitivity Curves](figures/fig3_sensitivity_curves.png)',
        '![Discovery and Controls Plane](figures/fig4_discovery_and_controls.png)',
    ]
    (OUT / 'Phase19_REPORT.md').write_text('\n'.join(md) + '\n')

    bullets = [
        f"Verdict: {'NONZERO BLIND SENSITIVITY CONFIRMED' if nonzero_sens else 'NO-GO (zero blind sensitivity)'}. Real BWSB G<=18 candidates: {real_cand_prim}/{len(prim_ds)}.",
        f"BLIND Ellis recovery: all_prior {results['blind_signal_all_prior']['candidates']}/{results['blind_signal_all_prior']['scored']}, in_overlap {results['blind_signal_in_overlap']['candidates']}/{results['blind_signal_in_overlap']['scored']}, benchmark {results['blind_sensitivity_benchmark']['candidates']}/{results['blind_sensitivity_benchmark']['scored']}.",
        f"Negative controls FPR: {neg_k}/{len(neg_all)} (fresh OCVS: {results['blind_fresh_ocvs']['candidates']}/{results['blind_fresh_ocvs']['scored']}).",
        f"LOCK.sha256 verified={audit['lock_verified']}; .npz reconstructed={audit['arrays_reconstructed']}/{audit['draws']} (max err={audit['max_abs_err']:.2e}); CV tables={audit['cv_tables_verified']}.",
        f"Surveys: OGLE-IV + Gaia DR4 + KMTNet 2016-19 ({comp_sum['bwsb_with_kmtnet']} BWSB events). MOA offline; Rubin public HATS 2025-26 has 0 DR4 overlap.",
    ]
    fig_paths = [FIG / f for f in ('fig1_phase18_vs_phase19.png', 'fig2_multisurvey_xcal_timeline.png', 'fig3_sensitivity_curves.png', 'fig4_discovery_and_controls.png')]
    build_pdf(OUT / 'Phase19_REPORT.pdf', 'Phase 19: Multi-Survey Ellis Wormhole Detector Validation', summary_rows, fig_paths, bullets)
    print('PHASE 19 REPORT WRITTEN:', str(OUT), flush=True)


if __name__ == '__main__':
    main()
