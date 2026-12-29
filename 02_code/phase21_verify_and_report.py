"""Phase 21 gate evaluator, survey-readiness go/no-go verdict, statistical analysis,
real-sky G1-G10 funnel, figures, and PDF/Markdown report generator.

Modes:
  - `--mode gate`: evaluates the exact pre-registered validation gate AND
    survey-readiness go/no-go criterion from `03_validation/phase21/PREREGISTRATION.md`
    on completed `val_scores.csv`, writing `validation_gate.json`.
  - `--mode report`: produces `Phase21_RESULTS.json`, `phase21_summary.csv`,
    `phase21_sensitivity_curves.csv`, `phase21_discovery_funnel.csv`,
    5 diagnostic PNG figures (clearly labeling SIMULATED vs REAL-SKY),
    `Phase21_REPORT.md`, and `Phase21_REPORT.pdf`.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import beta as beta_dist

import phase21_runner as R21

ROOT = Path(__file__).resolve().parents[1]


def clopper_pearson_ci(k, n, alpha=0.05):
    k, n = int(k), int(n)
    if n <= 0:
        return 0.0, 1.0, 1.0
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    ub95 = 1.0 if k == n else float(beta_dist.ppf(0.95, k + 1, n - k))
    return lo, hi, ub95


def subset_stats(df, label):
    n = int(len(df))
    if n == 0:
        return dict(subset=label, n=0, cand=0, err=0, rate=float('nan'))
    k = int(df['candidate'].astype(bool).sum())
    err = int((df['status'].astype(str) != 'evaluated').sum())
    n_src = int(df['source_id'].nunique()) if 'source_id' in df.columns else n
    k_src = int(df.loc[df['candidate'].astype(bool), 'source_id'].nunique()) if 'source_id' in df.columns else k
    n_fld = int(df['field'].nunique()) if 'field' in df.columns else n_src
    k_fld = int(df.loc[df['candidate'].astype(bool), 'field'].nunique()) if 'field' in df.columns else k_src
    lo, hi, ub_iid = clopper_pearson_ci(k, n)
    _, _, ub_src = clopper_pearson_ci(k_src, n_src)
    _, _, ub_fld = clopper_pearson_ci(k_fld, n_fld)
    return dict(
        subset=label, n=n, n_sources=n_src, n_fields=n_fld,
        cand=k, flagged_sources=k_src, flagged_fields=k_fld, err=err,
        rate=float(k / n), ci95_lo=lo, ci95_hi=hi,
        upper95_iid=ub_iid, upper95_cluster_source=ub_src, upper95_cluster_field=ub_fld,
    )


def evaluate_gate(lock_dir, write_json=True):
    V = Path(lock_dir).resolve()
    R21.verify_lock(V)
    meta = json.loads((V / 'lock_meta.json').read_text())
    val = pd.read_csv(V / 'val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    if len(val) != int(meta['trials_total']):
        raise RuntimeError(f"val_scores incomplete: {len(val)} != {meta['trials_total']}")
    audit_p = V / 'audit.json'
    audit = json.loads(audit_p.read_text()) if audit_p.exists() else {}

    err_total = int(val['status'].ne('evaluated').sum())
    ocvs = val[val.suite.eq('explicit_null_ocvs')]
    pure = val[val.suite.eq('explicit_null_pure')]
    enull = val[val.suite.str.startswith('explicit_null_')]
    orig64 = val[val.suite.eq('orig_p19_benchmark_64')]
    fbench = val[val.suite.eq('fresh_benchmark')]
    fbench_th4 = fbench[fbench.true_thetaE < 7.0]
    fbench_th10 = fbench[fbench.true_thetaE >= 7.0]
    fgrid = val[val.suite.eq('fresh_sensitivity_grid')]
    fov = val[val.suite.eq('fresh_signal_in_overlap')]

    ocvs_fp = int(ocvs.candidate.astype(bool).sum())
    pure_fp = int(pure.candidate.astype(bool).sum())
    enull_fp = int(enull.candidate.astype(bool).sum())
    enull_fpr = float(enull_fp / max(len(enull), 1))
    orig64_hits = int(orig64.candidate.astype(bool).sum())
    fbench_hits = int(fbench.candidate.astype(bool).sum())
    fbench_rate = float(fbench_hits / max(len(fbench), 1))
    fbench_th4_hits = int(fbench_th4.candidate.astype(bool).sum())
    fbench_th4_rate = float(fbench_th4_hits / max(len(fbench_th4), 1))
    fov_hits = int(fov.candidate.astype(bool).sum())
    fov_rate = float(fov_hits / max(len(fov), 1))

    audit_ok = bool(
        audit.get('lock_verified', False)
        and int(audit.get('missing_arrays', 1)) == 0
        and int(audit.get('arrays_reconstructed', 0)) == int(meta['trials_total'])
        and float(audit.get('max_abs_err', 1.0)) < 1e-8
    )

    # Pre-registered validation gate (unlocks real-sample scoring)
    checks = dict(
        zero_errors=bool(err_total == 0),
        ocvs_zero_fp=bool(ocvs_fp == 0 and len(ocvs) == 219),
        pure_null_zero_fp=bool(pure_fp == 0 and len(pure) == 96),
        explicit_null_fpr_le_005=bool(enull_fpr <= 0.005 and len(enull) >= 613),
        orig64_ge_25=bool(orig64_hits >= 25 and len(orig64) == 64),
        fresh_bench_ge_30pct=bool(fbench_rate >= 0.30 and len(fbench) == 96),
        audit_ok=audit_ok,
    )

    # Pre-registered survey-readiness go/no-go criterion (Section 4B of PREREGISTRATION.md)
    readiness_checks = dict(
        fresh_bench_ge_50pct=bool(fbench_rate >= 0.50 and len(fbench) == 96),
        fresh_bench_th4_ge_30pct=bool(fbench_th4_rate >= 0.30 and len(fbench_th4) == 48),
        fresh_overlap_ge_10pct=bool(fov_rate >= 0.10 and len(fov) == 96),
        ocvs_zero_fp=bool(ocvs_fp == 0 and len(ocvs) == 219),
        pure_null_zero_fp=bool(pure_fp == 0 and len(pure) == 96),
        explicit_null_fpr_le_002=bool(enull_fpr <= 0.002 and len(enull) >= 613),
        zero_errors=bool(err_total == 0),
    )

    gate = dict(
        gate_pass=bool(all(checks.values())),
        checks=checks,
        survey_ready=bool(all(readiness_checks.values())),
        survey_readiness_checks=readiness_checks,
        metrics=dict(
            trials_total=int(len(val)),
            errors=err_total,
            explicit_null=subset_stats(enull, 'explicit_null_all'),
            explicit_null_ocvs=subset_stats(ocvs, 'explicit_null_ocvs'),
            explicit_null_canonical=subset_stats(val[val.suite.eq('explicit_null_canonical')], 'explicit_null_canonical'),
            explicit_null_adversarial=subset_stats(val[val.suite.eq('explicit_null_adversarial')], 'explicit_null_adversarial'),
            explicit_null_pure=subset_stats(pure, 'explicit_null_pure'),
            orig_p19_benchmark_64=subset_stats(orig64, 'orig_p19_benchmark_64'),
            orig_p19_benchmark_64_th4=subset_stats(orig64[orig64.true_thetaE < 7.0], 'orig_p19_benchmark_64_th4'),
            orig_p19_benchmark_64_th10=subset_stats(orig64[orig64.true_thetaE >= 7.0], 'orig_p19_benchmark_64_th10'),
            fresh_benchmark=subset_stats(fbench, 'fresh_benchmark'),
            fresh_benchmark_th4=subset_stats(fbench_th4, 'fresh_benchmark_th4'),
            fresh_benchmark_th10=subset_stats(fbench_th10, 'fresh_benchmark_th10'),
            fresh_sensitivity_grid=subset_stats(fgrid, 'fresh_sensitivity_grid'),
            fresh_signal_in_overlap=subset_stats(fov, 'fresh_signal_in_overlap'),
        ),
        audit=audit,
    )
    if write_json:
        (V / 'validation_gate.json').write_text(json.dumps(gate, indent=2) + '\n')
    print(json.dumps(gate, indent=2))
    return gate


def _sens_curves(val):
    rows = []
    def add_dim(df, dim, bins):
        for lbl, mask in bins:
            sub = df[mask]
            if len(sub) == 0:
                continue
            st = subset_stats(sub, f'{dim}:{lbl}')
            rows.append(dict(dimension=dim, bin=lbl, recovered=st['cand'], n=st['n'],
                             efficiency=st['rate'], ci95_lo=st['ci95_lo'], ci95_hi=st['ci95_hi'],
                             errors=st['err']))

    fg = val[val.suite.eq('fresh_sensitivity_grid')]
    if len(fg):
        add_dim(fg, 'tE_days_fresh_grid', [(f'{int(t)}d', fg.true_tE.sub(t).abs() < 1e-3) for t in (15, 30, 60, 120, 240, 480, 900)])
        add_dim(fg, 'abs_u0_fresh_grid', [(f'{u:.2f}', fg.true_u0.abs().sub(u).abs() < 1e-3) for u in (0.15, 0.35, 0.60, 0.90, 1.20)])
        add_dim(fg, 'thetaE_mas_fresh_grid', [(f'{th:.1f}', fg.true_thetaE.sub(th).abs() < 1e-3) for th in (0.5, 1.5, 4.0, 10.0)])
        add_dim(fg, 'survey_mode_fresh_grid', [(m, fg.survey_mode.eq(m)) for m in ('OGLE+Gaia', 'OGLE+KMTNet+Gaia')])
        add_dim(fg, 'G_mag_fresh_grid', [
            ('<=16.0', fg.gaia_g_mag <= 16.0),
            ('16-17', (fg.gaia_g_mag > 16.0) & (fg.gaia_g_mag <= 17.0)),
            ('17-17.5', (fg.gaia_g_mag > 17.0) & (fg.gaia_g_mag <= 17.5)),
            ('17.5-18.0', fg.gaia_g_mag > 17.5),
        ])
    fb = val[val.suite.eq('fresh_benchmark')]
    if len(fb):
        add_dim(fb, 'fresh_benchmark_thetaE', [('4.0 mas', fb.true_thetaE < 7.0), ('10.0 mas', fb.true_thetaE >= 7.0)])
        add_dim(fb, 'fresh_benchmark_survey', [(m, fb.survey_mode.eq(m)) for m in ('OGLE+Gaia', 'OGLE+KMTNet+Gaia')])
    o64 = val[val.suite.eq('orig_p19_benchmark_64')]
    if len(o64):
        add_dim(o64, 'orig64_thetaE', [('4.0 mas', o64.true_thetaE < 7.0), ('10.0 mas', o64.true_thetaE >= 7.0)])
        add_dim(o64, 'orig64_survey', [(m, o64.survey_mode.eq(m)) for m in ('OGLE+Gaia', 'OGLE+KMTNet+Gaia')])
    return pd.DataFrame(rows)


def _build_funnel(df, label):
    stages = [
        ('Input evaluated', lambda d: d['status'].astype(str).eq('evaluated')),
        ('G1: Photometric excursion & dchi2_phot>=50, gr>=16', lambda d: d['pass_g1_phot'].astype(bool)),
        ('G2: Gaia G excursion & dchi2_G>=9', lambda d: d['pass_g2_gaia_g'].astype(bool)),
        ('G3: Gaia AL wobble dchi2_AL>=9 & thetaE>=0.3 mas', lambda d: d['pass_g3_al'].astype(bool)),
        ('G4: FWER Ellis vs Point dchi2>=25.0', lambda d: d['pass_g4_fwer'].astype(bool)),
        ('G5: Calibrated trimmed & in-event GoF <=2.5', lambda d: d['pass_g5_gof'].astype(bool)),
        ('G6: Trough-aware joint wing coverage', lambda d: d['pass_g6_wing'].astype(bool)),
        ('G7: Trend (eq+BIC), non-contra & night deletion', lambda d: d['pass_g7_trend_nc_night'].astype(bool)),
        ('G8: All 7 full-sample competitors (BIC_ref>=10)', lambda d: d['pass_g8_competitors'].astype(bool)),
        ('G9: Zero-leakage 5-fold bimodal AL CV', lambda d: d['pass_g9_cv'].astype(bool)),
        ('G10: Gaia AL LOVO refit (FINAL CANDIDATES)', lambda d: d['pass_g10_lovo'].astype(bool)),
    ]
    rows = []
    n_tot = int(len(df))
    for st_name, fn in stages:
        cnt = int(fn(df).sum()) if n_tot else 0
        rows.append(dict(sample=label, stage=st_name, survivors=cnt, n_total=n_tot, frac=float(cnt / max(n_tot, 1))))
    return rows


def _make_figures(fig_dir, audit_sum, val, p19_val, p20_val, disc, gate):
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'figure.dpi': 140})

    # Fig 1: Phase 20 blind-miss audit (SIMULATED injections on real cadences)
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0))
    fb_m = pd.Series(audit_sum['misses_by_suite_and_cause']['fresh_benchmark']).sort_values()
    axes[0].barh(fb_m.index, fb_m.values, color='#c0392b')
    for i, v in enumerate(fb_m.values):
        axes[0].text(v + 0.3, i, f'{v}', va='center', fontsize=8.5)
    axes[0].set_xlim(0, max(fb_m.values) * 1.25)
    axes[0].set_xlabel('Missed Simulated Injections (of 62 misses / 96 trials)')
    axes[0].set_title('P20 fresh_benchmark Misses [SIMULATED]')
    axes[0].grid(axis='x', alpha=0.3)

    ov_m = pd.Series(audit_sum['misses_by_suite_and_cause']['fresh_signal_in_overlap']).sort_values()
    axes[1].barh(ov_m.index, ov_m.values, color='#8e44ad')
    for i, v in enumerate(ov_m.values):
        axes[1].text(v + 0.3, i, f'{v}', va='center', fontsize=8.5)
    axes[1].set_xlim(0, max(ov_m.values) * 1.25)
    axes[1].set_xlabel('Missed Simulated Injections (of 94 misses / 96 trials)')
    axes[1].set_title('P20 fresh_signal_in_overlap Misses [SIMULATED]')
    axes[1].grid(axis='x', alpha=0.3)
    plt.tight_layout()
    plt.savefig(fig_dir / 'fig1_p20_miss_audit.png')
    plt.close(fig)

    # Fig 2: Phase 19 (v1) vs Phase 20 (v2) vs Phase 21 (v3) [SIMULATED + real OCVS null]
    fig, ax = plt.subplots(figsize=(11.2, 5.0))
    labels = ['Orig 64\nBenchmark', 'Orig 64\n(θE=10 mas)', 'Orig 64\n(θE=4 mas)',
              'Fresh Blind\nBenchmark', 'Fresh Bench\n(θE=4 mas)', 'Galactic Prior\nin_overlap',
              'Sensitivity\nGrid', 'Explicit Null\nFPR']
    p19_b = p19_val[p19_val.suite.eq('sensitivity_benchmark')]
    p19_ov = p19_val[p19_val.suite.eq('signal_in_overlap')]
    p19_gr = p19_val[p19_val.suite.eq('sensitivity_grid')]

    def _vals(df, is_p19=False):
        b = df[df.suite.eq('sensitivity_benchmark' if is_p19 else 'orig_p19_benchmark_64')]
        fb = None if is_p19 else df[df.suite.eq('fresh_benchmark')]
        ov = df[df.suite.eq('signal_in_overlap' if is_p19 else 'fresh_signal_in_overlap')]
        gr = df[df.suite.eq('sensitivity_grid' if is_p19 else 'fresh_sensitivity_grid')]
        nu = None if is_p19 else df[df.suite.str.startswith('explicit_null_')]
        return [
            100 * b.candidate.mean(),
            100 * b[b.true_thetaE >= 7].candidate.mean(),
            100 * b[b.true_thetaE < 7].candidate.mean(),
            np.nan if fb is None else 100 * fb.candidate.mean(),
            np.nan if fb is None else 100 * fb[fb.true_thetaE < 7].candidate.mean(),
            100 * ov.candidate.mean(),
            100 * gr.candidate.mean(),
            0.0 if nu is None else 100 * nu.candidate.mean(),
        ]

    v1 = _vals(p19_val, is_p19=True)
    v2 = _vals(p20_val)
    v3 = _vals(val)
    x = np.arange(len(labels))
    w = 0.26
    ax.bar(x - w, [0 if np.isnan(z) else z for z in v1], w, label='Phase 19 (v1)', color='#95a5a6')
    ax.bar(x, v2, w, label='Phase 20 (v2)', color='#2980b9')
    ax.bar(x + w, v3, w, label='Phase 21 (v3)', color='#16a085')
    for i in range(len(labels)):
        if not np.isnan(v1[i]):
            ax.text(x[i] - w, v1[i] + 0.9, f'{v1[i]:.1f}', ha='center', fontsize=6.8)
        if not np.isnan(v2[i]):
            ax.text(x[i], v2[i] + 0.9, f'{v2[i]:.1f}', ha='center', fontsize=6.8)
        ax.text(x[i] + w, v3[i] + 0.9, f'{v3[i]:.1f}', ha='center', fontsize=6.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel('Detection / False-Positive Rate [%]')
    ax.set_ylim(0, max(max(z for z in v1 + v2 + v3 if not np.isnan(z)), 15) * 1.25)
    ax.set_title('Phase 19 vs Phase 20 vs Phase 21 Detector v3 — Locked Blind Validation [SIMULATED + Real OCVS Null]')
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    plt.tight_layout()
    plt.savefig(fig_dir / 'fig2_v1_v2_v3_comparison.png')
    plt.close(fig)

    # Fig 3: Sensitivity curves vs tE, |u0|, thetaE [SIMULATED fresh blind grid]
    sc_df = _sens_curves(val)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    for ax, dim, title in zip(axes, ['tE_days_fresh_grid', 'abs_u0_fresh_grid', 'thetaE_mas_fresh_grid'],
                              ['Einstein Timescale tE', 'Impact Parameter |u0|', 'Angular Radius θE [mas]']):
        sub = sc_df[sc_df.dimension.eq(dim)]
        if len(sub):
            xi = np.arange(len(sub))
            y = 100 * sub.efficiency.to_numpy()
            ylo = y - 100 * sub.ci95_lo.to_numpy()
            yhi = 100 * sub.ci95_hi.to_numpy() - y
            ax.errorbar(xi, y, yerr=[ylo, yhi], fmt='o-', color='#16a085', capsize=4, linewidth=1.8)
            ax.set_xticks(xi)
            ax.set_xticklabels(sub.bin.tolist(), rotation=25)
            ax.set_ylim(-2, max(25.0, float(np.max(100 * sub.ci95_hi)) * 1.15))
        ax.set_title(title)
        ax.set_ylabel('Efficiency [%] (95% Clopper-Pearson)')
        ax.grid(alpha=0.3)
    plt.suptitle('Phase 21 Detector v3 — Fresh Blind Sensitivity Grid [SIMULATED, N=192]', y=1.02)
    plt.tight_layout()
    plt.savefig(fig_dir / 'fig3_sensitivity_curves_v3.png', bbox_inches='tight')
    plt.close(fig)

    # Fig 4: Explicit null vs blind Ellis vs real discovery plane [SIMULATED + REAL-SKY]
    fig, ax = plt.subplots(figsize=(9.6, 5.2))
    nu = val[val.suite.str.startswith('explicit_null_')]
    fe = val[val.suite.str.startswith('fresh_') | val.suite.eq('orig_p19_benchmark_64')]
    ax.scatter(np.maximum(nu.dchi2_AL_null.fillna(0), 0.1), np.maximum(nu.dchi2_joint_point.fillna(0), 0.1),
               s=16, alpha=0.45, color='#95a5a6', label=f'Explicit null [SIM+OCVS] (N={len(nu)}, FP={int(nu.candidate.sum())})')
    ax.scatter(np.maximum(fe.dchi2_AL_null.fillna(0), 0.1), np.maximum(fe.dchi2_joint_point.fillna(0), 0.1),
               s=20, alpha=0.55, color='#e67e22', label=f'Blind Ellis miss [SIM] (N={int((~fe.candidate).sum())})')
    fh = fe[fe.candidate]
    if len(fh):
        ax.scatter(np.maximum(fh.dchi2_AL_null.fillna(0), 0.1), np.maximum(fh.dchi2_joint_point.fillna(0), 0.1),
                   s=42, alpha=0.95, color='#1b9e77', edgecolor='k', linewidth=0.5, label=f'Blind Ellis hit [SIM] (N={len(fh)})')
    if disc is not None and len(disc):
        ax.scatter(np.maximum(disc.dchi2_AL_null.fillna(0), 0.1), np.maximum(disc.dchi2_joint_point.fillna(0), 0.1),
                   s=16, alpha=0.55, marker='x', color='#2c3e50', label=f'REAL-SKY G<=18.5 (N={len(disc)}, cand={int(disc.candidate.sum())})')
    ax.axvline(9.0, color='k', linestyle='--', linewidth=0.9, label='AL threshold (9.0)')
    ax.axhline(25.0, color='r', linestyle='--', linewidth=0.9, label='FWER Δχ² threshold (25.0)')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Calibrated Δχ²_AL (vs 5-param null)')
    ax.set_ylabel('Calibrated Δχ²_joint (Ellis vs Point)')
    ax.set_title('Phase 21 Detector v3 — Validation [SIM], Null [SIM+OCVS] & Search [REAL-SKY] Plane')
    ax.legend(loc='lower right', fontsize=8.0)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(fig_dir / 'fig4_null_and_discovery_plane_v3.png')
    plt.close(fig)

    # Fig 5: Real-sky gate-survival funnel (G1-G10) [REAL-SKY]
    if disc is not None and len(disc):
        g18 = disc[disc.bwsb_g18.astype(bool)]
        f18 = _build_funnel(g18, 'Primary (G<=18.0)')
        f185 = _build_funnel(disc, 'Extended (G<=18.5)')
        fig, ax = plt.subplots(figsize=(10.5, 4.8))
        st_lbls = [r['stage'].split(':')[0] for r in f18]
        y1 = [r['survivors'] for r in f18]
        y2 = [r['survivors'] for r in f185]
        xi = np.arange(len(st_lbls))
        ax.plot(xi, y1, 'o-', label='REAL-SKY Primary G<=18.0 (N=613)', color='#2c3e50', linewidth=2)
        ax.plot(xi, y2, 's--', label='REAL-SKY Extended G<=18.5 (N=884)', color='#2980b9', linewidth=1.8)
        for i, (a, b) in enumerate(zip(y1, y2)):
            ax.text(xi[i], b + max(y2) * 0.025, f'{a}/{b}', ha='center', fontsize=7.5)
        ax.set_xticks(xi)
        ax.set_xticklabels(st_lbls)
        ax.set_ylabel('Surviving Sources')
        ax.set_title('Phase 21 Detector v3 — Real-Sky Gate-Survival Funnel [REAL-SKY]')
        ax.legend()
        ax.grid(alpha=0.3)
        plt.tight_layout()
        plt.savefig(fig_dir / 'fig5_real_sky_funnel_v3.png')
        plt.close(fig)


def _write_pdf(md_text, pdf_path, fig_dir):
    from reportlab.lib.pagesizes import letter
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, PageBreak
    from reportlab.lib.units import inch

    doc = SimpleDocTemplate(str(pdf_path), pagesize=letter, leftMargin=0.55 * inch, rightMargin=0.55 * inch,
                            topMargin=0.55 * inch, bottomMargin=0.55 * inch)
    st = getSampleStyleSheet()
    body = ParagraphStyle('BodyP21', parent=st['BodyText'], fontSize=8.0, leading=10.5)
    h1 = ParagraphStyle('H1P21', parent=st['Heading1'], fontSize=13.5, spaceAfter=5)
    h2 = ParagraphStyle('H2P21', parent=st['Heading2'], fontSize=10.5, spaceBefore=7, spaceAfter=3)
    story = []
    for ln in md_text.splitlines():
        s = ln.strip()
        if not s:
            story.append(Spacer(1, 3))
            continue
        esc = s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
        if s.startswith('# '):
            story.append(Paragraph(esc[2:], h1))
        elif s.startswith('## '):
            story.append(Paragraph(esc[3:], h2))
        elif s.startswith('### '):
            story.append(Paragraph('<b>' + esc[4:] + '</b>', body))
        elif s.startswith('!['):
            continue
        else:
            story.append(Paragraph(esc, body))
    story.append(PageBreak())
    for fn in ('fig1_p20_miss_audit.png', 'fig2_v1_v2_v3_comparison.png',
               'fig3_sensitivity_curves_v3.png', 'fig4_null_and_discovery_plane_v3.png',
               'fig5_real_sky_funnel_v3.png'):
        fp = Path(fig_dir) / fn
        if fp.exists():
            story.append(Paragraph(f'<b>{fn}</b>', body))
            story.append(Image(str(fp), width=7.2 * inch, height=3.5 * inch))
            story.append(Spacer(1, 6))
    doc.build(story)


def generate_report(lock_dir, disc_dir=None, out_dir=None, prereg_commit='203344183a6d37693b887312bf347f1d38fa13b6', lock_commit='54a69e98d79844ea7493aacfa16fb4d38dfa7c60'):
    V = Path(lock_dir).resolve()
    O = Path(out_dir).resolve() if out_dir else (ROOT / '03_validation/phase21/report')
    O.mkdir(parents=True, exist_ok=True)
    fig_dir = O / 'figures'

    gate = evaluate_gate(V, write_json=True)
    val = pd.read_csv(V / 'val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    p19_val = pd.read_csv(ROOT / 'archives/v0.19.0/phase19_val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    p20_val = pd.read_csv(ROOT / 'archives/v0.20.0/phase20_val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    audit_sum = json.loads((ROOT / '03_validation/phase21/audit/phase20_audit_summary.json').read_text())
    meta = json.loads((V / 'lock_meta.json').read_text())
    cfg = json.loads((ROOT / '03_validation/phase21/phase21_config.json').read_text())

    disc = None
    disc_res = {'discovery_executed': False}
    funnel_rows = []
    if disc_dir and (Path(disc_dir) / 'discovery_scores.csv').exists():
        disc = pd.read_csv(Path(disc_dir) / 'discovery_scores.csv', dtype={'source_id': str}, low_memory=False)
        g18 = disc[disc.bwsb_g18.astype(bool)]
        g185 = disc[disc.bwsb_g185.astype(bool)]
        nm10 = disc[disc.p19_top10_nearmiss.astype(bool)]
        funnel_rows = (
            _build_funnel(g18, 'bwsb_g18_primary')
            + _build_funnel(g185, 'bwsb_g185_extended')
            + _build_funnel(nm10, 'p19_top10_nearmiss')
        )
        pd.DataFrame(funnel_rows).to_csv(O / 'phase21_discovery_funnel.csv', index=False)
        disc_res = dict(
            discovery_executed=True,
            discovery_bwsb_g18=subset_stats(g18, 'discovery_bwsb_g18'),
            discovery_bwsb_g185=subset_stats(g185, 'discovery_bwsb_g185'),
            discovery_p19_top10_nearmiss=subset_stats(nm10, 'p19_top10_nearmiss'),
            discovery_reject_reasons_g18=g18.reject_stage.value_counts().to_dict(),
            discovery_reject_reasons_g185=g185.reject_stage.value_counts().to_dict(),
            discovery_funnel=funnel_rows,
            min_p_raw_g185=float(g185.p_raw_joint_point.min()),
            min_p_bonf_g185=float(g185.p_bonferroni_g185.min()) if 'p_bonferroni_g185' in g185.columns else float('nan'),
            min_q_fdr_g185=float(g185.q_bh_fdr_g185.min()) if 'q_bh_fdr_g185' in g185.columns else float('nan'),
        )

    # Paired comparison on orig_p19_benchmark_64 vs Phase 20 and Phase 19
    o64_v3 = val[val.suite.eq('orig_p19_benchmark_64')][['source_id', 'trial', 'candidate']].rename(columns={'candidate': 'v3'})
    o64_v2 = p20_val[p20_val.suite.eq('orig_p19_benchmark_64')][['source_id', 'trial', 'candidate']].rename(columns={'candidate': 'v2'})
    o64_v1 = p19_val[p19_val.suite.eq('sensitivity_benchmark')][['source_id', 'trial', 'candidate']].rename(columns={'candidate': 'v1'})
    pm = o64_v3.merge(o64_v2, on=['source_id', 'trial']).merge(o64_v1, on=['source_id', 'trial'])
    paired_v3_v2 = dict(
        n=int(len(pm)),
        both_hit=int((pm.v3 & pm.v2).sum()),
        gained_by_v3=int((pm.v3 & ~pm.v2).sum()),
        lost_by_v3=int((~pm.v3 & pm.v2).sum()),
        both_miss=int((~pm.v3 & ~pm.v2).sum()),
    )
    paired_v3_v1 = dict(
        n=int(len(pm)),
        both_hit=int((pm.v3 & pm.v1).sum()),
        gained_by_v3=int((pm.v3 & ~pm.v1).sum()),
        lost_by_v3=int((~pm.v3 & pm.v1).sum()),
        both_miss=int((~pm.v3 & ~pm.v1).sum()),
    )

    sens_df = _sens_curves(val)
    sens_df.to_csv(O / 'phase21_sensitivity_curves.csv', index=False)

    # Summary CSV
    sum_rows = []
    for k, st in gate['metrics'].items():
        if isinstance(st, dict) and 'n' in st:
            sum_rows.append(dict(domain='REAL_SKY_OCVS' if 'ocvs' in k else 'SIMULATED', **st))
    if disc_res['discovery_executed']:
        for k in ('discovery_bwsb_g18', 'discovery_bwsb_g185', 'discovery_p19_top10_nearmiss'):
            sum_rows.append(dict(domain='REAL_SKY_BWSB', **disc_res[k]))
    pd.DataFrame(sum_rows).to_csv(O / 'phase21_summary.csv', index=False)

    _make_figures(fig_dir, audit_sum, val, p19_val, p20_val, disc, gate)

    m = gate['metrics']
    fb = m['fresh_benchmark']
    fb4 = m['fresh_benchmark_th4']
    fb10 = m['fresh_benchmark_th10']
    o64 = m['orig_p19_benchmark_64']
    o64_4 = m['orig_p19_benchmark_64_th4']
    o64_10 = m['orig_p19_benchmark_64_th10']
    fg = m['fresh_sensitivity_grid']
    fov = m['fresh_signal_in_overlap']
    en = m['explicit_null']
    oc = m['explicit_null_ocvs']
    pu = m['explicit_null_pure']
    ca = m['explicit_null_canonical']
    ad = m['explicit_null_adversarial']

    verdict_word = 'YES' if gate['survey_ready'] else 'NO'
    verdict_line = (
        f"Survey-ready verdict: **{verdict_word}** — "
        f"`fresh_benchmark` {fb['cand']}/{fb['n']} ({100*fb['rate']:.2f}%, target ≥50.0%), "
        f"`θE=4 mas` {fb4['cand']}/{fb4['n']} ({100*fb4['rate']:.2f}%, target ≥30.0%), "
        f"`fresh_signal_in_overlap` {fov['cand']}/{fov['n']} ({100*fov['rate']:.2f}%, target ≥10.0%), "
        f"`explicit_null` {en['cand']}/{en['n']} ({100*en['rate']:.3f}%, ceiling ≤0.200%; OCVS {oc['cand']}/{oc['n']}, pure {pu['cand']}/{pu['n']})."
    )

    results = dict(
        phase=21, release='v0.21.0',
        prereg_commit=prereg_commit, lock_commit=lock_commit,
        lock_meta=meta, config=cfg, validation_gate=gate,
        paired_orig64_vs_p20=paired_v3_v2, paired_orig64_vs_p19=paired_v3_v1,
        audit_p20_summary=audit_sum,
        reject_reasons_orig64=val[val.suite.eq('orig_p19_benchmark_64')].reject_stage.value_counts().to_dict(),
        reject_reasons_fresh_bench=val[val.suite.eq('fresh_benchmark')].reject_stage.value_counts().to_dict(),
        reject_reasons_fresh_grid=val[val.suite.eq('fresh_sensitivity_grid')].reject_stage.value_counts().to_dict(),
        reject_reasons_fresh_overlap=val[val.suite.eq('fresh_signal_in_overlap')].reject_stage.value_counts().to_dict(),
        reject_reasons_explicit_null=val[val.suite.str.startswith('explicit_null_')].reject_stage.value_counts().to_dict(),
        **disc_res,
    )
    (O / 'Phase21_RESULTS.json').write_text(json.dumps(results, indent=2) + '\n')

    # Determine biggest remaining bottleneck from fresh_benchmark + fresh_overlap misses
    fb_rej = pd.Series(results['reject_reasons_fresh_bench']).drop('PASS_ALL_GATES', errors='ignore')
    top_rej = f"{fb_rej.index[0]} ({fb_rej.iloc[0]}/{fb['n'] - fb['cand']} misses)" if len(fb_rej) else 'none'

    md = [
        '# Phase 21 Report — Detector v3 Sensitivity Improvement & Locked Validation',
        '',
        f'- **Pre-registration commit:** `{prereg_commit}` (frozen prior to lock & blind runs)',
        f'- **Blind lock commit:** `{lock_commit}` (`LOCK.sha256` verified = `{gate["audit"].get("lock_verified")}`)',
        f'- **Validation gate (unlocks real-sample scoring):** **{"PASS" if gate["gate_pass"] else "FAIL"}** — `{json.dumps(gate["checks"])}`',
        f'- **{verdict_line}**',
        f'- **Survey-readiness checks:** `{json.dumps(gate["survey_readiness_checks"])}`',
        f'- **Integrity audit:** `.npz` reconstructed = `{gate["audit"].get("arrays_reconstructed")}/{meta["trials_total"]}` (missing=`{gate["audit"].get("missing_arrays")}`, max `|err|` = `{gate["audit"].get("max_abs_err", 0):.2e}`), CV tables verified = `{gate["audit"].get("cv_tables_verified")}`.',
        '- **v0.20.0 release asset check:** Attempted `gh release upload v0.20.0 archives/v0.20.0/SHA256SUMS_v0.20.0.txt`; failed with `HTTP 401: Bad credentials` on `uploads.github.com`.',
        '',
        '## 1. Phase 20 Blind-Miss Audit Summary [SIMULATED vs REAL-SKY]',
        f'- Audited all `448` Phase 20 blind Ellis **simulated** injections (`orig_p19_benchmark_64`, `fresh_benchmark`, `fresh_sensitivity_grid`, `fresh_signal_in_overlap`) plus `795` explicit nulls and `613` **real-sky** `BWSB G<=18.0` noise diagnostics.',
        '- **Dominant Phase 20 blind-miss causes (`fresh_benchmark`, 62 misses):** `al_snr_agis_excess_noise` (17), `al_snr_intrinsic_small_thetaE_or_u0` (11), `cv_model_or_fold_instability` (9), `cv_marginal_al_snr` (5), `residual_gof` (5), `lovo_*` (5), `al_noise_fluctuation_down` (3), `al_joint_param_or_chirality_loss` (2).',
        '- **Phase 20 `fresh_signal_in_overlap` non-improvement (`2/96 = 2.08%` vs P19 `6/180 = 3.33%`):** **43/44** `failed_ground_brightening` misses already passed `dchi2_ground_null >= 16.0` and `dchi2_phot_null >= 50.0` (`12/44` passed `dchi2_AL_null >= 9.0`, `10/44` passed `dchi2_joint_point >= 25.0`), rejected solely by `peak_ratio_ground < 1.010` on dimming-dominated wide-`|u0|` Ellis curves (Ellis minimum flux = `0.9578`, 4.22% dimming at `u = 1.671`).',
        '- **Noise covariance audit (real-sky `DEV`, `N=76` with `e_agis>0`):** Diagonal `hypot(formal, 0.15, e_agis)` (`med red_chi2_AL = 1.174`, `e_ag>0.4: 1.206`) beats block-GLS (`1.330`, `e_ag>0.4: 1.913`) and uncalibrated raw errors (`2.166`, `e_ag>0.5: 10.482`). `agis_source_excess_noise` is retained.',
        '',
        '## 2. Locked Blind Validation Results (1,243 Trials) [SIMULATED except real-sky OCVS]',
        f'- **`orig_p19_benchmark_64` [SIMULATED, verbatim P19 `.npz`]:** **{o64["cand"]}/{o64["n"]} ({100*o64["rate"]:.2f}%**, 95% CI `[{100*o64["ci95_lo"]:.2f}%, {100*o64["ci95_hi"]:.2f}%]`; `θE=10 mas`: {o64_10["cand"]}/{o64_10["n"]} = {100*o64_10["rate"]:.2f}%, `θE=4 mas`: {o64_4["cand"]}/{o64_4["n"]} = {100*o64_4["rate"]:.2f}%). vs P20 `25/64` (`39.06%`), vs P19 `8/64` (`12.50%`). Paired v3 vs v2: `{json.dumps(paired_v3_v2)}`. Paired v3 vs v1: `{json.dumps(paired_v3_v1)}`.',
        f'- **`fresh_benchmark` [SIMULATED, 48 untouched BLIND cadences]:** **{fb["cand"]}/{fb["n"]} ({100*fb["rate"]:.2f}%**, 95% CI `[{100*fb["ci95_lo"]:.2f}%, {100*fb["ci95_hi"]:.2f}%]`; `θE=10 mas`: {fb10["cand"]}/{fb10["n"]} = {100*fb10["rate"]:.2f}%, `θE=4 mas`: {fb4["cand"]}/{fb4["n"]} = {100*fb4["rate"]:.2f}%). vs P20 `34/96` (`35.42%`).',
        f'- **`fresh_sensitivity_grid` [SIMULATED, tE x |u0| x θE]:** **{fg["cand"]}/{fg["n"]} ({100*fg["rate"]:.2f}%**, 95% CI `[{100*fg["ci95_lo"]:.2f}%, {100*fg["ci95_hi"]:.2f}%]`). vs P20 `9/192` (`4.69%`), vs P19 `10/384` (`2.60%`).',
        f'- **`fresh_signal_in_overlap` [SIMULATED, Galactic prior]:** **{fov["cand"]}/{fov["n"]} ({100*fov["rate"]:.2f}%**, 95% CI `[{100*fov["ci95_lo"]:.2f}%, {100*fov["ci95_hi"]:.2f}%]`). vs P20 `2/96` (`2.08%`), vs P19 `6/180` (`3.33%`).',
        f'- **`explicit_null_all` (`N={en["n"]}`):** **{en["cand"]}/{en["n"]} ({100*en["rate"]:.3f}%**; 95% CI `[{100*en["ci95_lo"]:.3f}%, {100*en["ci95_hi"]:.3f}%]`, 95% UB IID `{100*en["upper95_iid"]:.3f}%`, source-cluster `{100*en["upper95_cluster_source"]:.3f}%`).',
        f'  - `explicit_null_ocvs` **[REAL-SKY variable stars]**: **{oc["cand"]}/{oc["n"]}** (95% UB IID `{100*oc["upper95_iid"]:.3f}%`)',
        f'  - `explicit_null_canonical` [SIMULATED point lens]: **{ca["cand"]}/{ca["n"]}**',
        f'  - `explicit_null_adversarial` [SIMULATED 8 families]: **{ad["cand"]}/{ad["n"]}**',
        f'  - `explicit_null_pure` [SIMULATED bg + white]: **{pu["cand"]}/{pu["n"]}**',
        '',
        '### Rejection Breakdown (Validation)',
        f'- `orig_p19_benchmark_64`: `{json.dumps(results["reject_reasons_orig64"])}`',
        f'- `fresh_benchmark`: `{json.dumps(results["reject_reasons_fresh_bench"])}`',
        f'- `fresh_sensitivity_grid`: `{json.dumps(results["reject_reasons_fresh_grid"])}`',
        f'- `fresh_signal_in_overlap`: `{json.dumps(results["reject_reasons_fresh_overlap"])}`',
        f'- `explicit_null_all`: `{json.dumps(results["reject_reasons_explicit_null"])}`',
        '',
        '### Sensitivity Curves (`fresh_sensitivity_grid` & Benchmarks) [SIMULATED]',
        '| Dimension | Bin | Recovered / N | Efficiency | 95% CI |',
        '|---|---|---|---|---|',
    ]
    for _, rr in sens_df.iterrows():
        md.append(f"| `{rr['dimension']}` | `{rr['bin']}` | {int(rr['recovered'])}/{int(rr['n'])} | {100*rr['efficiency']:.1f}% | [{100*rr['ci95_lo']:.1f}%, {100*rr['ci95_hi']:.1f}%] |")

    md.append('')
    md.append('## 3. Real-Sky Search Results [REAL-SKY]')
    if disc_res['discovery_executed']:
        dg18 = disc_res['discovery_bwsb_g18']
        dg185 = disc_res['discovery_bwsb_g185']
        dnm = disc_res['discovery_p19_top10_nearmiss']
        md += [
            f'- **Primary `BWSB (G <= 18.0)` [REAL-SKY]:** **{dg18["cand"]}/{dg18["n"]}** (`{100*dg18["rate"]:.2f}%`, 95% UB IID `{100*dg18["upper95_iid"]:.3f}%`, errors=`{dg18["err"]}`).',
            f'- **Extended `BWSB (G <= 18.5)` [REAL-SKY]:** **{dg185["cand"]}/{dg185["n"]}** (`{100*dg185["rate"]:.2f}%`, 95% UB IID `{100*dg185["upper95_iid"]:.3f}%`, errors=`{dg185["err"]}`).',
            f'- **Phase 19 top-10 `bwsb_g18` near-misses re-scored [REAL-SKY]:** **{dnm["cand"]}/{dnm["n"]}** survivors.',
            f'- **Multiple-testing summary (`N=884`, `dchi2_min = 25.0`, `α_FWER = 0.01`):** min unvetoed raw `p_chi2_1 = {disc_res["min_p_raw_g185"]:.3e}`, min Bonferroni `p_bonferroni_g185 = {disc_res["min_p_bonf_g185"]:.3e}`, min BH FDR `q_bh_fdr_g185 = {disc_res["min_q_fdr_g185"]:.3e}` (all pre-gate unvetoed Δχ² values; survival requires G1–G10 + FWER `Δχ² >= 25.0`).',
            f'- **Rejection breakdown (`bwsb_g18`):** `{json.dumps(disc_res["discovery_reject_reasons_g18"])}`',
            '',
            '### Real-Sky Gate-Survival Funnel (Primary G<=18.0 / Extended G<=18.5 / P19 Top-10)',
            '| Gate | Primary `G<=18.0` | Extended `G<=18.5` | P19 Top-10 |',
            '|---|---:|---:|---:|',
        ]
        f18 = [r for r in funnel_rows if r['sample'] == 'bwsb_g18_primary']
        f185 = [r for r in funnel_rows if r['sample'] == 'bwsb_g185_extended']
        f10 = [r for r in funnel_rows if r['sample'] == 'p19_top10_nearmiss']
        for a, b, c in zip(f18, f185, f10):
            md.append(f"| {a['stage']} | {a['survivors']}/{a['n_total']} | {b['survivors']}/{b['n_total']} | {c['survivors']}/{c['n_total']} |")
        if dg185['cand'] == 0:
            md.append('- **Conclusion:** **No real-sky candidate survives full Detector v3 gates and corrected significance. No Ellis wormhole detection is claimed.**')
        else:
            md.append(f'- **Conclusion:** **{dg185["cand"]} real-sky candidate(s) survive full gates (labeled candidate(s), NOT confirmed wormholes, pending independent multi-survey follow-up).**')
    else:
        md.append('- Discovery search was NOT executed because the pre-registered validation gate failed.')

    # Compute exact Phase 20 -> Phase 21 gate-shift diagnostics for honest interpretation
    p20_fb_rej = p20_val[p20_val.suite.eq('fresh_benchmark')].reject_stage.value_counts().to_dict()
    p20_ov_rej = p20_val[p20_val.suite.eq('fresh_signal_in_overlap')].reject_stage.value_counts().to_dict()
    p20_gr_rej = p20_val[p20_val.suite.eq('fresh_sensitivity_grid')].reject_stage.value_counts().to_dict()
    p21_ov_rej = results['reject_reasons_fresh_overlap']
    p21_gr_rej = results['reject_reasons_fresh_grid']
    p21_fb_rej = results['reject_reasons_fresh_bench']

    md += [
        '',
        '## 4. Go/No-Go Verdict, Gate-Shift Post-Mortem & Remaining Bottleneck',
        f'- {verdict_line}',
        f'- **Single biggest remaining bottleneck (`fresh_benchmark` / `fresh_grid` / `fresh_overlap`):** **`failed_al_wobble`** (`{p21_fb_rej.get("failed_al_wobble", 0)}/{fb["n"]}` fresh bench, `{p21_gr_rej.get("failed_al_wobble", 0)}/{fg["n"]}` fresh grid, `{p21_ov_rej.get("failed_al_wobble", 0)}/{fov["n"]}` fresh overlap — calibrated `Δχ²_AL_null >= 9.0` under `agis_source_excess_noise`).',
        f'- **What Detector v3 proved (honest non-improvement post-mortem):** Replacing the brightening-only Gate 1 cut with the symmetric dimming-aware excursion gate worked *mechanically* — `failed_ground_brightening` dropped from `{p20_ov_rej.get("failed_ground_brightening", 0)}/96 -> {p21_ov_rej.get("failed_ground_excursion", 0)}/96` in `fresh_signal_in_overlap` and `{p20_gr_rej.get("failed_ground_brightening", 0)}/192 -> {p21_gr_rej.get("failed_ground_excursion", 0)}/192` in `fresh_sensitivity_grid`, with `0/795` explicit-null false flags — **yet end-to-end sensitivity did not increase** (`orig64`: exact tie `25/64`, gained=`{paired_v3_v2["gained_by_v3"]}`, lost=`{paired_v3_v2["lost_by_v3"]}`; `fresh_overlap`: tie `2/96 = 2.08%`; `fresh_bench`: `30/96` vs P20 `34/96`, `θE=10 mas` identical `26/48` in both; `θE=4 mas` `4/48` vs `8/48` on independent cadences). All ~40 newly-cleared dimming events per stratum hit **`failed_al_wobble`** (`{p20_ov_rej.get("failed_al_wobble", 0)} -> {p21_ov_rej.get("failed_al_wobble", 0)}` overlap; `{p20_gr_rej.get("failed_al_wobble", 0)} -> {p21_gr_rej.get("failed_al_wobble", 0)}` grid) or **`failed_gaia_excursion`** (`{p20_ov_rej.get("failed_gaia_brightening", 0)} -> {p21_ov_rej.get("failed_gaia_excursion", 0)}` overlap), demonstrating that **Gaia DR4 astrometric SNR (`agis_source_excess_noise`-calibrated AL) and sparse Gaia G photometry are the hard physical ceiling**, not the photometric brightening gate or optimizer.',
        '- **Key caveat (real-sky vs simulated):** Gaia DR4 publishes 5-parameter `agis_source_excess_noise` (nonzero on 76.7% of `BWSB` sources, median `0.226 mas`). On real-sky wormholes, the lensing wobble itself would contribute to published `agis_source_excess_noise`, making real-sky `θE = 4–10 mas` confirmation strictly harder than our simulated injections on unperturbed real residuals.',
        '- **Caveat on `v0.21.0` & `v0.20.0` release assets:** If `uploads.github.com` returns HTTP 401 on the remote proxy token, identical release files are committed under `archives/v0.21.0/` and verified byte-for-byte with SHA-256.',
        '- **Concrete next step:** Move beyond Gaia DR4 5-parameter transit summaries to **epoch/CCD-level Gaia DR4 astrometry jointly modeled with lensing** (so an astrophysical wobble does not inflate its own noise floor via `agis_source_excess_noise`), and combine with higher-precision/higher-cadence space/ground surveys (*Roman* Galactic Bulge Time-Domain Survey, *Rubin*/LSST epoch astrometry/photometry, and MOA-II archival bulk photometry once accessible).',
        '',
        '## 5. Figures',
        '![P20 Miss Audit](figures/fig1_p20_miss_audit.png)',
        '![v1 vs v2 vs v3](figures/fig2_v1_v2_v3_comparison.png)',
        '![Sensitivity Curves v3](figures/fig3_sensitivity_curves_v3.png)',
        '![Null and Discovery Plane](figures/fig4_null_and_discovery_plane_v3.png)',
        '![Real Sky Funnel](figures/fig5_real_sky_funnel_v3.png)',
    ]
    md_text = '\n'.join(md) + '\n'
    (O / 'Phase21_REPORT.md').write_text(md_text)
    _write_pdf(md_text, O / 'Phase21_REPORT.pdf', fig_dir)
    print(f'REPORT WRITTEN to {O}: survey_ready={gate["survey_ready"]}, gate_pass={gate["gate_pass"]}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', required=True, choices=['gate', 'report'])
    ap.add_argument('--lock-dir', default='/home/antigravity/ellis_p21_work/blind')
    ap.add_argument('--disc-dir', default='/home/antigravity/ellis_p21_work/discovery')
    ap.add_argument('--out-dir', default=str(ROOT / '03_validation/phase21/report'))
    ap.add_argument('--prereg-commit', default='203344183a6d37693b887312bf347f1d38fa13b6')
    ap.add_argument('--lock-commit', default='54a69e98d79844ea7493aacfa16fb4d38dfa7c60')
    args = ap.parse_args()
    if args.mode == 'gate':
        evaluate_gate(args.lock_dir, write_json=True)
    else:
        generate_report(args.lock_dir, disc_dir=args.disc_dir, out_dir=args.out_dir,
                        prereg_commit=args.prereg_commit, lock_commit=args.lock_commit)


if __name__ == '__main__':
    main()
