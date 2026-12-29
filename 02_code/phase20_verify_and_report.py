"""Phase 20 gate evaluator, statistical analysis, figures, and PDF/Markdown report generator.

Modes:
  - `--mode gate`: evaluates the exact pre-registered PASS/FAIL gate from
    `03_validation/phase20/PREREGISTRATION.md` on completed `val_scores.csv` and
    writes `validation_gate.json`. Refuses to guess if validation is incomplete.
  - `--mode report`: produces `Phase20_RESULTS.json`, `phase20_summary.csv`,
    `phase20_sensitivity_curves.csv`, 4 diagnostic PNG figures,
    `Phase20_REPORT.md`, and `Phase20_REPORT.pdf`.
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import beta as beta_dist

import phase20_runner as R20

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
        subset=label,
        n=n,
        n_sources=n_src,
        n_fields=n_fld,
        cand=k,
        flagged_sources=k_src,
        flagged_fields=k_fld,
        err=err,
        rate=float(k / n),
        ci95_lo=lo,
        ci95_hi=hi,
        upper95_iid=ub_iid,
        upper95_cluster_source=ub_src,
        upper95_cluster_field=ub_fld,
    )


def evaluate_gate(lock_dir, write_json=True):
    V = Path(lock_dir).resolve()
    R20.verify_lock(V)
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
    fgrid = val[val.suite.eq('fresh_sensitivity_grid')]
    fov = val[val.suite.eq('fresh_signal_in_overlap')]

    ocvs_fp = int(ocvs.candidate.astype(bool).sum())
    pure_fp = int(pure.candidate.astype(bool).sum())
    enull_fp = int(enull.candidate.astype(bool).sum())
    enull_fpr = float(enull_fp / max(len(enull), 1))
    orig64_hits = int(orig64.candidate.astype(bool).sum())
    fbench_hits = int(fbench.candidate.astype(bool).sum())
    fbench_rate = float(fbench_hits / max(len(fbench), 1))

    audit_ok = bool(
        audit.get('lock_verified', False)
        and int(audit.get('missing_arrays', 1)) == 0
        and int(audit.get('arrays_reconstructed', 0)) == int(meta['trials_total'])
        and float(audit.get('max_abs_err', 1.0)) < 1e-8
    )

    checks = dict(
        zero_errors=bool(err_total == 0),
        ocvs_zero_fp=bool(ocvs_fp == 0 and len(ocvs) == 219),
        pure_null_zero_fp=bool(pure_fp == 0 and len(pure) == 96),
        explicit_null_fpr_le_005=bool(enull_fpr <= 0.005 and len(enull) >= 613),
        orig64_ge_12=bool(orig64_hits >= 12 and len(orig64) == 64),
        fresh_bench_ge_15pct=bool(fbench_rate >= 0.15 and len(fbench) == 96),
        audit_ok=audit_ok,
    )
    gate = dict(
        gate_pass=bool(all(checks.values())),
        checks=checks,
        metrics=dict(
            trials_total=int(len(val)),
            errors=err_total,
            explicit_null=subset_stats(enull, 'explicit_null_all'),
            explicit_null_ocvs=subset_stats(ocvs, 'explicit_null_ocvs'),
            explicit_null_canonical=subset_stats(val[val.suite.eq('explicit_null_canonical')], 'explicit_null_canonical'),
            explicit_null_adversarial=subset_stats(val[val.suite.eq('explicit_null_adversarial')], 'explicit_null_adversarial'),
            explicit_null_pure=subset_stats(pure, 'explicit_null_pure'),
            orig_p19_benchmark_64=subset_stats(orig64, 'orig_p19_benchmark_64'),
            fresh_benchmark=subset_stats(fbench, 'fresh_benchmark'),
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


def _make_figures(fig_dir, audit_sum, val, p19_val, disc, gate):
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'figure.dpi': 140})

    # Fig 1: Task 1 audit of the 56 blind misses + all 808 Ellis trials
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    mc = pd.Series(audit_sum['benchmark_misses_by_primary_cause']).sort_values()
    axes[0].barh(mc.index, mc.values, color='#c0392b')
    for i, v in enumerate(mc.values):
        axes[0].text(v + 0.4, i, f'{v} ({100*v/56:.1f}%)', va='center', fontsize=9)
    axes[0].set_xlim(0, max(mc.values) * 1.28)
    axes[0].set_xlabel('Missed Injections (out of 56)')
    axes[0].set_title('Phase 19 Benchmark 56 Misses — Primary Causes')
    axes[0].grid(axis='x', alpha=0.3)

    b64 = pd.read_csv(ROOT / '03_validation/phase20/audit/phase19_benchmark_64_audit.csv')
    sc = b64['agis_excess_noise_mas'].fillna(0)
    axes[1].scatter(sc, b64['oracle_red_chi2_AL'], c=np.where(b64['candidate'], '#1b9e77', '#d95f02'), alpha=0.8, s=45, edgecolor='k', linewidth=0.4)
    axes[1].axhline(2.5, color='k', linestyle='--', linewidth=1.0, label='Phase 19 cap (2.5)')
    axes[1].set_yscale('log')
    axes[1].set_xlabel('Gaia DR4 agis_source_excess_noise [mas]')
    axes[1].set_ylabel('Oracle Ellis red_chi2_AL (uncalibrated)')
    axes[1].set_title(f'Discarded AGIS Excess Noise Drives red_chi2_AL (r_s = 0.78)')
    axes[1].legend(loc='lower right')
    axes[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(fig_dir / 'fig1_miss_audit_56.png')
    plt.close(fig)

    # Fig 2: Phase 19 vs Phase 20 Detector v2 benchmark & null comparison
    fig, ax = plt.subplots(figsize=(9.5, 4.8))
    labels = ['Orig 64\nBenchmark', 'Orig 64\n(θE=10 mas)', 'Orig 64\n(θE=4 mas)', 'Fresh Blind\nBenchmark', 'Galactic Prior\nin_overlap', 'Sensitivity\nGrid', 'Explicit Null\nFPR']
    p19_b = p19_val[p19_val.suite.eq('sensitivity_benchmark')]
    p19_ov = p19_val[p19_val.suite.eq('signal_in_overlap')]
    p19_gr = p19_val[p19_val.suite.eq('sensitivity_grid')]
    p20_o = val[val.suite.eq('orig_p19_benchmark_64')]
    p20_fb = val[val.suite.eq('fresh_benchmark')]
    p20_ov = val[val.suite.eq('fresh_signal_in_overlap')]
    p20_gr = val[val.suite.eq('fresh_sensitivity_grid')]
    p20_nu = val[val.suite.str.startswith('explicit_null_')]

    v1 = [
        100 * p19_b.candidate.mean(),
        100 * p19_b[p19_b.true_thetaE >= 7].candidate.mean(),
        100 * p19_b[p19_b.true_thetaE < 7].candidate.mean(),
        np.nan,
        100 * p19_ov.candidate.mean(),
        100 * p19_gr.candidate.mean(),
        0.0,
    ]
    v2 = [
        100 * p20_o.candidate.mean(),
        100 * p20_o[p20_o.true_thetaE >= 7].candidate.mean(),
        100 * p20_o[p20_o.true_thetaE < 7].candidate.mean(),
        100 * p20_fb.candidate.mean(),
        100 * p20_ov.candidate.mean(),
        100 * p20_gr.candidate.mean(),
        100 * p20_nu.candidate.mean(),
    ]
    x = np.arange(len(labels))
    w = 0.36
    b1 = ax.bar(x - w / 2, [0 if np.isnan(z) else z for z in v1], w, label='Phase 19 (v0.19.0)', color='#7f8c8d')
    b2 = ax.bar(x + w / 2, v2, w, label='Phase 20 Detector v2', color='#2980b9')
    for i, (a, b) in enumerate(zip(v1, v2)):
        if not np.isnan(a):
            ax.text(x[i] - w / 2, a + 0.8, f'{a:.1f}%', ha='center', fontsize=8)
        ax.text(x[i] + w / 2, b + 0.8, f'{b:.1f}%', ha='center', fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel('Detection / False-Positive Rate [%]')
    ax.set_ylim(0, max(max(z for z in v1 if not np.isnan(z)), max(v2), 10) * 1.28)
    ax.set_title('Phase 19 vs Phase 20 Detector v2 — Locked Blind Validation')
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    plt.tight_layout()
    plt.savefig(fig_dir / 'fig2_v1_vs_v2_benchmark.png')
    plt.close(fig)

    # Fig 3: Sensitivity curves vs tE, |u0|, thetaE (fresh blind grid)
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
            ax.errorbar(xi, y, yerr=[ylo, yhi], fmt='o-', color='#1f77b4', capsize=4, linewidth=1.8)
            ax.set_xticks(xi)
            ax.set_xticklabels(sub.bin.tolist(), rotation=25)
            ax.set_ylim(-2, max(25.0, float(np.max(100 * sub.ci95_hi)) * 1.15))
        ax.set_title(title)
        ax.set_ylabel('Efficiency [%] (95% Clopper-Pearson)')
        ax.grid(alpha=0.3)
    plt.suptitle('Phase 20 Detector v2 — Fresh Blind Sensitivity Grid (N=192)', y=1.02)
    plt.tight_layout()
    plt.savefig(fig_dir / 'fig3_sensitivity_curves_v2.png', bbox_inches='tight')
    plt.close(fig)

    # Fig 4: Explicit null vs fresh Ellis vs real discovery plane
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    nu = val[val.suite.str.startswith('explicit_null_')]
    fe = val[val.suite.str.startswith('fresh_') | val.suite.eq('orig_p19_benchmark_64')]
    ax.scatter(np.maximum(nu.dchi2_AL_null.fillna(0), 0.1), np.maximum(nu.dchi2_joint_point.fillna(0), 0.1),
               s=16, alpha=0.45, color='#95a5a6', label=f'Explicit null (N={len(nu)}, FP={int(nu.candidate.sum())})')
    ax.scatter(np.maximum(fe.dchi2_AL_null.fillna(0), 0.1), np.maximum(fe.dchi2_joint_point.fillna(0), 0.1),
               s=20, alpha=0.55, color='#e67e22', label=f'Blind Ellis miss (N={int((~fe.candidate).sum())})')
    fh = fe[fe.candidate]
    if len(fh):
        ax.scatter(np.maximum(fh.dchi2_AL_null.fillna(0), 0.1), np.maximum(fh.dchi2_joint_point.fillna(0), 0.1),
                   s=42, alpha=0.95, color='#1b9e77', edgecolor='k', linewidth=0.5, label=f'Blind Ellis hit (N={len(fh)})')
    if disc is not None and len(disc):
        ax.scatter(np.maximum(disc.dchi2_AL_null.fillna(0), 0.1), np.maximum(disc.dchi2_joint_point.fillna(0), 0.1),
                   s=16, alpha=0.55, marker='x', color='#2c3e50', label=f'Real search G<=18.5 (N={len(disc)}, cand={int(disc.candidate.sum())})')
    ax.axvline(9.0, color='k', linestyle='--', linewidth=0.9, label='AL threshold (9.0)')
    ax.axhline(25.0, color='r', linestyle='--', linewidth=0.9, label='FWER Δχ² threshold (25.0)')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Calibrated Δχ²_AL (vs 5-param null)')
    ax.set_ylabel('Calibrated Δχ²_joint (Ellis vs Point)')
    ax.set_title('Phase 20 Detector v2 — Validation, Explicit Null & Real Search Plane')
    ax.legend(loc='lower right', fontsize=8.5)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(fig_dir / 'fig4_null_and_discovery_plane.png')
    plt.close(fig)


def _write_pdf(md_text, pdf_path, fig_dir):
    from reportlab.lib.pagesizes import letter
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, PageBreak
    from reportlab.lib.units import inch

    doc = SimpleDocTemplate(str(pdf_path), pagesize=letter, leftMargin=0.6 * inch, rightMargin=0.6 * inch,
                            topMargin=0.6 * inch, bottomMargin=0.6 * inch)
    st = getSampleStyleSheet()
    body = ParagraphStyle('BodyP20', parent=st['BodyText'], fontSize=8.5, leading=11)
    h1 = ParagraphStyle('H1P20', parent=st['Heading1'], fontSize=14, spaceAfter=6)
    h2 = ParagraphStyle('H2P20', parent=st['Heading2'], fontSize=11, spaceBefore=8, spaceAfter=4)
    story = []
    for ln in md_text.splitlines():
        s = ln.strip()
        if not s:
            story.append(Spacer(1, 4))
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
    for fn in ('fig1_miss_audit_56.png', 'fig2_v1_vs_v2_benchmark.png', 'fig3_sensitivity_curves_v2.png', 'fig4_null_and_discovery_plane.png'):
        fp = Path(fig_dir) / fn
        if fp.exists():
            story.append(Paragraph(f'<b>{fn}</b>', body))
            story.append(Image(str(fp), width=7.1 * inch, height=3.6 * inch))
            story.append(Spacer(1, 8))
    doc.build(story)


def generate_report(lock_dir, disc_dir=None, out_dir=None, followup_json=None, prereg_commit='e7ab7eb7b8ee5b92bc8fabb47da49893f8c15d4e'):
    V = Path(lock_dir).resolve()
    O = Path(out_dir).resolve() if out_dir else (ROOT / '03_validation/phase20/report')
    O.mkdir(parents=True, exist_ok=True)
    fig_dir = O / 'figures'

    gate = evaluate_gate(V, write_json=True)
    val = pd.read_csv(V / 'val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    p19_val = pd.read_csv(ROOT / 'archives/v0.19.0/phase19_val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    audit_sum = json.loads((ROOT / '03_validation/phase20/audit/audit_summary.json').read_text())
    meta = json.loads((V / 'lock_meta.json').read_text())
    cfg = json.loads((ROOT / '03_validation/phase20/phase20_config.json').read_text())

    disc = None
    disc_primary_stats = None
    disc_ext_stats = None
    disc_p19_top10 = None
    if disc_dir and (Path(disc_dir) / 'discovery_scores.csv').exists():
        disc = pd.read_csv(Path(disc_dir) / 'discovery_scores.csv', dtype={'source_id': str}, low_memory=False)
        disc_primary_stats = subset_stats(disc[disc.bwsb_g18.astype(bool)], 'discovery_bwsb_g18')
        disc_ext_stats = subset_stats(disc, 'discovery_bwsb_g185')
        t10 = disc[disc.p19_top10_nearmiss.astype(bool)] if 'p19_top10_nearmiss' in disc.columns else pd.DataFrame()
        disc_p19_top10 = subset_stats(t10, 'p19_top10_nearmiss') if len(t10) else None

    followup = json.loads(Path(followup_json).read_text()) if (followup_json and Path(followup_json).exists()) else None

    sc_df = _sens_curves(val)
    sc_df.to_csv(O / 'phase20_sensitivity_curves.csv', index=False)

    # Summary CSV
    sum_rows = list(gate['metrics'].values())
    sum_rows = [r for r in sum_rows if isinstance(r, dict) and 'subset' in r]
    if disc_primary_stats:
        sum_rows += [disc_primary_stats, disc_ext_stats]
    if disc_p19_top10:
        sum_rows.append(disc_p19_top10)
    pd.DataFrame(sum_rows).to_csv(O / 'phase20_summary.csv', index=False)

    _make_figures(fig_dir, audit_sum, val, p19_val, disc, gate)

    # Paired comparison on orig_p19_benchmark_64
    p19_b = p19_val[p19_val.suite.eq('sensitivity_benchmark')][['source_id', 'trial', 'candidate', 'reject_stage']].rename(
        columns={'candidate': 'p19_cand', 'reject_stage': 'p19_stage'}
    )
    p20_b = val[val.suite.eq('orig_p19_benchmark_64')][['source_id', 'trial', 'candidate', 'reject_stage']].rename(
        columns={'candidate': 'p20_cand', 'reject_stage': 'p20_stage'}
    )
    paired = p19_b.merge(p20_b, on=['source_id', 'trial'], how='inner')
    both_hit = int((paired.p19_cand & paired.p20_cand).sum())
    gained = int((~paired.p19_cand & paired.p20_cand).sum())
    lost = int((paired.p19_cand & ~paired.p20_cand).sum())
    both_miss = int((~paired.p19_cand & ~paired.p20_cand).sum())

    results = dict(
        phase=20,
        release='v0.20.0',
        prereg_commit=prereg_commit,
        lock_meta=meta,
        config=cfg,
        validation_gate=gate,
        paired_orig64_vs_p19=dict(n=int(len(paired)), both_hit=both_hit, gained_by_v2=gained, lost_by_v2=lost, both_miss=both_miss),
        audit_task1_summary=audit_sum,
        reject_reasons_orig64=val[val.suite.eq('orig_p19_benchmark_64')].reject_stage.value_counts().to_dict(),
        reject_reasons_fresh_bench=val[val.suite.eq('fresh_benchmark')].reject_stage.value_counts().to_dict(),
        reject_reasons_fresh_grid=val[val.suite.eq('fresh_sensitivity_grid')].reject_stage.value_counts().to_dict(),
        reject_reasons_fresh_overlap=val[val.suite.eq('fresh_signal_in_overlap')].reject_stage.value_counts().to_dict(),
        reject_reasons_explicit_null=val[val.suite.str.startswith('explicit_null_')].reject_stage.value_counts().to_dict(),
        discovery_executed=bool(disc is not None),
        discovery_bwsb_g18=disc_primary_stats,
        discovery_bwsb_g185=disc_ext_stats,
        discovery_p19_top10_nearmiss=disc_p19_top10,
        discovery_reject_reasons_g18=disc[disc.bwsb_g18.astype(bool)].reject_stage.value_counts().to_dict() if disc is not None else None,
        followup=followup,
    )
    (O / 'Phase20_RESULTS.json').write_text(json.dumps(results, indent=2) + '\n')

    # Markdown report
    m = gate['metrics']
    verdict_line = '**PASS**' if gate['gate_pass'] else '**FAIL (Discovery NOT executed per pre-registered hard stop)**'
    disc_lines = []
    if disc is not None:
        c18 = int(disc_primary_stats['cand'])
        c185 = int(disc_ext_stats['cand'])
        t10_c = int(disc_p19_top10['cand']) if disc_p19_top10 else 0
        min_p = float(disc['p_raw_joint_point'].min())
        min_bonf = float(disc['p_bonferroni_g185'].min())
        min_q = float(disc['q_bh_fdr_g185'].min())
        disc_lines = [
            f'- **Primary `BWSB (G <= 18.0)`:** **{c18}/{disc_primary_stats["n"]}** (`{100*disc_primary_stats["rate"]:.2f}%`; 95% UB IID `{100*disc_primary_stats["upper95_iid"]:.3f}%`, err=`{disc_primary_stats["err"]}`)',
            f'- **Extended `BWSB (G <= 18.5)`:** **{c185}/{disc_ext_stats["n"]}** (`{100*disc_ext_stats["rate"]:.2f}%`; 95% UB IID `{100*disc_ext_stats["upper95_iid"]:.3f}%`, err=`{disc_ext_stats["err"]}`)',
            f'- **Phase 19 top-10 `bwsb_g18` near-misses re-scored:** **{t10_c}/10** survivors',
            f'- **Multiple-testing summary across `N=884`:** min raw `p_chi2_1 = {min_p:.3e}`, min Bonferroni `p_corr = {min_bonf:.3e}`, min BH FDR `q = {min_q:.3e}` (note: `p_raw` measures *unvetoed* Ellis-vs-Point Δχ² before astrophysical/CV/trend rejection; candidate survival requires passing ALL gates + FWER `Δχ² >= 25.0`).',
            f'- **Rejection breakdown (`bwsb_g18`):** `{json.dumps(results["discovery_reject_reasons_g18"])}`',
        ]
        if c185 == 0:
            disc_lines.append('- **Conclusion:** **No real candidate survives all Detector v2 gates and corrected significance.** No wormhole detection is claimed.')
        else:
            surv = disc[disc.candidate.astype(bool)][['source_id', 'event', 'gaia_g_mag', 'dchi2_joint_point', 'dchi2_AL_null', 'p_bonferroni_g185', 'q_bh_fdr_g185', 'ellis_thetaE', 'ellis_tE']]
            disc_lines.append('- **Survivors:**\n```\n' + surv.to_string(index=False) + '\n```')
    else:
        disc_lines = ['- Discovery search was **NOT executed** because Detector v2 failed the pre-registered validation gate (hard-stop rule honored verbatim).']

    sc_md = ['| Dimension | Bin | Recovered / N | Efficiency | 95% CI |', '|---|---|---|---|---|']
    for r in sc_df.to_dict('records'):
        sc_md.append(f"| `{r['dimension']}` | `{r['bin']}` | {r['recovered']}/{r['n']} | {100*r['efficiency']:.1f}% | [{100*r['ci95_lo']:.1f}%, {100*r['ci95_hi']:.1f}%] |")

    md = '\n'.join([
        '# Phase 20 Report — Blind-Miss Audit, Pre-Registered Detector v2 & Re-Validation',
        '',
        f'- **Pre-registration commit:** `{prereg_commit}` (frozen prior to blind lock & evaluation)',
        f'- **Pre-registered validation gate:** {verdict_line}',
        f'- **Checks:** `{json.dumps(gate["checks"])}`',
        f'- **Integrity audit:** `LOCK.sha256` verified = `{gate["audit"].get("lock_verified")}`, `.npz` reconstructed = `{gate["audit"].get("arrays_reconstructed")}/{meta["trials_total"]}` (missing=`{gate["audit"].get("missing_arrays")}`, max `|err|` = `{gate["audit"].get("max_abs_err", -1):.2e}`), CV tables verified = `{gate["audit"].get("cv_tables_verified")}`.',
        '',
        '## 1. Repository Verification vs. Prompt Context (`v0.19.0`)',
        '- Explicit null `0/613` (`BWSB G <= 18.0`; `0/884` at `G <= 18.5`): **CONFIRMED**.',
        '- Blind `sensitivity_benchmark` `8/64` (`12.50%`, `56` misses): **CONFIRMED**.',
        '- MOA-II `UNAVAILABLE_EXTERNAL_ENDPOINTS` & Rubin `0` microlensing matches (`1` Cepheid control, ~6 yr post-Gaia DR4): **CONFIRMED**.',
        '- **Discrepancy noted:** `v0.19.0` has **0 retained candidates** (not 10 at SNR 3–5); it has `25` `near_miss` rows in `bwsb_g18` (`14` with `dchi2_joint_point >= 25`) and `41` in `bwsb_g185` (`20` with `>= 25`).',
        '- **Discrepancy noted:** **No `1e6` cap on `red_chi2`** exists in `v0.19.0` (`any_red_chi2_capped_1e6 = 0`); the cap rejecting `29/56` benchmark misses is uncalibrated `abs_red_chi2 <= 2.5`.',
        '- **Release asset note:** GitHub release `v0.19.0` had `assets: []` (all archive files were committed in-repo under `archives/v0.19.0/` and verified `SHA256SUMS OK`).',
        '',
        '## 2. Task 1 — Per-Injection Audit of the 56 Blind Misses',
        f'- Primary causes (`sensitivity_benchmark`, 56 misses): `{json.dumps(audit_sum["benchmark_misses_by_primary_cause"])}`',
        f'- Key root cause: `phase19_ephem.py` saved Gaia DR4 `agis_source_excess_noise` (nonzero on `76.7%` of `BWSB` sources, median `0.226 mas`) but discarded it from transit `sigma`, giving `Spearman r(oracle_red_chi2_AL, agis_excess_noise) = 0.78`. `39/64` fitted and `39/64` *oracle* true-parameter fits exceeded `red_chi2 <= 2.5`.',
        f'- Across wider suites (`744` Ellis trials), optimizer/template-bank misses accounted for `108` misses (`49` grid, `33` overlap, `26` all_prior; `ellis_chi2 - oracle_chi2` up to `+5,512`).',
        '',
        '## 3. Task 3 — Hash-Locked Blind Validation (`1,243` Trials)',
        f'- **`orig_p19_benchmark_64` (verbatim P19 `.npz`):** **{m["orig_p19_benchmark_64"]["cand"]}/{m["orig_p19_benchmark_64"]["n"]}** (`{100*m["orig_p19_benchmark_64"]["rate"]:.2f}%`; 95% CI `[{100*m["orig_p19_benchmark_64"]["ci95_lo"]:.2f}%, {100*m["orig_p19_benchmark_64"]["ci95_hi"]:.2f}%]`; vs P19 `8/64` = `12.50%`) — paired: both hit=`{both_hit}`, gained=`{gained}`, lost=`{lost}`, both miss=`{both_miss}`.',
        f'- **`fresh_benchmark` (untouched BLIND cadences):** **{m["fresh_benchmark"]["cand"]}/{m["fresh_benchmark"]["n"]}** (`{100*m["fresh_benchmark"]["rate"]:.2f}%`; 95% CI `[{100*m["fresh_benchmark"]["ci95_lo"]:.2f}%, {100*m["fresh_benchmark"]["ci95_hi"]:.2f}%]`).',
        f'- **`fresh_sensitivity_grid` (tE x |u0| x θE):** **{m["fresh_sensitivity_grid"]["cand"]}/{m["fresh_sensitivity_grid"]["n"]}** (`{100*m["fresh_sensitivity_grid"]["rate"]:.2f}%`; vs P19 `10/384` = `2.60%`).',
        f'- **`fresh_signal_in_overlap` (Galactic prior):** **{m["fresh_signal_in_overlap"]["cand"]}/{m["fresh_signal_in_overlap"]["n"]}** (`{100*m["fresh_signal_in_overlap"]["rate"]:.2f}%`; vs P19 `6/180` = `3.33%`).',
        f'- **`explicit_null_all` (`N=795 >= 613`):** **{m["explicit_null"]["cand"]}/{m["explicit_null"]["n"]}** (`{100*m["explicit_null"]["rate"]:.3f}%`; 95% UB IID `{100*m["explicit_null"]["upper95_iid"]:.3f}%`, source-cluster `{100*m["explicit_null"]["upper95_cluster_source"]:.3f}%`).',
        f'  - `explicit_null_ocvs` (real variables): `{m["explicit_null_ocvs"]["cand"]}/{m["explicit_null_ocvs"]["n"]}`',
        f'  - `explicit_null_canonical` (point lens): `{m["explicit_null_canonical"]["cand"]}/{m["explicit_null_canonical"]["n"]}`',
        f'  - `explicit_null_adversarial` (8 families): `{m["explicit_null_adversarial"]["cand"]}/{m["explicit_null_adversarial"]["n"]}`',
        f'  - `explicit_null_pure` (bg + white): `{m["explicit_null_pure"]["cand"]}/{m["explicit_null_pure"]["n"]}`',
        '',
        '### Rejection Breakdown (Validation)',
        f'- `orig_p19_benchmark_64`: `{json.dumps(results["reject_reasons_orig64"])}`',
        f'- `fresh_benchmark`: `{json.dumps(results["reject_reasons_fresh_bench"])}`',
        f'- `fresh_sensitivity_grid`: `{json.dumps(results["reject_reasons_fresh_grid"])}`',
        f'- `fresh_signal_in_overlap`: `{json.dumps(results["reject_reasons_fresh_overlap"])}`',
        f'- `explicit_null_all`: `{json.dumps(results["reject_reasons_explicit_null"])}`',
        '',
        '### Sensitivity Curves (Fresh Blind Grid & Benchmarks)',
        *sc_md,
        '',
        '## 4. Task 4 — Real Search & Follow-Up',
        *disc_lines,
        f'- **Independent follow-up:** `{json.dumps(followup) if followup else "Not required / no survivors or external follow-up recorded separately."}`',
        '',
        '## 5. Claims & Limitations',
        '- No astrophysical Ellis wormhole detection is claimed without independent multi-survey confirmation and corrected significance.',
        '- MOA-II bulk 2014–2019 photometry remains unavailable (`UNAVAILABLE_EXTERNAL_ENDPOINTS`, no credentials); Rubin public LSSTCam alerts (2025–2026) do not overlap Gaia DR4 (2014–2020) and DP1/DP2 imaging requires RSP credentials.',
        '',
        '## 6. Figures',
        '![Miss Audit 56](figures/fig1_miss_audit_56.png)',
        '![Phase 19 vs v2](figures/fig2_v1_vs_v2_benchmark.png)',
        '![Sensitivity Curves v2](figures/fig3_sensitivity_curves_v2.png)',
        '![Null and Discovery Plane](figures/fig4_null_and_discovery_plane.png)',
        '',
    ])
    (O / 'Phase20_REPORT.md').write_text(md)
    _write_pdf(md, O / 'Phase20_REPORT.pdf', fig_dir)
    print('REPORT WRITTEN:', O / 'Phase20_REPORT.md', O / 'Phase20_REPORT.pdf')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', required=True, choices=['gate', 'report'])
    ap.add_argument('--lock-dir', default='/home/antigravity/ellis_p20_work/blind')
    ap.add_argument('--disc-dir', default='/home/antigravity/ellis_p20_work/discovery')
    ap.add_argument('--out-dir', default=str(ROOT / '03_validation/phase20/report'))
    ap.add_argument('--followup-json', default=None)
    ap.add_argument('--prereg-commit', default='e7ab7eb7b8ee5b92bc8fabb47da49893f8c15d4e')
    args = ap.parse_args()
    if args.mode == 'gate':
        evaluate_gate(args.lock_dir, write_json=True)
    else:
        generate_report(args.lock_dir, disc_dir=args.disc_dir, out_dir=args.out_dir,
                        followup_json=args.followup_json, prereg_commit=args.prereg_commit)


if __name__ == '__main__':
    main()
