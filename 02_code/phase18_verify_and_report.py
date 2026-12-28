"""Phase 18 verification, gate evaluation, figures, Markdown report, and PDF builder."""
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
    lo, hi = clopper_pearson_ci(cand, n)
    return dict(
        subset=label,
        planned=planned,
        scored=n,
        missing=planned - n,
        n_sources=n_src,
        candidates=cand,
        flagged_sources=flagged_src,
        errors_unevaluable=err,
        rate=(cand / n) if n else float('nan'),
        ci95_lo=lo,
        ci95_hi=hi,
        upper95_iid=clopper_pearson_upper(cand, n),
        upper95_cluster=clopper_pearson_upper(flagged_src, n_src),
    )


def make_figures(out_dir, vs, ds, by_trial):
    out = Path(out_dir)
    # 1. Trial-family outcomes bar chart
    fig, ax = plt.subplots(figsize=(9, 4.6))
    names = [r['trial'] for r in by_trial]
    rates = [100.0 * r['rate'] if np.isfinite(r['rate']) else 0.0 for r in by_trial]
    cols = ['#1b9e77' if 'ellis' in n else ('#d95f02' if 'observed' in n else '#4c72b0') for n in names]
    y = np.arange(len(names))
    ax.barh(y, rates, color=cols, alpha=0.88)
    for yi, r in zip(y, by_trial):
        ax.text(rates[yi] + 0.6, yi, f"{r['candidates']}/{r['scored']} (95% UB {100*r['upper95_iid']:.1f}%)", va='center', fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel('Flagged rate (%)')
    ax.set_title('Phase 18 Blind VAL_SKY: Outcomes by Trial Family')
    ax.set_xlim(0, max(105, max(rates) + 25))
    ax.grid(axis='x', alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / 'phase18_val_by_trial.png', dpi=150)
    plt.close(fig)

    # 2. Joint brightening vs wobble plane for DISCOVERY + VAL_SKY Ellis
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    el = vs[vs['truth'].eq('ellis')].copy()
    if len(ds):
        x_d = np.maximum(pd.to_numeric(ds['dchi2_I_null'], errors='coerce').fillna(0.1), 0.1)
        y_d = np.maximum(pd.to_numeric(ds['dchi2_AL_null'], errors='coerce').fillna(0.1), 0.1)
        ax.scatter(x_d, y_d, s=14, alpha=0.45, color='#7570b3', label=f'Real DISCOVERY (N={len(ds)})')
    if len(el):
        x_e = np.maximum(pd.to_numeric(el['dchi2_I_null'], errors='coerce').fillna(0.1), 0.1)
        y_e = np.maximum(pd.to_numeric(el['dchi2_AL_null'], errors='coerce').fillna(0.1), 0.1)
        cand_e = el['candidate'].astype(str).str.lower().eq('true')
        ax.scatter(x_e[~cand_e], y_e[~cand_e], s=18, alpha=0.55, color='#b2df8a', marker='s', label=f'VAL_SKY Ellis missed ({int((~cand_e).sum())})')
        ax.scatter(x_e[cand_e], y_e[cand_e], s=32, alpha=0.95, color='#1b9e77', marker='*', label=f'VAL_SKY Ellis recovered ({int(cand_e.sum())})')
    ax.axvline(50.0, color='#e31a1c', linestyle='--', linewidth=1.0, label='Gate 1: OGLE dchi2_I >= 50')
    ax.axhline(16.0, color='#ff7f00', linestyle='--', linewidth=1.0, label='Gate 3: Gaia dchi2_AL >= 16')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('OGLE I-band brightening dchi2_I (null -> ellis)')
    ax.set_ylabel('Gaia AL astrometric wobble dchi2_AL (null -> ellis)')
    ax.set_title('Phase 18 Joint Brightening + Astrometric Wobble Plane')
    ax.legend(fontsize=7.5, loc='lower right')
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / 'phase18_joint_plane.png', dpi=150)
    plt.close(fig)

    # 3. Real DISCOVERY rejection stage funnel
    if len(ds):
        fig, ax = plt.subplots(figsize=(8.0, 4.4))
        vc = ds['reject_stage'].fillna('unknown').value_counts()
        y = np.arange(len(vc))
        ax.barh(y, vc.to_numpy(), color='#4c72b0', alpha=0.85)
        for yi, cnt in zip(y, vc.to_numpy()):
            ax.text(cnt + max(1, 0.01 * vc.max()), yi, str(cnt), va='center', fontsize=8.5)
        ax.set_yticks(y)
        ax.set_yticklabels(vc.index.tolist(), fontsize=8.5)
        ax.invert_yaxis()
        ax.set_xlabel('Number of real OGLE+Gaia events')
        ax.set_title('Phase 18 Real DISCOVERY Cohort: Locked Gate Attrition')
        ax.grid(axis='x', alpha=0.3)
        fig.tight_layout()
        fig.savefig(out / 'phase18_discovery_attrition.png', dpi=150)
        plt.close(fig)


def build_pdf(pdf_path, md_title, results, by_trial, out_dir):
    doc = SimpleDocTemplate(str(pdf_path), pagesize=letter, leftMargin=42, rightMargin=42, topMargin=42, bottomMargin=42)
    styles = getSampleStyleSheet()
    title_st = ParagraphStyle('T', parent=styles['Heading1'], fontSize=14, spaceAfter=6)
    h2_st = ParagraphStyle('H2', parent=styles['Heading2'], fontSize=11, spaceBefore=10, spaceAfter=4)
    body_st = ParagraphStyle('B', parent=styles['BodyText'], fontSize=8.5, leading=11)

    story = [Paragraph(md_title, title_st)]
    disc = results['discovery']
    headline = (
        f"<b>Discovery Outcome:</b> {disc['candidates']} surviving candidate(s) out of "
        f"{disc['scored']} real DISCOVERY OGLE-IV + Gaia DR4 events "
        f"(plus {results['val_real_gd']['candidates']}/{results['val_real_gd']['scored']} VAL_SKY GD microlensing, "
        f"{results['val_ocvs']['candidates']}/{results['val_ocvs']['scored']} VAL_SKY OCVS variable controls). "
        f"<b>Blind Technical Gate: {results['technical_gate']}</b> "
        f"({sum(results['technical_conditions'].values())}/{len(results['technical_conditions'])}). "
        f"<b>Discovery Claim Authorized: {'YES — follow-up required' if results['discovery_gate']=='GO_FOR_FOLLOWUP' else 'NO (explicit null)'}.</b>"
    )
    story.append(Paragraph(headline, body_st))
    story.append(Spacer(1, 8))

    story.append(Paragraph('1. Gate Conditions & Summary Metrics', h2_st))
    rows = [['Subset', 'Scored/Planned', 'Candidates', 'Err/Uneval', 'Rate', '95% UB (IID)', '95% UB (Cluster)']]
    for k in ('val_ellis', 'val_syn_non_ellis', 'val_real_gd', 'val_ocvs', 'discovery', 'all_real_microlensing'):
        s = results[k]
        r_str = f"{100*s['rate']:.2f}%" if np.isfinite(s['rate']) else 'n/a'
        rows.append([
            s['subset'], f"{s['scored']}/{s['planned']}", str(s['candidates']),
            str(s['errors_unevaluable']), r_str,
            f"{100*s['upper95_iid']:.3f}%", f"{100*s['upper95_cluster']:.3f}%",
        ])
    t = Table(rows, repeatRows=1, hAlign='LEFT')
    t.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#2c3e50')),
        ('TEXTCOLOR', (0, 0), (-1, 0), colors.white),
        ('FONTSIZE', (0, 0), (-1, -1), 7.5),
        ('GRID', (0, 0), (-1, -1), 0.4, colors.grey),
        ('ROWBACKGROUNDS', (0, 1), (-1, -1), [colors.whitesmoke, colors.white]),
    ]))
    story.append(t)
    story.append(Spacer(1, 8))

    story.append(Paragraph('2. Blind VAL_SKY Technical Conditions', h2_st))
    grows = [['Condition', 'Result']]
    for k, v in results['technical_conditions'].items():
        grows.append([k, 'PASS' if v else 'FAIL'])
    gt = Table(grows, hAlign='LEFT')
    gt.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#34495e')),
        ('TEXTCOLOR', (0, 0), (-1, 0), colors.white),
        ('FONTSIZE', (0, 0), (-1, -1), 7.5),
        ('GRID', (0, 0), (-1, -1), 0.4, colors.grey),
    ]))
    story.append(gt)
    story.append(Spacer(1, 8))

    for fig_name in ('phase18_val_by_trial.png', 'phase18_joint_plane.png', 'phase18_discovery_attrition.png'):
        fp = Path(out_dir) / fig_name
        if fp.exists():
            story.append(Image(str(fp), width=480, height=260))
            story.append(Spacer(1, 6))

    story.append(Paragraph(
        'Data credits: ESA/Gaia/DPAC (Gaia DR4); OGLE-IV Early Warning System (Udalski et al. 2015), '
        'Galactic Disk Microlensing (Mroz et al. 2020), BLG errorbars (Skowron et al. 2016), and OCVS. '
        'Historical Phases 1-17 (v0.17.0) frozen modules and NO-GO verdicts remain unchanged.',
        body_st,
    ))
    doc.build(story)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p18_work')
    ap.add_argument('--out-dir', default=str(ROOT / '03_validation/phase18'))
    ap.add_argument('--unit-tests-passed', action='store_true')
    args = ap.parse_args()

    W = Path(args.work_dir).resolve()
    O = Path(args.out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)
    V = W / '03_validation/phase18/blind'
    DISC = W / '03_validation/phase18/discovery'

    meta = json.loads((V / 'lock_meta.json').read_text())
    audit = json.loads((W / '03_validation/phase18/audit.json').read_text())
    xsum = json.loads((W / '03_validation/phase18/acquisition/crossmatch_summary.json').read_text())
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    vs = pd.read_csv(V / 'val_scores.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
    ds = pd.read_csv(DISC / 'discovery_scores.csv', dtype={'source_id': str, 'event': str}, low_memory=False)

    vs['cand_b'] = vs['candidate'].astype(str).str.lower().eq('true')
    ds['cand_b'] = ds['candidate'].astype(str).str.lower().eq('true')
    ds['nm_b'] = ds['near_miss'].astype(str).str.lower().eq('true')

    val_ellis = subset_stats(vs[vs.truth.eq('ellis')], 'VAL_SKY Ellis (r4+r5+r6)', int(draws.truth.eq('ellis').sum()))
    val_syn_ne = subset_stats(vs[~vs.truth.isin(['ellis', 'observed'])], 'VAL_SKY Synthetic Non-Ellis', int((~draws.truth.isin(['ellis', 'observed'])).sum()))
    val_real_gd = subset_stats(vs[vs.suite.eq('real_gd')], 'VAL_SKY Real OGLE_GD (observed)', int(draws.suite.eq('real_gd').sum()))
    val_ocvs = subset_stats(vs[vs.suite.eq('real_ocvs')], 'VAL_SKY Real OCVS Variables', int(draws.suite.eq('real_ocvs').sum()))
    disc_st = subset_stats(ds, 'DISCOVERY Real OGLE+Gaia', int(meta['discovery_sources']))

    # Combined real microlensing (DISCOVERY + VAL_SKY GD observed)
    comb_real = pd.concat([
        ds[['source_id', 'candidate', 'status']],
        vs.loc[vs.suite.eq('real_gd'), ['source_id', 'candidate', 'status']],
    ], ignore_index=True)
    all_real_micro = subset_stats(comb_real, 'All Real OGLE+Gaia Microlensing', int(meta['n_microlensing_total']))

    # Per-decade Ellis recovery
    decades = {}
    for dec in ('r4_ellis', 'r5_ellis', 'r6_ellis'):
        decades[dec] = subset_stats(vs[vs.trial.eq(dec)], dec, int(draws.trial.eq(dec).sum()))

    # Per-trial breakdown
    by_trial = []
    for tr in sorted(draws.trial.unique()):
        st = subset_stats(vs[vs.trial.eq(tr)], tr, int(draws.trial.eq(tr).sum()))
        st['trial'] = tr
        by_trial.append(st)

    # Gate checks (strict, honest, zero weakening!)
    n_decades_nonzero = sum(decades[d]['candidates'] > 0 for d in ('r4_ellis', 'r5_ellis', 'r6_ellis'))
    tech_cond = dict(
        unit_tests_pass=bool(args.unit_tests_passed),
        blind_complete=bool(len(vs) == len(draws) and len(ds) == int(meta['discovery_sources'])),
        zero_errors_unevaluable=bool(val_ellis['errors_unevaluable'] == 0 and val_syn_ne['errors_unevaluable'] == 0 and val_real_gd['errors_unevaluable'] == 0 and val_ocvs['errors_unevaluable'] == 0),
        zero_synthetic_non_ellis_flags=bool(val_syn_ne['candidates'] == 0),
        zero_ocvs_variable_flags=bool(val_ocvs['candidates'] == 0),
        nonzero_ellis_two_decades=bool(n_decades_nonzero >= 2),
        zero_unexplained_gd_flags=bool(val_real_gd['candidates'] == 0),
        integrity_audit_pass=bool(audit['lock_verified'] and audit['missing_arrays'] == 0 and audit['arrays_reconstructed'] == audit['draws']),
    )
    tech_gate = 'PASS' if all(tech_cond.values()) else 'FAIL'

    real_cands = pd.concat([
        ds[ds.cand_b].assign(sample='DISCOVERY'),
        vs[vs.suite.eq('real_gd') & vs.cand_b].assign(sample='VAL_SKY_GD'),
    ], ignore_index=True)
    disc_gate = 'GO_FOR_FOLLOWUP' if (tech_gate == 'PASS' and len(real_cands) > 0) else 'NULL'

    # Save candidate / near-miss / summary CSVs
    real_cands.to_csv(O / 'candidates.csv', index=False)
    ds[ds.nm_b].sort_values('dchi2_joint_point', ascending=False).to_csv(O / 'near_misses.csv', index=False)
    vs[vs.cand_b & ~vs.truth.eq('ellis')].to_csv(O / 'val_false_flags.csv', index=False)
    pd.DataFrame([val_ellis, val_syn_ne, val_real_gd, val_ocvs, disc_st, all_real_micro, *decades.values()]).to_csv(O / 'summary.csv', index=False)

    results = dict(
        version='Phase 18 (v0.18.0)',
        technical_gate=tech_gate,
        discovery_gate=disc_gate,
        technical_conditions=tech_cond,
        lock_meta=meta,
        crossmatch_summary=xsum,
        audit=audit,
        val_ellis=val_ellis,
        val_ellis_decades=decades,
        val_syn_non_ellis=val_syn_ne,
        val_real_gd=val_real_gd,
        val_ocvs=val_ocvs,
        discovery=disc_st,
        all_real_microlensing=all_real_micro,
        n_real_candidates=int(len(real_cands)),
        n_discovery_near_misses=int(ds.nm_b.sum()),
        discovery_errors_unevaluable=int(ds.status.ne('evaluated').sum()),
        discovery_reject_stage_counts=ds.reject_stage.value_counts().to_dict(),
        discovery_in_gaia_vari_microlensing=int(ds.in_gaia_vari_microlensing.sum()) if 'in_gaia_vari_microlensing' in ds.columns else 0,
        by_trial=by_trial,
    )
    (O / 'RESULTS.json').write_text(json.dumps(results, indent=2) + '\n')

    make_figures(O, vs, ds, by_trial)
    build_pdf(O / 'Phase18_Validation_And_Search_Report.pdf', 'Phase 18 — Joint OGLE-IV + Gaia DR4 Ellis Wormhole Search', results, by_trial, O)

    # Markdown report
    if len(real_cands):
        headline_md = f"**Real-data result:** {len(real_cands)} CANDIDATE(S) FOUND — SEE SECTION 0 BELOW (follow-up required before any astrophysical discovery claim)."
    else:
        headline_md = (
            f"**Real-data result:** EXPLICIT NULL — 0 surviving candidates across "
            f"{all_real_micro['scored']} real OGLE-IV + Gaia DR4 microlensing events "
            f"({disc_st['scored']} DISCOVERY + {val_real_gd['scored']} VAL_SKY_GD) "
            f"and {val_ocvs['scored']} real OCVS variable controls."
        )
    lines = [
        '# Phase 18 — Joint OGLE-IV + Gaia DR4 Ellis Wormhole Search',
        '',
        headline_md,
        f"**Blind VAL_SKY Technical Gate:** `{tech_gate}` ({sum(tech_cond.values())}/{len(tech_cond)}).",
        f"**FWER Threshold (alpha=0.01, N={meta['n_microlensing_total']}):** `dchi2_joint >= {meta['delta_chi2_min_locked']:.3f}`.",
        "**Historical Phases 1–17 (`v0.17.0`):** preserved untouched (Gaia-only Survey Gate remains `NO-GO`).",
        '',
    ]
    if len(real_cands):
        lines += ['## 0. Surviving Candidate(s) — Follow-Up Required', '']
        for cr in real_cands.to_dict('records'):
            lines += [
                f"### {cr.get('event')} / Gaia DR4 `{cr.get('source_id')}` (`{cr.get('sample')}`)",
                f"- Coords (ICRS): RA={cr.get('ra', float('nan')):.6f}, Dec={cr.get('dec', float('nan')):.6f}, l={cr.get('glon', float('nan')):.3f}, b={cr.get('glat', float('nan')):.3f}",
                f"- Epochs: N_I={cr.get('n_I')}, N_G={cr.get('n_G')}, N_AL={cr.get('n_AL')}, visits={cr.get('n_visits')}",
                f"- Per-signature: dchi2_I_null={cr.get('dchi2_I_null', float('nan')):.2f}, dchi2_G_null={cr.get('dchi2_G_null', float('nan')):.2f}, dchi2_AL_null={cr.get('dchi2_AL_null', float('nan')):.2f}, thetaE={cr.get('ellis_thetaE', float('nan')):.3f} mas",
                f"- Model comparisons: dchi2_joint_point={cr.get('dchi2_joint_point', float('nan')):.2f}, dchi2_joint_pt_trend={cr.get('dchi2_joint_pt_trend', float('nan')):.2f}, dbic_smooth={cr.get('dbic_smooth_bump_dip_tied', float('nan')):.2f}, dbic_double_pt={cr.get('dbic_double_point_proxy', float('nan')):.2f}, dbic_orbit={cr.get('dbic_point_plus_orbit', float('nan')):.2f}",
                f"- Systematics: ruwe={cr.get('gaia_ruwe')}, nss={cr.get('gaia_nss')}, ipd_gof_harm={cr.get('gaia_ipd_gof_harm_amp')}, neighbors_2\"={cr.get('n_neighbors_2arcsec')}, sep={cr.get('sep_match_arcsec')}\"",
                '',
            ]
    lines += [
        '## 1. Summary Table',
        '| Subset | Scored/Planned | Candidates | Err/Uneval | Rate | 95% UB (IID) | 95% UB (Cluster) |',
        '| --- | ---: | ---: | ---: | ---: | ---: | ---: |',
    ]
    for s in (val_ellis, val_syn_ne, val_real_gd, val_ocvs, disc_st, all_real_micro):
        rs = f"{100*s['rate']:.2f}%" if np.isfinite(s['rate']) else 'n/a'
        lines.append(f"| {s['subset']} | {s['scored']}/{s['planned']} | {s['candidates']} | {s['errors_unevaluable']} | {rs} | {100*s['upper95_iid']:.3f}% | {100*s['upper95_cluster']:.3f}% |")
    lines += [
        '',
        '## 2. Ellis Sensitivity by Throat-Radius Decade (VAL_SKY, chromatic blending)',
        '| Decade Trial | Recovered / Scored | Completeness | 95% CI |',
        '| --- | ---: | ---: | ---: |',
    ]
    for dec in ('r4_ellis', 'r5_ellis', 'r6_ellis'):
        d = decades[dec]
        rs = f"{100*d['rate']:.2f}%" if np.isfinite(d['rate']) else 'n/a'
        lines.append(f"| `{dec}` | {d['candidates']}/{d['scored']} | {rs} | [{100*d['ci95_lo']:.2f}%, {100*d['ci95_hi']:.2f}%] |")
    lines += [
        '',
        '## 3. Blind VAL_SKY Per-Trial Breakdown',
        '| Trial | Scored/Planned | Flagged | Err/Uneval | 95% UB (IID) |',
        '| --- | ---: | ---: | ---: | ---: |',
    ]
    for r in by_trial:
        lines.append(f"| `{r['trial']}` | {r['scored']}/{r['planned']} | {r['candidates']} | {r['errors_unevaluable']} | {100*r['upper95_iid']:.3f}% |")
    lines += ['', '## 4. Technical Gate Conditions']
    for k, v in tech_cond.items():
        lines.append(f"- {'PASS' if v else 'FAIL'}: `{k}`")
    lines += ['', '## 5. DISCOVERY Locked Gate Attrition']
    for st, cnt in results['discovery_reject_stage_counts'].items():
        lines.append(f'- `{st}`: {cnt}')
    lines += [
        '',
        f'## 6. Integrity Audit',
        f"- Lock verified: `{audit['lock_verified']}`",
        f"- Arrays reconstructed (`rtol=1e-8, atol=1e-8`): `{audit['arrays_reconstructed']}/{audit['draws']}` (missing: `{audit['missing_arrays']}`, max abs err: `{audit['max_abs_err']:.3e}`)",
        f"- CV tables verified: `{audit['cv_tables_verified']}`",
        '',
        '## 7. Data Credits & Limitations',
        '- ESA/Gaia/DPAC — https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/',
        '- OGLE-IV EWS (Udalski et al. 2015), Galactic Disk Microlensing (Mróz et al. 2020), BLG errorbars (Skowron et al. 2016), OCVS (Soszyński et al.).',
        '- Synthetic injections on `VAL_SKY_GD` use point-lens-subtracted residual backgrounds to avoid artificial double-bump collisions; real `observed` trials are 100% untouched.',
        '- OGLE-IV EWS selects microlensing-like brightenings (not an unbiased all-sky survey); rate bounds apply strictly to the searched crossmatched OGLE+Gaia cohort.',
    ]
    (O / 'REPORT.md').write_text('\n'.join(lines) + '\n')
    print('P18 REPORT BUILT:', tech_gate, disc_gate, f'cands={len(real_cands)}', flush=True)


if __name__ == '__main__':
    main()
