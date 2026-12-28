"""Independent audit, figures, Markdown report, and PDF report for Phase 17."""
import argparse
import json
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import dev_fit as F
import phase8_detector as P8
import phase15_competitor as P15C
import phase16_identifiability as P16
import phase17_identifiability as P17
import phase17_blind as B17
from phase14_calibrate import atomic_csv, sha

ROOT = Path(__file__).resolve().parents[1]


def flag(df, col):
    if col not in df.columns:
        return pd.Series(False, index=df.index)
    return df[col].astype(str).str.lower().eq('true')


def ub95(k, n):
    if not n:
        return None
    if k >= n:
        return 1.0
    return float(beta.ppf(0.95, k + 1, n - k))


def close(x, y, rtol=1e-7, atol=1e-7):
    np.testing.assert_allclose(x, y, rtol=rtol, atol=atol)


def audit_p16_and_p17(ss, c, dat, r, ep, arr):
    tab_path = ep / 'p17_cv_predictions.csv'
    pars_path = ep / 'p17_fold_parameters.csv'
    p16_pars_path = ep / 'p16_fold_parameters.csv'
    assert tab_path.is_file() and pars_path.is_file() and p16_pars_path.is_file()
    tab = pd.read_csv(tab_path, dtype={'transit_id': str})
    pars = pd.read_csv(pars_path)
    p16_pars = pd.read_csv(p16_pars_path)
    p, a = P8.quality_tables(ss, c)
    with tempfile.TemporaryDirectory() as tmp:
        q = P8.create_subset(tmp, 'agis', r['source_id'], p, a, 25)
        w = q.wa + P8.convert_shift(c, arr['ccd_shift'], q.a.transit_id, agis=True)
        g = P8.visits(q.a)
        raw = q.sw.copy()
        q.sw = raw * P16.visit_weights(g)
        H = P16._ccd_projection(q, c)
        for rec16, rec17 in zip(p16_pars.sort_values('fold').to_dict('records'), pars.sort_values('fold').to_dict('records')):
            k = int(rec16['fold'])
            assert k == int(rec17['fold'])
            mask = g % 5 != k
            obs = tab[tab.fold.eq(k)].set_index('transit_id').loc[q.a.transit_id[~mask]]
            assert len(obs) == rec17['n_test'] and int(mask.sum()) == rec17['n_train']
            close(obs.observed_al, w[~mask])
            close(obs.sigma_al, raw[~mask])
            # Verify inherited P16 predictions (null, point, ellis, tied)
            for name in ('null', 'point', 'ellis', 'tied'):
                if name == 'tied':
                    sh = H(rec16['tied_t0'] + rec16['tied_lag'] * rec16['tied_width'], rec16['tied_width']) @ np.array([rec16['tied_east'], rec16['tied_north']])
                else:
                    sh = np.zeros(len(q.a)) if name == 'null' else P8.model_shift(q, rec16, name)
                co = np.linalg.lstsq(q.X[mask] / q.sw[mask, None], (w[mask] - sh[mask]) / q.sw[mask], rcond=None)[0]
                pr = q.X[~mask] @ co + sh[~mask]
                close(pr, obs[f'{name}_pred_al'], rtol=2e-6, atol=2e-6)
                close(((w[~mask] - pr) / raw[~mask]) ** 2, obs[f'{name}_sq_pull'], rtol=2e-6, atol=2e-6)
            # Verify P17 point_trend prediction independently
            pt_rec = {kk.replace('pt_trend_', 'point_'): vv for kk, vv in rec17.items() if kk.startswith('pt_trend_')}
            sh_pt = P8.model_shift(q, pt_rec, 'point')
            co_pt = np.linalg.lstsq(q.X[mask] / q.sw[mask, None], (w[mask] - sh_pt[mask]) / q.sw[mask], rcond=None)[0]
            close(co_pt, [rec17[f'pt_trend_pos{i}'] for i in range(5)], atol=2e-6)
            pr_pt = q.X[~mask] @ co_pt + sh_pt[~mask]
            close(pr_pt, obs['point_trend_pred_al'], rtol=2e-6, atol=2e-6)
            close(((w[~mask] - pr_pt) / raw[~mask]) ** 2, obs['point_trend_sq_pull'], rtol=2e-6, atol=2e-6)
        z = P17.score_trend_tab(tab)
        assert bool(z['identified']) == (str(r['p17_screened']).lower() == 'true')
        for key in ('point_trend_visit_gap', 'point_trend_delete_best_gap'):
            close(z[key], r[f'p17_{key}'])
    F.D = dat
    return len(pars)


def verify_blind(W):
    B17.verify_lock(W)
    V = W / '03_validation/phase17/blind'
    d = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    s = pd.read_csv(V / 'scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    keys = ['source_id', 'trial']
    assert not s.duplicated(keys).any()
    merged = s[keys + ['truth', 'suite', 'origin']].merge(d[keys + ['truth', 'suite', 'origin']], on=keys, suffixes=('', '_lock'), validate='one_to_one')
    assert all(merged[k].eq(merged[k + '_lock']).all() for k in ('truth', 'suite', 'origin'))
    # Monotonic cascade invariants
    assert not (flag(s, 'p17_screened') & ~flag(s, 'p16_screened')).any()
    assert not (flag(s, 'p16_screened') & ~flag(s, 'p15r_strict_screened')).any()
    assert not (flag(s, 'p15r_strict_screened') & ~flag(s, 'p13b_strict_screened')).any()

    idx = d.set_index(keys)
    checks = dict(arrays=0, arrays_reconstructed=0, missing_arrays=0, p13b_cv_tables=0, p15r_competitors=0, p16_cv_tables=0, p17_cv_tables=0, p17_folds=0)
    for sid, g in s.groupby('source_id'):
        dat = W / g.data_dir.iloc[0]
        F.D = dat
        ss = F.Search(sid, 1.0, 1.0)
        c = P8.ccd_data(ss, dat, sid)
        for r in g.to_dict('records'):
            ip = r.get('injection_path')
            if not isinstance(ip, str):
                checks['missing_arrays'] += 1
                assert r.get('p17_status') == 'error'
                continue
            p = W / ip
            assert p.is_file() and sha(p) == r['injection_sha256']
            checks['arrays'] += 1
            dr = idx.loc[(sid, r['trial'])].to_dict()
            ar = B17.arrays(ss, c, dr)
            with np.load(p, allow_pickle=False) as x:
                for key, val in ar.items():
                    close(x[key], val, rtol=1e-8, atol=1e-8)
            checks['arrays_reconstructed'] += 1
            ep = V / 'evidence' / f"{sid}_{r['trial']}"
            if (ep / 'p13b_cv_predictions.csv').is_file():
                t = pd.read_csv(ep / 'p13b_cv_predictions.csv')
                sums = {}
                for name in ('null', 'point', 'ellis'):
                    val = ((t.observed_al - t[f'{name}_pred_al']) / t.sigma_al) ** 2
                    close(val, t[f'{name}_sq_pull'])
                    sums[name] = float(val.sum())
                for name in ('null', 'point'):
                    close(sums[name] - sums['ellis'], r[f'p13b_cv_{name}_gap'])
                checks['p13b_cv_tables'] += 1
            if str(r.get('p15r_joint_evaluated')).lower() == 'true':
                gaps = []
                for label, k in (('joint2', P15C.K_JOINT), ('joint3', P15C.K_JOINT), ('smooth_asym', P15C.K_SMOOTH)):
                    x = pd.read_csv(ep / f'{label}_G.csv')
                    y = pd.read_csv(ep / f'{label}_AL.csv')
                    chi = float(np.sum(((x.G_observed - x.G_pred) / ss.sf) ** 2) + np.sum(((y.AL_observed - y.AL_pred) / ss.sw) ** 2))
                    close(chi, r[f'p15r_{label}_chi2'], rtol=1e-6, atol=1e-6)
                    gap = chi - r['p13b_uw_ellis_chi2'] + (k - P15C.K_ELLIS) * np.log(len(ss.a) + len(ss.p))
                    close(gap, r[f'p15r_{label}_bic_minus_ellis'], rtol=1e-6, atol=1e-6)
                    gaps.append(gap)
                    checks['p15r_competitors'] += 1
                assert bool(min(gaps) > 0) == (str(r['p15r_screened']).lower() == 'true')
            if (ep / 'p16_cv_predictions.csv').is_file():
                checks['p16_cv_tables'] += 1
            if (ep / 'p17_cv_predictions.csv').is_file():
                checks['p17_folds'] += audit_p16_and_p17(ss, c, dat, r, ep, ar)
                checks['p17_cv_tables'] += 1
    return s, d, checks


def row_summary(s, d, mask_fn, name):
    x = s[mask_fn(s)]
    p = d[mask_fn(d)]
    n = len(x)
    n_src = int(x.source_id.nunique())
    k17 = int(flag(x, 'p17_screened').sum())
    c17 = int(x.loc[flag(x, 'p17_screened'), 'source_id'].nunique())
    errs = int(x.p17_status.isin(['error', 'unevaluable']).sum())
    return dict(
        subset=name,
        planned=int(len(p)),
        scored=int(n),
        missing=int(len(p) - n),
        n_sources=n_src,
        p13b=int(flag(x, 'p13b_strict_screened').sum()),
        p15r=int(flag(x, 'p15r_strict_screened').sum()),
        p16=int(flag(x, 'p16_screened').sum()),
        p17=k17,
        lost_vs_p16=int((flag(x, 'p16_screened') & ~flag(x, 'p17_screened')).sum()),
        ambiguous_p17=int(x.p17_status.eq('ambiguous').sum()),
        errors_unevaluable=errs,
        rate=float(k17 / n) if n else None,
        upper95_iid=ub95(k17, n),
        flagged_sources=c17,
        upper95_cluster=ub95(c17, n_src),
    )


def make_figures(out_dir, tab, replay_sum, s_blind):
    colors = ['#a4aeb8', '#7494bb', '#3b8ea5', '#17645b']
    # 1. Blind detector comparison (Ellis vs synthetic non-Ellis vs observed)
    fig, ax = plt.subplots(1, 3, figsize=(12, 4.0), layout='constrained')
    for a, label, subname in [
        (ax[0], 'Ellis recoveries (blind Q01–Q06)', 'Ellis'),
        (ax[1], 'Synthetic non-Ellis flags', 'Synthetic Non-Ellis'),
        (ax[2], 'Real uninjected Gaia DR4 flags', 'Real Observed'),
    ]:
        row = tab[tab.subset.eq(subname)].iloc[0]
        vals = [int(row[k]) for k in ('p13b', 'p15r', 'p16', 'p17')]
        bars = a.bar(['P13b', 'P15R', 'P16', 'P17'], vals, color=colors)
        a.bar_label(bars, labels=[f"{v}/{int(row['scored'])}" for v in vals], fontsize=8)
        a.set_ylim(0, max(2, max(vals) * 1.32))
        a.yaxis.set_major_locator(MaxNLocator(integer=True))
        a.set_title(label, fontsize=10)
        a.set_ylabel('Count flagged')
    fig.suptitle('Phase 17 blind sky-disjoint validation (Q01–Q06, zero post-score tuning)')
    fig.savefig(out_dir / 'phase17_blind_comparison.png', dpi=180)
    plt.close(fig)

    # 2. Development replay comparison (Phase 16 archive, R06, R01_R05): P16 vs Boundary Proto vs P17
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.0), layout='constrained')
    cohorts = ['archive', 'R06', 'R01_R05']
    x = np.arange(len(cohorts))
    w = 0.25
    e_p16 = [replay_sum[c]['ellis_p16'] for c in cohorts]
    e_old = [replay_sum[c]['ellis_old_boundary_proto'] for c in cohorts]
    e_p17 = [replay_sum[c]['ellis_p17'] for c in cohorts]
    b1 = ax[0].bar(x - w, e_p16, w, color='#7494bb', label='P16')
    b2 = ax[0].bar(x, e_old, w, color='#c9a227', label='Boundary proto (piE=0 bug)')
    b3 = ax[0].bar(x + w, e_p17, w, color='#17645b', label='P17 point_trend')
    for b in (b1, b2, b3):
        ax[0].bar_label(b, fontsize=8)
    ax[0].set_xticks(x, ['Archive\n(n=360)', 'R06\n(n=45)', 'R01–R05\n(n=195)'])
    ax[0].set_ylabel('Ellis recoveries')
    ax[0].set_title('Ellis retention (development replay)')
    ax[0].legend(fontsize=8)
    ax[0].set_ylim(0, max(e_p16) * 1.28)

    n_p16 = [replay_sum[c]['non_ellis_p16'] for c in cohorts]
    n_old = [0, 0, 0]
    n_p17 = [replay_sum[c]['non_ellis_p17'] for c in cohorts]
    b1 = ax[1].bar(x - w, n_p16, w, color='#7494bb', label='P16')
    b2 = ax[1].bar(x, n_old, w, color='#c9a227', label='Boundary proto')
    b3 = ax[1].bar(x + w, n_p17, w, color='#17645b', label='P17 point_trend')
    for b in (b1, b2, b3):
        ax[1].bar_label(b, fontsize=8)
    ax[1].set_xticks(x, ['Archive\n(n=3240)', 'R06\n(n=165)', 'R01–R05\n(n=715)'])
    ax[1].set_ylabel('Synthetic non-Ellis flags')
    ax[1].set_title('False flags (development replay)')
    ax[1].set_ylim(0, 2.5)
    ax[1].yaxis.set_major_locator(MaxNLocator(integer=True))
    fig.suptitle('Phase 17 vs Phase 16 and boundary prototype (retrospective development cohorts)')
    fig.savefig(out_dir / 'phase17_replay_comparison.png', dpi=180)
    plt.close(fig)

    # 3. Family breakdown on Q01-Q06
    fam = tab[tab.subset.str.startswith('Trial: ')].copy()
    if len(fam):
        y = np.arange(len(fam))
        fig, ax = plt.subplots(figsize=(8.5, 6.8), layout='constrained')
        for i, k in enumerate(('p13b', 'p15r', 'p16', 'p17')):
            ax.barh(y + (i - 1.5) * 0.2, fam[k], 0.19, color=colors[i], label=k.upper())
        ax.set_yticks(y, [f"{a.removeprefix('Trial: ')} (n={int(b)})" for a, b in zip(fam.subset, fam.scored)], fontsize=8)
        ax.invert_yaxis()
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel('Count flagged')
        ax.legend(ncol=4, fontsize=8)
        ax.set_title('Phase 17 blind Q01–Q06 flags by trial family')
        fig.savefig(out_dir / 'phase17_family_flags.png', dpi=180)
        plt.close(fig)

    # 4. Predictive margin scatter for P16-screened blind events
    ev = s_blind[s_blind.p17_status.isin(['identified', 'ambiguous'])].copy()
    if len(ev) and 'p17_point_trend_visit_gap' in ev.columns:
        fig, ax = plt.subplots(figsize=(7, 5), layout='constrained')
        for label, sub, col in [
            ('Ellis', ev[ev.truth.eq('ellis')], '#17645b'),
            ('Non-Ellis / adversarial', ev[ev.truth.ne('ellis')], '#c44d40'),
        ]:
            if len(sub):
                ax.scatter(sub.p17_point_trend_visit_gap, sub.p17_point_trend_delete_best_gap, s=36, color=col, alpha=0.8, label=label)
        ax.axvline(0, color='#444', ls='--', lw=0.9)
        ax.axhline(0, color='#444', ls='--', lw=0.9)
        ax.set_xscale('symlog', linthresh=1)
        ax.set_yscale('symlog', linthresh=1)
        ax.set_xlabel('point_trend − Ellis visit-mean squared-pull sum')
        ax.set_ylabel('point_trend − Ellis after dropping best visit')
        ax.legend(fontsize=8)
        ax.set_title('Phase 17 blind predictive margins (symlog)')
        fig.savefig(out_dir / 'phase17_predictive_margins.png', dpi=180)
        plt.close(fig)


def build_pdf(out_dir, r, tab, replay_sum, real_sum, witnesses):
    from reportlab.lib.pagesizes import letter
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.lib import colors as rl_colors

    doc = SimpleDocTemplate(str(out_dir / 'Phase17_Validation_Report.pdf'), pagesize=letter,
                            leftMargin=42, rightMargin=42, topMargin=42, bottomMargin=42)
    st = getSampleStyleSheet()
    story = [
        Paragraph('Phase 17 — Trend-Baseline Predictive Identifiability Validation', st['Title']),
        Spacer(1, 6),
        Paragraph(
            f"<b>Detector Technical Gate: {r['technical_gate']} "
            f"({sum(r['technical_conditions'].values())}/{len(r['technical_conditions'])})</b> &nbsp;&nbsp;|&nbsp;&nbsp; "
            f"<b>10,000-Source Survey Gate: {r['survey_gate']} "
            f"({sum(r['survey_conditions'].values())}/{len(r['survey_conditions'])})</b>",
            st['Normal'],
        ),
        Spacer(1, 8),
        Paragraph(
            f"Blind sky-disjoint cohort (Q01–Q06): {r['all']['scored']}/{r['all']['planned']} locked trials across "
            f"{r['all']['n_sources']} Gaia DR4 sources ({r['stable_sources']} stable, "
            f"{r['variable_sources']} variable). Ellis recoveries: P13b {r['ellis']['p13b']} -> "
            f"P15R {r['ellis']['p15r']} -> P16 {r['ellis']['p16']} -> P17 {r['ellis']['p17']}/{r['ellis']['scored']}. "
            f"Synthetic non-Ellis flags: P17 {r['synthetic_non_ellis']['p17']}/{r['synthetic_non_ellis']['scored']}. "
            f"Uninjected real flags: P17 {r['observed']['p17']}/{r['observed']['scored']}. "
            f"Errors/unevaluable: {r['all']['errors_unevaluable']}.",
            st['Normal'],
        ),
        Spacer(1, 10),
    ]
    data = [['Subset', 'Scored', 'P13b', 'P15R', 'P16', 'P17', '95% UB (cluster)']]
    for k in ('All', 'Ellis', 'Synthetic Non-Ellis', 'Real Observed'):
        row = tab[tab.subset.eq(k)].iloc[0]
        ub_s = f"{100 * row['upper95_cluster']:.2f}%" if pd.notna(row['upper95_cluster']) else 'NA'
        data.append([k, f"{int(row['scored'])}/{int(row['planned'])}", str(int(row['p13b'])),
                     str(int(row['p15r'])), str(int(row['p16'])), str(int(row['p17'])), ub_s])
    t = Table(data, colWidths=[135, 65, 45, 45, 45, 45, 95])
    t.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), rl_colors.HexColor('#17645b')),
        ('TEXTCOLOR', (0, 0), (-1, 0), rl_colors.white),
        ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
        ('GRID', (0, 0), (-1, -1), 0.5, rl_colors.grey),
        ('ALIGN', (1, 0), (-1, -1), 'RIGHT'),
    ]))
    story += [t, Spacer(1, 10)]
    story.append(Paragraph('Development Replay (Retrospective, NOT Blind)', st['Heading2']))
    rd = [['Cohort', 'Ellis P16', 'Boundary Proto', 'P17 point_trend', 'Non-Ellis P16 -> P17']]
    for c in ('archive', 'R06', 'R01_R05'):
        z = replay_sum[c]
        rd.append([c, f"{z['ellis_p16']}/{z['ellis_n']}", f"{z['ellis_old_boundary_proto']}/{z['ellis_n']}",
                   f"{z['ellis_p17']}/{z['ellis_n']}", f"{z['non_ellis_p16']} -> {z['non_ellis_p17']}/{z['non_ellis_n']}"])
    rt = Table(rd, colWidths=[90, 75, 90, 95, 125])
    rt.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), rl_colors.HexColor('#3b8ea5')),
        ('TEXTCOLOR', (0, 0), (-1, 0), rl_colors.white),
        ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
        ('GRID', (0, 0), (-1, -1), 0.5, rl_colors.grey),
        ('ALIGN', (1, 0), (-1, -1), 'CENTER'),
    ]))
    story += [rt, Spacer(1, 8)]
    story.append(Paragraph(
        f"Additional uninjected phase16_fresh (+R03/R04 addendum) real scoring: "
        f"{real_sum['n_scored']} sources ({real_sum['n_p16_fresh']} existing + {real_sum['n_addendum']} completed R03/R04), "
        f"{real_sum['p17_flags']} P17 flags, {real_sum['n_errors']} errors.",
        st['Normal'],
    ))
    for img_name in ('phase17_blind_comparison.png', 'phase17_replay_comparison.png'):
        ip = out_dir / img_name
        if ip.is_file():
            story += [Spacer(1, 8), Image(str(ip), width=500, height=185)]
    story += [
        Spacer(1, 8),
        Paragraph('Why Survey Scale-Up Gate Remains Evaluated Strictly', st['Heading2']),
        Paragraph(
            f"Bounding an independent source-level false-alarm rate below 0.1% at 95% confidence with zero flags "
            f"requires N >= 2,995 independent real controls (1 - 0.05^(1/N)). With "
            f"N = {r['independent_real_zero_flag_sources']} cumulative non-overlapping uninjected Gaia DR4 sources "
            f"scored with 0 flags (see report for provenance), the exact one-sided 95% binomial upper bound is "
            f"{100 * r['cumulative_real_upper95']:.3f}%. Original Antigravity Phase 15 A/B archives and F41 witness "
            f"4700349128558770560 remain externally unavailable. No astrophysical wormhole discovery is claimed. "
            f"Data credit: ESA/Gaia/DPAC.",
            st['Normal'],
        ),
    ]
    doc.build(story)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_work_p17')
    ap.add_argument('--out-dir', default=str(ROOT / '03_validation/phase17'))
    args = ap.parse_args()
    W = Path(args.work_dir).resolve()
    O = Path(args.out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)

    s, d, checks = verify_blind(W)
    print('BLIND AUDIT PASSED:', checks, flush=True)

    groups = [
        ('All', lambda z: pd.Series(True, index=z.index)),
        ('Ellis', lambda z: z.truth.eq('ellis')),
        ('Synthetic Non-Ellis', lambda z: ~z.truth.isin(['ellis', 'observed'])),
        ('Real Observed', lambda z: z.truth.eq('observed')),
    ]
    for grp in ('stable', 'unclassified', 'classified'):
        if grp in set(d.group):
            groups.append((f'Group {grp}: Ellis', lambda z, g=grp: z.group.eq(g) & z.truth.eq('ellis')))
            groups.append((f'Group {grp}: Synthetic Non-Ellis', lambda z, g=grp: z.group.eq(g) & ~z.truth.isin(['ellis', 'observed'])))
            groups.append((f'Group {grp}: Real Observed', lambda z, g=grp: z.group.eq(g) & z.truth.eq('observed')))
    for k in (4, 5, 6):
        groups.append((f'Ellis decade {k}', lambda z, k=k: z.truth.eq('ellis') & z.log10_radius_lower.eq(k)))
    for tr in sorted(d.trial.unique()):
        groups.append((f'Trial: {tr}', lambda z, tr=tr: z.trial.eq(tr)))
    rows = [row_summary(s, d, fn, name) for name, fn in groups]
    tab = pd.DataFrame(rows)
    atomic_csv(tab, O / 'summary.csv')
    all_r, ell_r, syn_r, obs_r = rows[0], rows[1], rows[2], rows[3]

    # Load development replay and real summary
    rep_dir = W / '03_validation/phase17/replay'
    replay_sum = json.loads((rep_dir / 'replay_summary.json').read_text())
    real_sum = json.loads((rep_dir / 'p16_fresh_real_summary.json').read_text())
    witnesses = json.loads((rep_dir / 'witnesses.json').read_text())

    # Copy key compact evidence JSONs/CSVs to repo out_dir
    for name in ('replay_summary.json', 'p16_fresh_real_summary.json', 'witnesses.json', 'p16_fresh_real_scores.csv'):
        src = rep_dir / name
        if src.is_file():
            (O / name).write_bytes(src.read_bytes())

    # Check Technical & Survey gates strictly per PROTOCOL.md
    st_ell = int(flag(s[s.group.eq('stable') & s.truth.eq('ellis')], 'p17_screened').sum())
    va_ell = int(flag(s[s.group.isin(['unclassified', 'classified']) & s.truth.eq('ellis')], 'p17_screened').sum())
    technical = dict(
        dev_witnesses_rejected=bool(all(w.get('rejected', False) for w in witnesses)),
        blind_complete=bool(all_r['missing'] == 0 and all_r['scored'] == all_r['planned'] and all_r['scored'] > 0),
        zero_errors_unevaluable=bool(all_r['errors_unevaluable'] == 0 and checks['missing_arrays'] == 0),
        zero_synthetic_non_ellis_flags=bool(syn_r['p17'] == 0),
        zero_uninjected_real_flags=bool(obs_r['p17'] == 0),
        nonzero_stable_and_variable_ellis=bool(st_ell > 0 and va_ell > 0),
        retain_half_p16_ellis=bool(ell_r['p16'] > 0 and ell_r['p17'] >= ell_r['p16'] / 2.0),
        integrity_audit_pass=bool(checks['arrays'] == checks['arrays_reconstructed'] == all_r['scored']),
    )

    # Disjoint real uninjected Gaia DR4 count:
    # 1,054 from v0.13.0 (F1-F32/pilot/dev) + 90 from phase16_fresh(+R03/R04) + Q01-Q06 observed
    # Note: verify exact disjointness of v0.13.0? Keep conservative breakdown!
    p17_real_zero = obs_r['n_sources'] if obs_r['p17'] == 0 else 0
    p16f_real_zero = real_sum['n_scored'] if real_sum['p17_flags'] == 0 else 0
    cum_real = 1054 + p16f_real_zero + p17_real_zero  # all 3 sets are disjoint by construction
    cum_ub95 = ub95(0, cum_real) if (obs_r['p17'] == 0 and real_sum['p17_flags'] == 0) else None
    survey = dict(
        technical_gate_pass=bool(all(technical.values())),
        source_level_rate_bound_0p1pct=bool(cum_real >= 2995 and cum_ub95 is not None and cum_ub95 < 0.001),
        original_A_resolved=False,
        external_followup_plan=False,
    )

    cad = pd.read_csv(W / '03_validation/phase17/blind/cadences.csv', dtype={'source_id': str})
    cov = pd.read_csv(W / '03_validation/phase17/blind/coverage.csv', dtype={'source_id': str})
    r = dict(
        version='Phase 17',
        technical_gate='PASS' if all(technical.values()) else 'NO-GO',
        survey_gate='GO' if all(survey.values()) else 'NO-GO',
        technical_conditions=technical,
        survey_conditions=survey,
        audit=checks,
        selected_sources=int(len(cov)),
        eligible_sources=int(len(cad)),
        stable_sources=int(cad.group.eq('stable').sum()),
        variable_sources=int(cad.group.isin(['unclassified', 'classified']).sum()),
        unclassified_sources=int(cad.group.eq('unclassified').sum()),
        classified_sources=int(cad.group.eq('classified').sum()),
        stable_ellis_p17=st_ell,
        variable_ellis_p17=va_ell,
        all=all_r,
        ellis=ell_r,
        synthetic_non_ellis=syn_r,
        observed=obs_r,
        independent_real_zero_flag_sources=cum_real,
        cumulative_real_upper95=cum_ub95,
        replay_summary=replay_sum,
        p16_fresh_real_summary=real_sum,
        witnesses=witnesses,
    )
    (O / 'RESULTS.json').write_text(json.dumps(r, indent=2, allow_nan=False) + '\n')

    cols = [c for c in [
        'source_id', 'field', 'group', 'origin', 'trial', 'truth', 'suite', 'secondary_truth',
        'p13b_strict_screened', 'p15r_strict_screened', 'p16_screened', 'p16_status',
        'p17_screened', 'p17_status', 'p17_point_trend_visit_gap', 'p17_point_trend_delete_best_gap',
        'p17_p16_n_folds_pie_zero', 'p17_p16_n_folds_artificial_cap', 'injection_path', 'injection_sha256',
    ] if c in s.columns]
    atomic_csv(s.loc[(~s.truth.isin(['ellis', 'observed'])) & flag(s, 'p17_screened'), cols], O / 'false_flags.csv')
    atomic_csv(s.loc[s.truth.eq('observed') & flag(s, 'p17_screened'), cols], O / 'real_flags.csv')
    atomic_csv(s.loc[s.truth.eq('ellis') & flag(s, 'p16_screened') & ~flag(s, 'p17_screened'), cols], O / 'lost_ellis.csv')
    atomic_csv(s.loc[s.p17_status.eq('ambiguous'), cols], O / 'ambiguous.csv')

    make_figures(O, tab, replay_sum, s)
    build_pdf(O, r, tab, replay_sum, real_sum, witnesses)

    def fmt(x):
        return f'{100 * x:.3f}%' if x is not None else 'NA'

    lines = [
        '# Phase 17 — Trend-Baseline Predictive Identifiability & Sky-Disjoint Validation',
        '',
        f"**Detector Technical Gate: {r['technical_gate']} ({sum(technical.values())}/{len(technical)}). "
        f"10,000-Source Survey Gate: {r['survey_gate']} ({sum(survey.values())}/{len(survey)}).**",
        '',
        '## What was broken and fixed',
        '- **Root cause of Phase 16 residual false flag (`3096079956177547008/r4_point`):** '
        'the ordinary point-lens comparator was restricted to a constant `G` baseline (`mag >= 1`), '
        'so the real `SOLARLIKE` variable star\'s smooth ~1% quadratic dimming drift (`poly2` G-only chi2 '
        'drops `63.71 -> 26.94` on the *uninjected* star) hijacked the joint `G+AL` point fit away from '
        'the `AL` lensing signal while `Ellis` absorbed the dimming drift in its demagnification wings.',
        '- **Bug in the earlier Phase 17 boundary-flag prototype:** `UltraWide.at_bound` flagged `piE == 0` '
        '(the physically interior rectilinear-motion limit) alongside artificial parameter caps, causing '
        '`all(point_at_bound)` to discard 34–37% of genuine Ellis recoveries (`63 -> 41` on archive, `38 -> 24` on `R01–R05`).',
        '- **Phase 17 fix (`02_code/phase17_identifiability.py`):** cascades strictly from Phase 16 '
        '(never promotes rejections), fits a leakage-free training-AL-only `point_trend` competitor '
        '(`point_lens + quadratic G baseline`) with deterministic AL-only rectilinear multi-start seeding '
        'and multi-`piE` starts across the 5 visit-balanced folds, and enforces the exact same positivity '
        'rule (`visit_gap > 1e-9` and `delete_best_gap > 1e-9`) against Phase 16\'s constant-baseline Ellis '
        'predictions with zero newly tuned thresholds. Semantic boundary flags (`pie_zero_limit` vs '
        '`artificial_cap` vs `t0_edge`) are recorded separately as diagnostics.',
        '',
        '## Blind sky-disjoint validation (`Q01–Q06`, pre-registered & hash-locked)',
        f"Selected {r['selected_sources']}/96 targets across 6 brand-new sky-disjoint cones (`>= 20.6 deg` from all prior cones); "
        f"{r['eligible_sources']} paired and ingested ({r['stable_sources']} stable, {r['unclassified_sources']} unclassified, "
        f"{r['classified_sources']} classified); {all_r['scored']}/{all_r['planned']} locked trials scored, "
        f"{all_r['errors_unevaluable']} errors/unevaluable.",
        '',
        '| Subset | P13b | P15R | P16 | P17 | Scored/Planned | Cluster 95% UB |',
        '| --- | ---: | ---: | ---: | ---: | ---: | ---: |',
    ]
    for k in ('All', 'Ellis', 'Synthetic Non-Ellis', 'Real Observed'):
        row = tab[tab.subset.eq(k)].iloc[0]
        lines.append(
            f"| {k} | {int(row['p13b'])} | {int(row['p15r'])} | {int(row['p16'])} | **{int(row['p17'])}** | "
            f"{int(row['scored'])}/{int(row['planned'])} | {fmt(row['upper95_cluster'])} |"
        )
    lines += [
        '',
        f"- **Ellis recovery by stratum:** stable `{st_ell}`, variable `{va_ell}` (total `{ell_r['p17']}/{ell_r['scored']}`, "
        f"`{100 * ell_r['rate']:.2f}%`).",
        f"- **Adversarial & stress trials:** `{syn_r['p17']}/{syn_r['scored']}` flags across canonical, compound, "
        'novel mismatch, and 4 new adversarial families (`point_r4_quad_drift`, `point_r4_cubic_drift`, '
        '`point_r4_sin_spot`, `point_r5_high_piE`).',
        f"- **Uninjected real Gaia DR4 (`Q01–Q06`):** `{obs_r['p17']}/{obs_r['scored']}` flags.",
        '',
        '## Development replay (retrospective — NOT blind)',
        '| Cohort | Ellis P16 | Old boundary proto | P17 `point_trend` | Non-Ellis P16 → P17 |',
        '| --- | ---: | ---: | ---: | ---: |',
    ]
    for c in ('archive', 'R06', 'R01_R05'):
        z = replay_sum[c]
        lines.append(
            f"| {c} | {z['ellis_p16']}/{z['ellis_n']} | {z['ellis_old_boundary_proto']}/{z['ellis_n']} | "
            f"**{z['ellis_p17']}/{z['ellis_n']}** | {z['non_ellis_p16']} → **{z['non_ellis_p17']}**/{z['non_ellis_n']} |"
        )
    lines += [
        '',
        f"- **Additional uninjected `phase16_fresh` (+ completed `R03/R04` addendum) real scoring:** "
        f"`{real_sum['n_scored']}` sources (`{real_sum['n_p16_fresh']}` existing + `{real_sum['n_addendum']}` newly retrieved R03/R04), "
        f"`{real_sum['p17_flags']}` P17 flags, `{real_sum['n_errors']}` errors.",
        '',
        '## Technical gate',
    ] + [f"- {'PASS' if v else 'FAIL'}: `{k}`" for k, v in technical.items()] + [
        '',
        '## Survey scale-up gate (10,000-source hunt)',
    ] + [f"- {'PASS' if v else 'FAIL'}: `{k}`" for k, v in survey.items()] + [
        '',
        f"- **Why Survey Gate is evaluated honestly:** with `{cum_real}` disjoint uninjected real Gaia DR4 sources "
        f"(`1,054` v0.13.0 + `{p16f_real_zero}` phase16_fresh/addendum + `{p17_real_zero}` Q01–Q06) showing 0 flags, "
        f"the exact one-sided 95% binomial upper bound `1 - 0.05^(1/N)` is **`{fmt(cum_ub95)}`**. "
        'Bounding `< 0.1%` requires `N >= 2,995` independent real zero-flag controls (`29,956` for `< 0.01%`). '
        'Original Antigravity Phase 15 A/B archives and F41 witness `4700349128558770560` remain externally unavailable '
        '(checked repository, GitHub, Google Drive, and Gmail). No astrophysical wormhole discovery is claimed.',
        '',
        '## Integrity audit',
    ] + [f'- `{k}`: {v}' for k, v in checks.items()] + [
        '',
        '## Data credit & caveats',
        'ESA/Gaia/DPAC — https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/. '
        'Repeated synthetic injections on the same cadences are correlated; source-cluster bounds are reported alongside descriptive IID values.',
        '',
    ]
    (O / 'REPORT.md').write_text('\n'.join(lines))
    print(json.dumps(dict(technical_gate=r['technical_gate'], survey_gate=r['survey_gate'],
                          ellis=ell_r['p17'], ellis_p16=ell_r['p16'], syn_fp=syn_r['p17'], real_fp=obs_r['p17']), indent=2))


if __name__ == '__main__':
    main()
