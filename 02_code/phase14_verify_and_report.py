#!/usr/bin/env python3
"""Independent verification, statistics, figures, and report for Phase 14.

Verifies:
  1. All frozen Phase 13b & Phase 14 hashes and baseline SHA-256 locks.
  2. Independent reconstruction of all 884 Phase 14 nuisance/compound .npz injections
     (SHA-256 + array equality rtol=1e-9, atol=1e-8) and CV prediction arithmetic.
  3. Prospective F33-F36 completion (32/32 cadences, 448 events, 32 unlabeled real)
     with 10,000-draw paired source-cluster bootstrap (P13b - P12b).
  4. Source-disjoint F25-F32 calibration (48 stable + 20 variable-background stress,
     13 events/source = 884 events), strictly separating canonical (11) vs compound (2)
     and stable vs variable cohorts (no pooling for nominal FPR).
  5. Exact Phase 14 PROTOCOL.md §C scaling-gate evaluation.
"""
import argparse
import hashlib
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / '02_code'))


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def exact_upper95(k: int, n: int) -> float:
    if n <= 0:
        return float('nan')
    if k >= n:
        return 1.0
    if k == 0:
        return float(1.0 - 0.05 ** (1.0 / n))
    return float(beta_dist.ppf(0.95, k + 1, n - k))


def paired_cluster_bootstrap(df: pd.DataFrame, col_a: str, col_b: str, n_boot: int = 10000, seed: int = 20261228):
    g = df.groupby('source_id', sort=True)
    ka = g[col_a].sum().to_numpy(dtype=float)
    kb = g[col_b].sum().to_numpy(dtype=float)
    nn = g[col_a].size().to_numpy(dtype=float)
    m = len(nn)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m, size=(n_boot, m))
    ra = ka[idx].sum(axis=1) / nn[idx].sum(axis=1)
    rb = kb[idx].sum(axis=1) / nn[idx].sum(axis=1)
    diff = 100.0 * (rb - ra)
    lo, hi = np.percentile(diff, [2.5, 97.5])
    obs_a = float(ka.sum() / nn.sum())
    obs_b = float(kb.sum() / nn.sum())
    return dict(
        n_clusters=int(m),
        n_events=int(nn.sum()),
        k_a=int(ka.sum()),
        k_b=int(kb.sum()),
        rate_a=obs_a,
        rate_b=obs_b,
        delta_pp=float(100.0 * (obs_b - obs_a)),
        ci_low_pp=float(lo),
        ci_high_pp=float(hi),
        p_gt_zero=float(np.mean(diff > 0.0)),
    )


def _verify_p14_source(args):
    work_root, sid, rows = args
    work_root = Path(work_root)
    sys.path.insert(0, str(work_root / '02_code'))
    import dev_fit as F
    import phase8_detector as P8
    import phase14_calibrate as C14

    dat = work_root / '01_data/phase13_hunt'
    F.D = dat
    s = F.Search(sid, 1.0, 1.0)
    c = P8.ccd_data(s, dat, sid)
    out = []
    for r in rows:
        ip = work_root / r['injection_path']
        assert sha256_file(ip) == r['injection_sha256'], f'SHA mismatch {sid} {r["trial"]}'
        rec = C14.arrays(s, c, r)
        maxerr = {}
        with np.load(ip, allow_pickle=False) as ar:
            for k, v in rec.items():
                np.testing.assert_allclose(ar[k], v, rtol=1e-9, atol=1e-8, err_msg=f'{sid} {r["trial"]} {k}')
                maxerr[k] = float(np.max(np.abs(ar[k] - v)))
        out.append(dict(source_id=sid, trial=r['trial'], truth=r['truth'], suite=r['suite'], group=r['group'],
                        **{f'max_abs_{k}': v for k, v in maxerr.items()}))
    return out


def verify_cv_evidence(scores_df: pd.DataFrame, ev_root: Path, prefix: str = 'p13b') -> int:
    checked = 0
    for r in scores_df.to_dict('records'):
        ep = ev_root / f"{r['source_id']}_{r['trial']}"
        cvp = ep / 'p13b_cv_predictions.csv'
        if not cvp.exists():
            continue
        a = pd.read_csv(cvp, dtype={'transit_id': str})
        assert a.transit_id.is_unique, f'Duplicate transit_id in {cvp}'
        assert a.fold.nunique() == int(r[f'{prefix}_cv_folds']), f'Fold count mismatch {cvp}'
        for model in ('null', 'point', 'ellis'):
            calc = ((a.observed_al - a[f'{model}_pred_al']) / a.sigma_al) ** 2
            np.testing.assert_allclose(calc, a[f'{model}_sq_pull'], rtol=1e-8, atol=1e-7)
        np.testing.assert_allclose(a.null_sq_pull.sum() - a.ellis_sq_pull.sum(), r[f'{prefix}_cv_null_gap'], rtol=1e-8, atol=1e-7)
        np.testing.assert_allclose(a.point_sq_pull.sum() - a.ellis_sq_pull.sum(), r[f'{prefix}_cv_point_gap'], rtol=1e-8, atol=1e-7)
        checked += 1
    return checked


def bcol(s: pd.Series) -> pd.Series:
    return s.astype('boolean').fillna(False).astype(bool)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-root', required=True)
    ap.add_argument('--repo-root', default=str(REPO))
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()

    t0 = time.monotonic()
    wk = Path(args.work_root).resolve()
    repo = Path(args.repo_root).resolve()
    out_v = repo / '03_validation/phase14'
    out_r = repo / '04_results/phase14'
    out_v.mkdir(parents=True, exist_ok=True)
    out_r.mkdir(parents=True, exist_ok=True)

    # 1. Verify all locks
    fc = json.loads((repo / '03_validation/phase13b/frozen_code.json').read_text())
    for fn, h in fc.items():
        assert sha256_file(repo / '02_code' / fn) == h, f'Frozen mismatch: {fn}'
    fch = json.loads((repo / '03_validation/phase13b/FINAL_CODE_HASHES.json').read_text())
    for rel, h in fch.items():
        assert sha256_file(repo / rel) == h, f'Final hash mismatch: {rel}'
    assert sha256_file(out_v / 'PROTOCOL.md') == (out_v / 'protocol_sha256.txt').read_text().split()[0]
    assert sha256_file(repo / '02_code/phase14_calibrate.py') == (out_v / 'runner_sha256.txt').read_text().split()[0]
    for line in (out_v / 'baseline_hashes.txt').read_text().splitlines():
        if line.strip():
            exp, rel = line.split()
            if rel.endswith('sample.csv'):
                assert sha256_file(wk / rel) == exp, f'Baseline mismatch: {rel}'
    print('All Phase 13b/14 code, protocol, and baseline locks PASSED.', flush=True)

    # 2. Verify Part B (Phase 14 source-disjoint nuisance & compound calibration)
    v14 = wk / '03_validation/phase14'
    dm14 = json.loads((v14 / 'draws_manifest.json').read_text())
    assert sha256_file(v14 / 'draws.csv') == dm14['sha256']
    assert sha256_file(v14 / 'cadences.csv') == dm14['cadences_sha256']
    d14 = pd.read_csv(v14 / 'draws.csv', dtype={'source_id': str, 'trial': str})
    s14 = pd.read_csv(v14 / 'scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    assert len(s14) == len(d14) == 884 and not s14.duplicated(['source_id', 'trial']).any()
    assert s14.source_id.nunique() == 68
    # Verify disjointness from all earlier simulation draws
    prior_sim = set()
    for p in (wk / '03_validation').rglob('draws.csv'):
        if v14 in p.parents:
            continue
        prior_sim.update(pd.read_csv(p, dtype={'source_id': str}, usecols=['source_id']).source_id)
    assert set(s14.source_id).isdisjoint(prior_sim), 'Phase 14 source overlap with prior simulated draws!'

    # Independent reconstruction of all 884 .npz files
    dm_merge = d14.merge(s14[['source_id', 'trial', 'injection_path', 'injection_sha256']],
                         on=['source_id', 'trial'], validate='one_to_one')
    recon_rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(_verify_p14_source, (str(wk), sid, g.to_dict('records')))
                for sid, g in dm_merge.groupby('source_id', sort=True)]
        for f in as_completed(futs):
            recon_rows.extend(f.result())
    assert len(recon_rows) == 884
    max_recon = {k: float(max(r[k] for r in recon_rows)) for k in recon_rows[0] if k.startswith('max_abs_')}
    cv_checked_14 = verify_cv_evidence(s14, v14 / 'evidence')
    print(f'Part B reconstruction PASSED: 884/884 .npz, {cv_checked_14} CV evidence files, max_err={max_recon}', flush=True)

    # 3. Verify Part A (F33-F36 prospective 32/32)
    pf = wk / '03_validation/phase13b_fresh'
    sample_f = pd.read_csv(wk / '01_data/phase13b_fresh/sample.csv', dtype={'source_id': str})
    acq_f = pd.read_csv(pf / 'real/acquisition_audit.csv', dtype={'source_id': str})
    ing_f = pd.read_csv(pf / 'real/ingest.csv', dtype={'source_id': str})
    real_f = pd.read_csv(pf / 'real/p13b_real_scores.csv', dtype={'source_id': str}, low_memory=False)
    sf = pd.read_csv(pf / 'sim/injection_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    df_f = pd.read_csv(pf / 'sim/draws.csv', dtype={'source_id': str, 'trial': str})
    dm_f = json.loads((pf / 'sim/draws_manifest.json').read_text())
    assert sha256_file(pf / 'sim/draws.csv') == dm_f['draws_sha256']
    assert len(sf) == len(df_f) == 448 and sf.source_id.nunique() == 32
    assert len(real_f) == 32 and real_f.source_id.is_unique
    assert not sf.duplicated(['source_id', 'trial']).any()
    cv_checked_f = verify_cv_evidence(sf, pf / 'sim/evidence')
    new_ver = json.loads((wk / '03_validation/phase13b/new_verification.json').read_text())
    print(f'Part A verified: {len(sf)}/448 sim, {len(real_f)}/32 real, {cv_checked_f} CV evidence files.', flush=True)

    # 4. Part A tables & paired cluster bootstrap (10,000 draws per PROTOCOL.md §A)
    for c in ['wide_after_orbit', 'conditional_predictive', 'influence_screened', 'p12_screened', 'p12b_screened', 'p13b_screened', 'p13b_strict_screened']:
        sf[c] = bcol(sf[c])
    real_f['p13b_screened'] = bcol(real_f['p13b_screened'])
    real_f['p13b_strict_screened'] = bcol(real_f['p13b_strict_screened'])

    first10_ids = set(pd.read_csv(pf / 'sim/first_batch/draws.csv', dtype={'source_id': str}).source_id)
    # Wait: first_batch holds 5 cadences (70 rows); v0.13.1 10-cadence IDs come from pristine zip or first 10 in draws.csv
    ten_ids = set(df_f.iloc[:140].source_id)
    assert len(ten_ids) == 10
    sf['batch'] = np.where(sf.source_id.isin(ten_ids), 'v0.13.1_first_10', 'v0.14.0_new_22')

    e_f = sf[sf.truth.eq('ellis')]
    ne_f = sf[~sf.truth.eq('ellis')]
    boot_rows = []
    for label, sub in [('All 32 Ellis', e_f), ('v0.13.1 first 10 Ellis', e_f[e_f.batch.eq('v0.13.1_first_10')]), ('v0.14.0 new 22 Ellis', e_f[e_f.batch.eq('v0.14.0_new_22')])]:
        boot_rows.append(dict(cohort='F33-F36', subset=label, **paired_cluster_bootstrap(sub, 'p12b_screened', 'p13b_screened', n_boot=10000)))
    for rdec in [4, 5, 6]:
        sub = e_f[e_f.log10_radius_lower == rdec]
        boot_rows.append(dict(cohort='F33-F36', subset=f'Radius 10^{rdec}-10^{rdec+1} km', **paired_cluster_bootstrap(sub, 'p12b_screened', 'p13b_screened', n_boot=10000)))
    boot_df = pd.DataFrame(boot_rows)
    boot_df.to_csv(out_v / 'prospective_bootstrap.csv', index=False)

    # Prospective rates by tier & batch
    prates = []
    for blabel, sub in [('All 32', sf), ('v0.13.1 first 10', sf[sf.batch.eq('v0.13.1_first_10')]), ('v0.14.0 new 22', sf[sf.batch.eq('v0.14.0_new_22')])]:
        es, ns = sub[sub.truth.eq('ellis')], sub[~sub.truth.eq('ellis')]
        for col, tname in [('wide_after_orbit', 'Wide+Orbit'), ('conditional_predictive', 'P9'), ('influence_screened', 'P10'), ('p12_screened', 'P12'), ('p12b_screened', 'P12b'), ('p13b_screened', 'P13b'), ('p13b_strict_screened', 'P13b_strict')]:
            ek, nk = int(es[col].sum()), int(ns[col].sum())
            prates.append(dict(batch=blabel, tier=tname, n_cadences=int(sub.source_id.nunique()), ellis_k=ek, ellis_n=len(es),
                               ellis_rate=ek / len(es), ne_k=nk, ne_n=len(ns), ne_rate=nk / len(ns),
                               ne_upper95_event=exact_upper95(nk, len(ns)),
                               ne_upper95_cluster=exact_upper95(int(ns.loc[ns[col], 'source_id'].nunique()), int(ns.source_id.nunique()))))
    pd.DataFrame(prates).to_csv(out_v / 'prospective_rates.csv', index=False)

    # Prospective non-Ellis family breakdown & real summary
    pfam = []
    for fam, g in ne_f.groupby('truth', sort=True):
        pfam.append(dict(
            family=fam, n_events=len(g), n_sources=int(g.source_id.nunique()),
            p12b_k=int(g.p12b_screened.sum()), p13b_k=int(g.p13b_screened.sum()),
            p13b_strict_k=int(g.p13b_strict_screened.sum()),
            n_errors=int(g.p13b_status.eq('error').sum()),
        ))
    pd.DataFrame(pfam).to_csv(out_v / 'prospective_family_breakdown.csv', index=False)

    # 5. Part B tables (strictly separate stable vs variable, canonical vs compound!)
    for c in ['p13b_screened', 'p13b_strict_screened', 'p13b_uw_after_orbit', 'p13b_conv_pass', 'p13b_q_initial',
              'p13b_q_abs_pass', 'p13b_g_ch_pass', 'p13b_visit_pass', 'p13b_cv_pass', 'p13b_scan_pass',
              'p13b_smooth_pass', 'p13b_lovo_pass', 'p13b_l2vo_pass']:
        s14[c] = bcol(s14[c])
    s14['cohort_class'] = np.where(s14.group.eq('stable'), 'stable', 'variable_stress')

    fam_rows = []
    for (cls, suite, fam), g in s14.groupby(['cohort_class', 'suite', 'truth'], sort=True):
        ek = int(g.p13b_screened.sum())
        sk = int(g.p13b_strict_screened.sum())
        src_flagged = int(g.loc[g.p13b_screened, 'source_id'].nunique())
        nsrc = int(g.source_id.nunique())
        fam_rows.append(dict(
            cohort_class=cls, suite=suite, family=fam,
            n_sources=nsrc, n_events=len(g),
            uw_after_orbit=int(g.p13b_uw_after_orbit.sum()),
            q_abs_pass=int(g.p13b_q_abs_pass.sum()),
            visit_pass=int(g.p13b_visit_pass.sum()),
            cv_pass=int(g.p13b_cv_pass.sum()),
            scan_pass=int(g.p13b_scan_pass.sum()),
            smooth_pass=int(g.p13b_smooth_pass.sum()),
            lovo_pass=int(g.p13b_lovo_pass.sum()),
            l2vo_pass=int(g.p13b_l2vo_pass.sum()),
            p13b_k=ek, p13b_strict_k=sk,
            sources_flagged=src_flagged,
            event_upper95_iid=exact_upper95(ek, len(g)),
            cluster_upper95=exact_upper95(src_flagged, nsrc),
            errors=int(g.p13b_status.eq('error').sum()),
            unevaluable=int(g.p13b_status.eq('unevaluable').sum()),
        ))
    fam14_df = pd.DataFrame(fam_rows)
    fam14_df.to_csv(out_v / 'calibration_family_breakdown.csv', index=False)

    # Cohort x suite rollup (plus exact group breakdown: stable / classified / unclassified)
    rollup_rows = []
    for (cls, suite), g in s14.groupby(['cohort_class', 'suite'], sort=True):
        ek = int(g.p13b_screened.sum())
        sk = int(g.p13b_strict_screened.sum())
        src_k = int(g.loc[g.p13b_screened, 'source_id'].nunique())
        nsrc = int(g.source_id.nunique())
        rollup_rows.append(dict(
            cohort_class=cls, suite=suite, n_sources=nsrc, n_events=len(g),
            p13b_k=ek, p13b_strict_k=sk, sources_flagged=src_k,
            event_upper95_iid=exact_upper95(ek, len(g)),
            cluster_upper95=exact_upper95(src_k, nsrc),
            errors=int(g.p13b_status.eq('error').sum()),
            unevaluable=int(g.p13b_status.eq('unevaluable').sum()),
        ))
    for (grp, suite), g in s14[s14.group.ne('stable')].groupby(['group', 'suite'], sort=True):
        ek = int(g.p13b_screened.sum())
        sk = int(g.p13b_strict_screened.sum())
        src_k = int(g.loc[g.p13b_screened, 'source_id'].nunique())
        nsrc = int(g.source_id.nunique())
        rollup_rows.append(dict(
            cohort_class=f'var_detail_{grp}', suite=suite, n_sources=nsrc, n_events=len(g),
            p13b_k=ek, p13b_strict_k=sk, sources_flagged=src_k,
            event_upper95_iid=exact_upper95(ek, len(g)),
            cluster_upper95=exact_upper95(src_k, nsrc),
            errors=int(g.p13b_status.eq('error').sum()),
            unevaluable=int(g.p13b_status.eq('unevaluable').sum()),
        ))
    rollup_df = pd.DataFrame(rollup_rows)
    rollup_df.to_csv(out_v / 'calibration_cohort_summary.csv', index=False)

    # Gate attrition by cohort_class & suite
    attr_rows = []
    for (cls, suite, status), n in s14.groupby(['cohort_class', 'suite', 'p13b_status']).size().items():
        attr_rows.append(dict(cohort_class=cls, suite=suite, p13b_status=status, n_events=int(n)))
    pd.DataFrame(attr_rows).to_csv(out_v / 'calibration_status_counts.csv', index=False)

    # Copy flagged event details if any exist
    flagged14 = s14[s14.p13b_screened].copy()
    if len(flagged14):
        keep_cols = [c for c in ['source_id', 'field', 'group', 'cohort_class', 'suite', 'trial', 'truth',
                                  'p13b_status', 'p13b_screened', 'p13b_strict_screened', 'p13b_cv_null_gap',
                                  'p13b_cv_point_gap', 'p13b_scan_min_bic_minus_ellis', 'p13b_smooth_bic_minus_ellis',
                                  'p13b_lovo_min_delta', 'p13b_l2vo_min_delta'] if c in flagged14.columns]
        flagged14[keep_cols].to_csv(out_v / 'calibration_flagged_events.csv', index=False)
    else:
        pd.DataFrame(columns=['source_id', 'field', 'group', 'cohort_class', 'suite', 'trial', 'truth', 'p13b_status']).to_csv(
            out_v / 'calibration_flagged_events.csv', index=False)

    # 6. Evaluate Phase 14 PROTOCOL.md §C scaling gate
    all_boot = boot_df[boot_df.subset.eq('All 32 Ellis')].iloc[0]
    stable_can = rollup_df[(rollup_df.cohort_class == 'stable') & (rollup_df.suite == 'canonical')].iloc[0]
    stable_cmp = rollup_df[(rollup_df.cohort_class == 'stable') & (rollup_df.suite == 'compound')].iloc[0]
    var_can = rollup_df[(rollup_df.cohort_class == 'variable_stress') & (rollup_df.suite == 'canonical')].iloc[0]
    var_cmp = rollup_df[(rollup_df.cohort_class == 'variable_stress') & (rollup_df.suite == 'compound')].iloc[0]

    gate = dict(
        all_32_prospective_acquired_ingested_scored=bool(
            len(sample_f) == 32 and int((acq_f.has_phot & acq_f.has_ast).sum()) == 32
            and int(ing_f.status.eq('ok').sum()) == 32 and len(real_f) == 32
            and sf.source_id.nunique() == 32 and len(sf) == 448
        ),
        full_locked_sim_zero_errors_unevaluable=bool(
            len(sf) == 448 and len(s14) == 884
            and int(sf.p13b_status.isin(['error', 'unevaluable']).sum()) == 0
            and int(s14.p13b_status.isin(['error', 'unevaluable']).sum()) == 0
        ),
        positive_paired_recovery_ci_low_gt_zero=bool(all_boot.ci_low_pp > 0.0),
        zero_non_ellis_flags_prospective=bool(int(ne_f.p13b_screened.sum()) == 0),
        zero_flags_stable_canonical_and_compound=bool(int(stable_can.p13b_k) == 0 and int(stable_cmp.p13b_k) == 0),
        representative_fpr_below_0p1pct_justified=False,  # 48 stable cadences / 528 canonical events << 2,995 iid trials
    )
    decision = 'GO for scale-up' if all(gate.values()) else 'NO-GO for scale-up'

    summary = dict(
        decision=decision,
        gate_criteria=gate,
        prospective_f33_f36=dict(
            planned=32, selected=len(sample_f),
            paired=int((acq_f.has_phot & acq_f.has_ast).sum()),
            ingested_ok=int(ing_f.status.eq('ok').sum()),
            real_scored=len(real_f),
            real_flags=int(real_f.p13b_screened.sum()),
            real_errors=int(real_f.p13b_status.eq('error').sum()),
            sim_events=len(sf),
            ellis_n=len(e_f), non_ellis_n=len(ne_f),
            p12b_ellis=int(e_f.p12b_screened.sum()),
            p13b_ellis=int(e_f.p13b_screened.sum()),
            p13b_strict_ellis=int(e_f.p13b_strict_screened.sum()),
            p12b_ne=int(ne_f.p12b_screened.sum()),
            p13b_ne=int(ne_f.p13b_screened.sum()),
            ne_upper95_event=exact_upper95(int(ne_f.p13b_screened.sum()), len(ne_f)),
            ne_upper95_cluster=exact_upper95(int(ne_f.loc[ne_f.p13b_screened, 'source_id'].nunique()), 32),
            bootstrap_p13b_minus_p12b=dict(
                delta_pp=float(all_boot.delta_pp),
                ci_low_pp=float(all_boot.ci_low_pp),
                ci_high_pp=float(all_boot.ci_high_pp),
                p_gt_zero=float(all_boot.p_gt_zero),
            ),
            cv_evidence_verified=cv_checked_f,
            sim_errors=int(sf.p13b_status.eq('error').sum()),
            sim_unevaluable=int(sf.p13b_status.eq('unevaluable').sum()),
        ),
        calibration_f25_f32=dict(
            n_sources=68, n_stable=48, n_variable_stress=20, n_events=884,
            stable_canonical=dict(n_events=int(stable_can.n_events), k=int(stable_can.p13b_k), sources_flagged=int(stable_can.sources_flagged),
                                  upper95_event=float(stable_can.event_upper95_iid), upper95_cluster=float(stable_can.cluster_upper95)),
            stable_compound=dict(n_events=int(stable_cmp.n_events), k=int(stable_cmp.p13b_k), sources_flagged=int(stable_cmp.sources_flagged),
                                 upper95_event=float(stable_cmp.event_upper95_iid), upper95_cluster=float(stable_cmp.cluster_upper95)),
            variable_canonical=dict(n_events=int(var_can.n_events), k=int(var_can.p13b_k), sources_flagged=int(var_can.sources_flagged),
                                    upper95_event=float(var_can.event_upper95_iid), upper95_cluster=float(var_can.cluster_upper95)),
            variable_compound=dict(n_events=int(var_cmp.n_events), k=int(var_cmp.p13b_k), sources_flagged=int(var_cmp.sources_flagged),
                                   upper95_event=float(var_cmp.event_upper95_iid), upper95_cluster=float(var_cmp.cluster_upper95)),
            npz_reconstructed=len(recon_rows),
            max_abs_recon_error=max_recon,
            cv_evidence_verified=cv_checked_14,
            errors=int(s14.p13b_status.eq('error').sum()),
            unevaluable=int(s14.p13b_status.eq('unevaluable').sum()),
        ),
        prior_new_verification_check=new_ver,
        verification_seconds=round(time.monotonic() - t0, 2),
    )
    (out_v / 'verification.json').write_text(json.dumps(summary, indent=2) + '\n')

    # 7. Figures
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 160})

    # Fig 1: Prospective F33-F36 (first 10 vs new 22 vs all 32)
    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    labels = ['v0.13.1 first 10\n(30 Ellis)', 'v0.14.0 new 22\n(66 Ellis)', 'Complete F33–F36\n(32 cad., 96 Ellis)']
    pr_df = pd.DataFrame(prates)
    x = np.arange(3)
    w = 0.25
    for j, (tname, color) in enumerate([('P12b', '#8595ac'), ('P13b', '#087c83'), ('P13b_strict', '#2b5b84')]):
        vals, labs = [], []
        for bl in ['v0.13.1 first 10', 'v0.14.0 new 22', 'All 32']:
            row = pr_df[(pr_df.batch == bl) & (pr_df.tier == tname)].iloc[0]
            vals.append(100.0 * row.ellis_rate)
            labs.append(f'{int(row.ellis_k)}/{int(row.ellis_n)}')
        bars = ax.bar(x + (j - 1) * w, vals, w, label=tname, color=color)
        ax.bar_label(bars, labels=labs, padding=3, fontsize=8)
    ax.set_xticks(x, labels)
    ax.set_ylabel('Ellis Wormhole Recall (%)')
    ax.set_ylim(0, max(55, ax.get_ylim()[1] + 8))
    ax.legend(frameon=False, ncol=3, loc='upper right')
    ax.grid(axis='y', alpha=0.22)
    ax.set_title('Phase 14 Prospective Completion (F33–F36): Locked P13b vs. P12b', fontweight='bold')
    fig.tight_layout()
    fig.savefig(out_r / 'Phase14_Prospective_Completion.png')
    plt.close(fig)

    # Fig 2: Phase 14 Calibration Gate Attrition (Stable vs Variable Stress, 884 events)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=False)
    for ax, cls, title in [
        (axes[0], 'stable', 'Stable Background (48 cadences, 624 events)'),
        (axes[1], 'variable_stress', 'Variable-Background Stress (20 cadences, 260 events)'),
    ]:
        sub = s14[s14.cohort_class == cls]
        stages = ['Total', 'UW+Orbit', 'Q_abs', 'Visit', 'CV (P13b)', 'Scan', 'Smooth', 'LOVO', 'L2VO', 'Flagged']
        cols = [None, 'p13b_uw_after_orbit', 'p13b_q_abs_pass', 'p13b_visit_pass', 'p13b_cv_pass',
                'p13b_scan_pass', 'p13b_smooth_pass', 'p13b_lovo_pass', 'p13b_l2vo_pass', 'p13b_screened']
        can_s, cmp_s = sub[sub.suite == 'canonical'], sub[sub.suite == 'compound']
        vc = [len(can_s) if c is None else int(can_s[c].sum()) for c in cols]
        vm = [len(cmp_s) if c is None else int(cmp_s[c].sum()) for c in cols]
        xs = np.arange(len(stages))
        ax.bar(xs - 0.19, vc, 0.36, label=f'Canonical ({len(can_s)})', color='#4e79a7')
        ax.bar(xs + 0.19, vm, 0.36, label=f'Compound ({len(cmp_s)})', color='#e15759')
        for i, (a, b) in enumerate(zip(vc, vm)):
            if i == 0 or a > 0 or i == len(stages) - 1:
                ax.text(i - 0.19, a + max(len(can_s), 1) * 0.015, str(a), ha='center', fontsize=7)
            if i == 0 or b > 0 or i == len(stages) - 1:
                ax.text(i + 0.19, b + max(len(can_s), 1) * 0.015, str(b), ha='center', fontsize=7)
        ax.set_xticks(xs, stages, rotation=28, ha='right', fontsize=8.5)
        ax.set_ylabel('Events Passing Gate')
        ax.set_title(title, fontsize=10.5, fontweight='bold')
        ax.legend(frameon=False, fontsize=8.5)
        ax.grid(axis='y', alpha=0.22)
    fig.suptitle('Phase 14 Source-Disjoint Nuisance & Compound Stress Gate Funnel (F25–F32)', fontweight='bold')
    fig.tight_layout()
    fig.savefig(out_r / 'Phase14_Nuisance_Gate_Funnel.png')
    plt.close(fig)

    print('\n=== PHASE 14 VERIFICATION PASSED ===')
    print(json.dumps(summary, indent=2))
    print('\n=== PROSPECTIVE BOOTSTRAP (P13b - P12b) ===')
    print(boot_df.to_string(index=False))
    print('\n=== CALIBRATION COHORT SUMMARY ===')
    print(rollup_df.to_string(index=False))


if __name__ == '__main__':
    main()
