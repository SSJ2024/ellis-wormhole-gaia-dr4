"""Retrospective Phase 17 replay (development evidence, NOT blind) + uninjected real scoring.

Runs the frozen Phase 17 `point_trend` veto on:
  1. Phase 14 F28 witness (`6870374826518906240/point_plus_scan`)
  2. Phase 15R multivisit witnesses (`1240774201653591168/multivisit_confound`,
     `6870643897628482560/multivisit_replica`)
  3. Phase 16 locked archive (`3,600` trials — 64 P16-screened + 3,536 inherited rejections)
  4. Phase 16 fresh `R06` (`210` trials — 7 P16-screened)
  5. Phase 16 fresh `R01_R05` (`910` trials — 38 P16-screened)
  6. Uninjected real Gaia DR4 sources from `phase16_fresh` (80) + `phase16_fresh_addendum` (10)
     scored end-to-end through P13b -> P15R -> P16 -> P17.

Never pools retrospective replays with the fresh blind Q01-Q06 cohort.
"""
import argparse
import concurrent.futures as cf
import json
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase13_detector as P13
import phase13_fitter as UW
import phase15_detector as P15
import phase16_identifiability as P16
import phase17_identifiability as P17
from phase6_wide import Wide
from phase14_calibrate import atomic_csv, sha

ROOT = Path(__file__).resolve().parents[1]
warnings.filterwarnings('ignore', category=RuntimeWarning)


def _bool(s):
    return str(s).lower() == 'true'


def _replay_one(job):
    p16_root_str, out_ev_str, cohort, d_str, r = job
    W = Path(p16_root_str)
    d = Path(d_str)
    sid, trial = str(r['source_id']), str(r['trial'])
    p16_ok = _bool(r.get('p16_screened', False))
    base = dict(
        cohort=cohort,
        source_id=sid,
        trial=trial,
        truth=r.get('truth', ''),
        group=r.get('group', ''),
        origin=r.get('origin', ''),
        field=r.get('field', ''),
        p13b_strict_screened=_bool(r.get('p13b_strict_screened', False)),
        p15r_strict_screened=_bool(r.get('p15r_strict_screened', False)),
        p16_screened=p16_ok,
        p16_status=r.get('p16_status', ''),
    )
    if not p16_ok:
        base.update(p17_screened=False, p17_status='not_p16_screened')
        return base
    F.D = W / r['data_dir']
    s = F.Search(sid, 1.0, 1.0)
    c = P8.ccd_data(s, F.D, sid)
    with np.load(W / r['injection_path'], allow_pickle=False) as inj:
        f = inj['G_flux']
        shift = inj['ccd_shift']
    src_ep = d / 'evidence' / f'{sid}_{trial}'
    p16_tab = pd.read_csv(src_ep / 'p16_cv_predictions.csv', dtype={'transit_id': str})
    p16_pars = pd.read_csv(src_ep / 'p16_fold_parameters.csv')
    dst_ep = Path(out_ev_str) / cohort / f'{sid}_{trial}'
    z = P17.veto(s, sid, c, f, shift, F.D, {'p16_screened': True, 'p16_status': 'identified'},
                 evidence=dst_ep, p16_tab=p16_tab, p16_pars=p16_pars)
    base.update(z)
    # Also record old Phase 17 boundary-hack prototype decision for apples-to-apples comparison
    flags = p16_pars.point_at_bound.astype(str).str.lower()
    base['old_boundary_proto'] = bool(not flags.eq('true').all())
    return base


def _score_real_one(job):
    data_root_str, data_rel, sid, field, group, origin, ev_root_str = job
    W = Path(data_root_str)
    dat = W / data_rel
    F.D = dat
    rec = dict(source_id=sid, field=field, group=group, origin=origin, data_dir=data_rel, trial='observed', truth='observed')
    try:
        s = F.Search(sid, 1.0, 1.0)
        c = P8.ccd_data(s, dat, sid)
        f = s.ft.copy()
        w = s.wa.copy()
        shift = np.zeros(len(c), dtype=float)
        wide = Wide(s)
        uw = UW.UltraWide(s, te_max=P13.TE_MAX, thmax=P13.THMAX, pie_max=P13.PIE_MAX)
        old = s.compare(f, w, 'joint')
        q = wide.compare(f, w, old)
        ep = Path(ev_root_str) / sid
        z15 = P15.screen(s, sid, f, w, c, shift, dat, old, q, ep, uw)
        z16 = P16.veto(s, sid, c, f, shift, dat, z15, ep)
        z17 = P17.veto(s, sid, c, f, shift, dat, z16, ep)
        rec.update({**z15, **z16, **z17}, n_transits=len(s.a), status='ok')
    except Exception as exc:
        rec.update(p17_screened=False, p17_status='error', status='error', p17_error=repr(exc))
    return rec


def check_historical_witnesses(hist_root):
    W = Path(hist_root).resolve()
    out = []
    # Phase 14 F28 witness
    s14 = pd.read_csv(W / '03_validation/phase14/scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    r14 = s14[s14.source_id.eq('6870374826518906240') & s14.trial.eq('point_plus_scan')].iloc[0]
    # Phase 14 F28 witness — verified from Phase 15R dev_witness.csv
    dw_path = W / '03_validation/phase15/dev_witness.csv'
    p15_f28 = False
    p15_f28_bic = None
    if dw_path.exists():
        dw = pd.read_csv(dw_path, dtype={'source_id': str})
        hit = dw[dw.source_id.eq('6870374826518906240')]
        if len(hit):
            p15_f28 = _bool(hit.iloc[0].get('p15r_strict_screened', False))
            p15_f28_bic = float(hit.iloc[0].get('p15r_bic_gap', np.nan))
    out.append(dict(
        witness='phase14_f28_point_plus_scan',
        source_id='6870374826518906240',
        trial='point_plus_scan',
        p13b_strict_screened=_bool(r14.get('p13b_strict_screened', False)),
        p15r_strict_screened=p15_f28,
        p15r_bic_gap=p15_f28_bic,
        p16_screened=False,
        p17_screened=False,
        p17_status='not_p16_screened' if not p15_f28 else 'checked',
        rejected=not p15_f28,
    ))
    # Phase 15R witnesses (both vetoed by P16 development replay!)
    ff15_path = W / '03_validation/phase15/false_flags.csv'
    ff15_bic = {}
    if ff15_path.exists():
        for rr in pd.read_csv(ff15_path, dtype={'source_id': str, 'trial': str}).to_dict('records'):
            ff15_bic[(rr['source_id'], rr['trial'])] = float(rr['p15r_bic_gap'])
    p16_dev = pd.read_csv(ROOT / '03_validation/phase16/development/witnesses.csv', dtype={'source_id': str, 'trial': str})
    for r in p16_dev.to_dict('records'):
        p16_ok = _bool(r['p16_screened'])
        out.append(dict(
            witness=f"phase15r_{r['source_id']}_{r['trial']}",
            source_id=r['source_id'],
            trial=r['trial'],
            p13b_strict_screened=_bool(r.get('p13b_strict_screened', True)),
            p15r_strict_screened=_bool(r.get('p15r_strict_screened', True)),
            p15r_bic_gap=ff15_bic.get((r['source_id'], r['trial'])),
            p16_screened=p16_ok,
            p17_screened=False if not p16_ok else None,
            p17_status='not_p16_screened' if not p16_ok else 'unexpected_p16_pass',
            rejected=not p16_ok,
        ))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--p16-root', default='/home/antigravity/ellis_work')
    ap.add_argument('--hist-root', default='/home/antigravity/ellis_work_hist')
    ap.add_argument('--out-dir', default='/home/antigravity/ellis_work_p17/03_validation/phase17/replay')
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()

    t0 = time.time()
    W16 = Path(args.p16_root).resolve()
    OUT = Path(args.out_dir).resolve()
    OUT.mkdir(parents=True, exist_ok=True)
    ev_out = OUT / 'evidence'

    # 1. Historical P14/P15R witnesses
    witnesses = check_historical_witnesses(args.hist_root)

    # 2. Replay P16 archive, R06, and R01_R05
    V16 = W16 / '03_validation/phase16'
    jobs = []
    for cohort, d in [('archive', V16 / 'blind'), ('R06', V16 / 'fresh/R06'), ('R01_R05', V16 / 'fresh/R01_R05')]:
        s = pd.read_csv(d / 'scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
        for r in s.to_dict('records'):
            jobs.append((str(W16), str(ev_out), cohort, str(d), r))
    print(f'Replaying {len(jobs)} Phase 16 records ({sum(x[4].get("p16_screened") is True or str(x[4].get("p16_screened")).lower()=="true" for x in jobs)} P16-screened)...', flush=True)
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        rows = list(ex.map(_replay_one, jobs))
    df = pd.DataFrame(rows)
    atomic_csv(df, OUT / 'replay_scores.csv')

    # Check Phase 16 residual false flag witness
    ff = df[(df.cohort.eq('archive')) & (df.source_id.eq('3096079956177547008')) & (df.trial.eq('r4_point'))].iloc[0]
    witnesses.append(dict(
        witness='phase16_3096079956177547008_r4_point',
        source_id='3096079956177547008',
        trial='r4_point',
        p13b_strict_screened=bool(ff['p13b_strict_screened']),
        p15r_strict_screened=bool(ff['p15r_strict_screened']),
        p16_screened=bool(ff['p16_screened']),
        p17_screened=bool(ff['p17_screened']),
        p17_status=str(ff['p17_status']),
        p17_point_trend_visit_gap=float(ff['p17_point_trend_visit_gap']),
        p17_point_trend_delete_best_gap=float(ff['p17_point_trend_delete_best_gap']),
        rejected=not bool(ff['p17_screened']),
    ))
    (OUT / 'witnesses.json').write_text(json.dumps(witnesses, indent=2) + '\n')

    summary = {}
    for cohort in ('archive', 'R06', 'R01_R05'):
        sub = df[df.cohort.eq(cohort)]
        e = sub[sub.truth.eq('ellis')]
        n = sub[sub.truth.ne('ellis')]
        summary[cohort] = dict(
            n_total=int(len(sub)),
            ellis_n=int(len(e)),
            ellis_p13b=int(e.p13b_strict_screened.sum()),
            ellis_p15r=int(e.p15r_strict_screened.sum()),
            ellis_p16=int(e.p16_screened.sum()),
            ellis_old_boundary_proto=int(e.loc[e.p16_screened, 'old_boundary_proto'].sum()),
            ellis_p17=int(e.p17_screened.sum()),
            non_ellis_n=int(len(n)),
            non_ellis_p13b=int(n.p13b_strict_screened.sum()),
            non_ellis_p15r=int(n.p15r_strict_screened.sum()),
            non_ellis_p16=int(n.p16_screened.sum()),
            non_ellis_p17=int(n.p17_screened.sum()),
            errors=int(sub.p17_status.isin(['error', 'unevaluable']).sum()),
            p16_pie_zero_ellis=int((e.loc[e.p16_screened, 'p17_p16_n_folds_pie_zero'] > 0).sum()),
            p16_art_cap_ellis=int((e.loc[e.p16_screened, 'p17_p16_n_folds_artificial_cap'] > 0).sum()),
        )
    (OUT / 'replay_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('REPLAY SUMMARY:', json.dumps(summary, indent=2), flush=True)

    # 3. Score uninjected real Gaia DR4 sources from phase16_fresh (80) + addendum (10)
    real_jobs = []
    ev_real = OUT / 'real_evidence'
    samp16 = pd.read_csv(W16 / '01_data/phase16_fresh/sample.csv', dtype={'source_id': str})
    s_map = samp16.set_index('source_id')
    for p in sorted((W16 / '01_data/phase16_fresh/derived').iterdir()):
        if p.is_dir() and (p / 'astrometry_ccd.csv').exists() and p.name in s_map.index:
            rr = s_map.loc[p.name]
            real_jobs.append((str(W16), '01_data/phase16_fresh', p.name, str(rr['field']), str(rr['group']), 'p16_fresh_uninjected', str(ev_real)))
    add_ing = W16 / '01_data/phase16_fresh_addendum/ingest.csv'
    if add_ing.exists():
        ai = pd.read_csv(add_ing, dtype={'source_id': str})
        for sid in ai.loc[ai.status.eq('ok'), 'source_id'].tolist():
            rr = s_map.loc[sid]
            real_jobs.append((str(W16), '01_data/phase16_fresh_addendum', sid, str(rr['field']), str(rr['group']), 'p16_fresh_addendum_r03_r04', str(ev_real)))
    print(f'Scoring {len(real_jobs)} uninjected phase16_fresh (+addendum) real Gaia DR4 sources...', flush=True)
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        rrows = list(ex.map(_score_real_one, real_jobs))
    rdf = pd.DataFrame(rrows)
    atomic_csv(rdf, OUT / 'p16_fresh_real_scores.csv')
    real_sum = dict(
        n_scored=int(len(rdf)),
        n_p16_fresh=int(rdf.origin.eq('p16_fresh_uninjected').sum()),
        n_addendum=int(rdf.origin.eq('p16_fresh_addendum_r03_r04').sum()),
        n_ok=int(rdf.status.eq('ok').sum()),
        n_errors=int(rdf.p17_status.isin(['error', 'unevaluable']).sum()),
        p13b_flags=int(rdf.get('p13b_strict_screened', pd.Series(dtype=bool)).astype(str).str.lower().eq('true').sum()),
        p15r_flags=int(rdf.get('p15r_strict_screened', pd.Series(dtype=bool)).astype(str).str.lower().eq('true').sum()),
        p16_flags=int(rdf.get('p16_screened', pd.Series(dtype=bool)).astype(str).str.lower().eq('true').sum()),
        p17_flags=int(rdf.get('p17_screened', pd.Series(dtype=bool)).astype(str).str.lower().eq('true').sum()),
    )
    (OUT / 'p16_fresh_real_summary.json').write_text(json.dumps(real_sum, indent=2) + '\n')
    print('REAL SUMMARY:', json.dumps(real_sum, indent=2), f'elapsed={time.time() - t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
