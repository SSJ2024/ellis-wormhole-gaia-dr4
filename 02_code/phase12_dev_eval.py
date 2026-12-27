"""Exploratory Phase 12 evaluation on Phase 11 conditional (P9/P10) flags.

READ-ONLY on Phase 11 artifacts: evaluates `scan_harmonic_fit` (k_al=2,3),
`smooth_decoupled_fit`, and `lovo_leverage_screen` on every P9-flagged synthetic event
to measure retrospective separation between true Ellis injections and surviving nuisance
families BEFORE locking Phase 12 rules. Saves atomic per-event JSON shards so runs can
resume cleanly without duplicating work.
"""
import argparse
import concurrent.futures as cf
import json
import sys
import time
import traceback
from pathlib import Path
import numpy as np
import pandas as pd


def _eval_one(args):
    repo_code, p11_root, out_dir, row = args
    p11_root = Path(p11_root)
    out_dir = Path(out_dir)
    sys.path.insert(0, str(p11_root / '02_code'))
    sys.path.append(str(repo_code))
    import dev_fit as F
    import phase8_detector as P8
    import phase12_competitors as P12

    sid = str(row['source_id'])
    cohort = str(row['cohort'])
    trial = str(row['trial'])
    shard_dir = out_dir / 'shards'
    shard_dir.mkdir(parents=True, exist_ok=True)
    shard_path = shard_dir / f'{cohort}_{sid}_{trial}.json'
    if shard_path.exists():
        return json.loads(shard_path.read_text()), True

    dat = p11_root / str(row['data_dir'])
    F.D = dat
    s = F.Search(sid, 1.0, 1.0)
    c = P8.ccd_data(s, dat, sid)
    with np.load(p11_root / str(row['injection_path']), allow_pickle=False) as ar:
        f = ar['G_flux']
        w = ar['AL']
        shift = ar['ccd_shift']

    wide_e = float(row['wide_ellis_chi2'])
    ep = p11_root / '03_validation/phase11/evidence' / cohort / f'{sid}_{trial}'
    cp = pd.read_csv(ep / 'conditional_predictions.csv', dtype={'transit_id': str})
    agis_ev_path = ep / 'agis_evidence.csv'
    agis_ev = pd.read_csv(agis_ev_path, dtype={'transit_id': str}) if agis_ev_path.exists() else None

    t0 = time.time()
    out = dict(
        cohort=cohort,
        source_id=sid,
        trial=trial,
        truth=str(row['truth']),
        p10_flag=bool(row.get('influence_screened', False) == True),
        wide_ellis_chi2=wide_e,
        wide_delta=float(row['wide_delta']),
        delta_g=float(row.get('delta_g', np.nan)),
        delta_al=float(row.get('delta_al', np.nan)),
        wide_ellis_tE=float(row.get('wide_ellis_tE', np.nan)),
        wide_ellis_thetaE=float(row.get('wide_ellis_thetaE', np.nan)),
        wide_ellis_at_bound=bool(row.get('wide_ellis_at_bound', False) == True),
        p10_gain_without_top=float(row.get('influence_gain_without_top', np.nan)),
        p10_refit_delta=float(row.get('influence_refit_delta', np.nan)),
        p10_refit_improvement=float(row.get('influence_refit_improvement', np.nan)),
        p10_top_visit=int(row['influence_top_visit']) if pd.notna(row.get('influence_top_visit')) else -1,
    )

    for k in (2, 3):
        sk = P12.scan_harmonic_fit(s, c, f, w, k_al=k, wide_ellis_chi2=wide_e)
        out[f'scan{k}_chi2'] = sk['chi2']
        out[f'scan{k}_minus_ellis'] = sk['scan_minus_ellis']
        out[f'scan{k}_bic_minus_ellis'] = sk['bic_minus_ellis']
        out[f'scan{k}_width'] = sk['width']
    out['scan_best_minus_ellis'] = min(out['scan2_minus_ellis'], out['scan3_minus_ellis'])
    out['scan_best_bic_minus_ellis'] = min(out['scan2_bic_minus_ellis'], out['scan3_bic_minus_ellis'])

    sm = P12.smooth_decoupled_fit(s, f, w, wide_ellis_chi2=wide_e)
    out['smooth_chi2'] = sm['chi2']
    out['smooth_minus_ellis'] = sm['smooth_minus_ellis']
    out['smooth_bic_minus_ellis'] = sm['bic_minus_ellis']
    out['smooth_rel_delay'] = sm['rel_delay']
    out['smooth_dip_mult'] = sm['dip_mult']
    out['smooth_width'] = sm['width']

    lovo = P12.lovo_leverage_screen(s, sid, f, c, shift, dat, cp, agis_ev=agis_ev, max_candidates=6)
    details = lovo.pop('details')
    out.update(lovo)
    out['elapsed_s'] = round(time.time() - t0, 2)

    det_dir = out_dir / 'lovo_details'
    det_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(details).to_csv(det_dir / f'{cohort}_{sid}_{trial}.csv', index=False)

    tmp = shard_path.with_suffix('.tmp')
    tmp.write_text(json.dumps(out))
    tmp.replace(shard_path)
    return out, False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--phase11-root', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--only-p10', action='store_true')
    ap.add_argument('--skip-lovo-reuse', action='store_true', help='Unused legacy flag')
    ap.add_argument('--max-new', type=int, default=0, help='Stop submitting after N uncached cases (0=all)')
    args = ap.parse_args()

    repo_code = Path(__file__).resolve().parent
    p11_root = Path(args.phase11_root).resolve()
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    shard_dir = out_dir / 'shards'
    shard_dir.mkdir(parents=True, exist_ok=True)

    cf_path = p11_root / '03_validation/phase11/conditional_flags.csv'
    df = pd.read_csv(cf_path, dtype={'source_id': str, 'trial': str}, low_memory=False)
    if args.only_p10:
        df = df[df['influence_screened'].eq(True)].copy()

    jobs = []
    cached = 0
    new_count = 0
    for r in df.to_dict('records'):
        sp = shard_dir / f"{r['cohort']}_{r['source_id']}_{r['trial']}.json"
        if sp.exists():
            cached += 1
            continue
        if args.max_new > 0 and new_count >= args.max_new:
            continue
        jobs.append((str(repo_code), str(p11_root), str(out_dir), r))
        new_count += 1

    print(f'PHASE12_DEV_EVAL total={len(df)} cached={cached} todo={len(jobs)} workers={args.workers}', flush=True)
    errors = []
    t0 = time.time()
    if jobs:
        with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
            futs = {pool.submit(_eval_one, j): (j[3]['cohort'], j[3]['source_id'], j[3]['trial'], j[3]['truth']) for j in jobs}
            for i, fut in enumerate(cf.as_completed(futs), 1):
                meta = futs[fut]
                try:
                    res, _ = fut.result()
                    print(
                        f"[{i}/{len(jobs)}] {res['cohort']} {res['source_id']} {res['trial']} "
                        f"p10={int(res['p10_flag'])} lovo={int(res['lovo_pass'])} "
                        f"minD={res['lovo_min_delta']:.1f} scan2={res['scan2_minus_ellis']:+.1f} "
                        f"scan3={res['scan3_minus_ellis']:+.1f} smooth={res['smooth_minus_ellis']:+.1f} "
                        f"({res['elapsed_s']}s)",
                        flush=True,
                    )
                except Exception as exc:
                    errors.append(dict(meta=meta, error=repr(exc), traceback=traceback.format_exc()))
                    print(f'[{i}/{len(jobs)}] ERROR {meta}: {exc!r}', flush=True)

    rows = [json.loads(p.read_text()) for p in sorted(shard_dir.glob('*.json'))]
    out_df = pd.DataFrame(rows).sort_values(['truth', 'cohort', 'source_id', 'trial']) if rows else pd.DataFrame()
    out_df.to_csv(out_dir / 'phase12_dev_scores.csv', index=False)
    (out_dir / 'phase12_dev_errors.json').write_text(json.dumps(errors, indent=2))
    print(f'DONE total_saved={len(rows)}/{len(df)} errors={len(errors)} elapsed={time.time()-t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
