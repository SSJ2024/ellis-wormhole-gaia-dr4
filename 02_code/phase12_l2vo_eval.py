"""Prototype leave-two-visits-out (L2VO) leverage evaluation on all Phase 11 P10 flags.

READ-ONLY on Phase 11 artifacts. Uses atomic per-event JSON shards so runs can resume cleanly.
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
    repo_code, p11_root, out_dir, row, max_visits = args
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
        shift = ar['ccd_shift']

    ep = p11_root / '03_validation/phase11/evidence' / cohort / f'{sid}_{trial}'
    cp = pd.read_csv(ep / 'conditional_predictions.csv', dtype={'transit_id': str})
    agis_ev_path = ep / 'agis_evidence.csv'
    agis_ev = pd.read_csv(agis_ev_path, dtype={'transit_id': str}) if agis_ev_path.exists() else None

    t0 = time.time()
    l2vo = P12.l2vo_leverage_screen(
        s, sid, f, c, shift, dat, cp, agis_ev=agis_ev, max_visits=max_visits,
    )
    details = l2vo.pop('details')
    out = dict(
        cohort=cohort,
        source_id=sid,
        trial=trial,
        truth=str(row['truth']),
        p10_flag=bool(row.get('influence_screened', False) == True),
        **l2vo,
        elapsed_s=round(time.time() - t0, 2),
    )

    det_dir = out_dir / 'l2vo_details'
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
    ap.add_argument('--max-visits', type=int, default=4)
    ap.add_argument('--max-new', type=int, default=0)
    args = ap.parse_args()

    repo_code = Path(__file__).resolve().parent
    p11_root = Path(args.phase11_root).resolve()
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    shard_dir = out_dir / 'shards'
    shard_dir.mkdir(parents=True, exist_ok=True)

    cf_path = p11_root / '03_validation/phase11/conditional_flags.csv'
    df = pd.read_csv(cf_path, dtype={'source_id': str, 'trial': str}, low_memory=False)
    df = df[df['influence_screened'].eq(True)].copy()

    jobs = []
    cached = 0
    for r in df.to_dict('records'):
        sp = shard_dir / f"{r['cohort']}_{r['source_id']}_{r['trial']}.json"
        if sp.exists():
            cached += 1
            continue
        if args.max_new > 0 and len(jobs) >= args.max_new:
            continue
        jobs.append((str(repo_code), str(p11_root), str(out_dir), r, args.max_visits))

    print(f'PHASE12_L2VO_EVAL total={len(df)} cached={cached} todo={len(jobs)} workers={args.workers} max_visits={args.max_visits}', flush=True)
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
                        f"truth={res['truth']} l2vo={int(res['l2vo_pass'])} "
                        f"status={res['l2vo_status']} pairs={res['l2vo_n_evaluated']}/{res['l2vo_n_pairs']} "
                        f"minD={res['l2vo_min_delta']:.2f} minI={res['l2vo_min_improvement']:.1f} "
                        f"worst={res['l2vo_worst_pair']} ({res['elapsed_s']}s)",
                        flush=True,
                    )
                except Exception as exc:
                    errors.append(dict(meta=meta, error=repr(exc), traceback=traceback.format_exc()))
                    print(f'[{i}/{len(jobs)}] ERROR {meta}: {exc!r}', flush=True)

    rows = [json.loads(p.read_text()) for p in sorted(shard_dir.glob('*.json'))]
    out_df = pd.DataFrame(rows).sort_values(['truth', 'cohort', 'source_id', 'trial']) if rows else pd.DataFrame()
    out_df.to_csv(out_dir / 'phase12_l2vo_scores.csv', index=False)
    (out_dir / 'phase12_l2vo_errors.json').write_text(json.dumps(errors, indent=2))
    print(f'DONE total_saved={len(rows)}/{len(df)} errors={len(errors)} elapsed={time.time()-t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
