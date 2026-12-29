"""Trial-level resumable executor for locked Phase 20 validation & discovery.

Does NOT modify any file covered by `LOCK.sha256`. Calls the exact frozen
`phase20_runner._synth_p20_trial`, `phase19_blind._background_for_injection`,
and `phase20_detector.screen_joint_v2`, sharding per `(source_id, trial)` so
all 4 cores stay saturated with zero straggler loss and clean resumability.
"""
import argparse
import concurrent.futures as cf
from pathlib import Path
import json
import time
import numpy as np
import pandas as pd

import phase14_calibrate as P14
import phase19_blind as B19
import phase20_detector as D20
import phase20_runner as R20

ROOT = Path(__file__).resolve().parents[1]


def _load_or_build_bg(work_dir, lock_dir, rec):
    sid = str(rec['source_id'])
    bg_p = Path(lock_dir) / 'bg_cache' / f'{sid}.npz'
    bg_p.parent.mkdir(parents=True, exist_ok=True)
    jd = B19.load_real_joint(work_dir, rec, include_kmtnet=True)
    if bg_p.exists():
        with np.load(bg_p, allow_pickle=False) as z:
            return jd, dict(
                f_bg={s.name: z[f'f_bg_{B19._safe_key(s.name)}'].copy() for s in jd.streams},
                base={s.name: float(z[f'base_{B19._safe_key(s.name)}']) for s in jd.streams},
                wa_bg=z['wa_bg'].copy(),
            )
    bg = B19._background_for_injection(jd)
    pack = dict(wa_bg=bg['wa_bg'])
    for s in jd.streams:
        sk = B19._safe_key(s.name)
        pack[f'f_bg_{sk}'] = bg['f_bg'][s.name]
        pack[f'base_{sk}'] = np.array(bg['base'][s.name], dtype=float)
    tmp = bg_p.with_suffix('.tmp.npz')
    np.savez_compressed(tmp, **pack)
    tmp.replace(bg_p)
    return jd, bg


def _trial_worker(args):
    work_dir, lock_dir, r, dchi2_min, cfg = args
    W = Path(work_dir).resolve()
    V = Path(lock_dir).resolve()
    sid = str(r['source_id'])
    trial = str(r['trial'])
    tshard = V / 'trial_shards' / f'{sid}__{trial}.csv'
    tshard.parent.mkdir(parents=True, exist_ok=True)
    if tshard.exists():
        return pd.read_csv(tshard, dtype={'source_id': str, 'trial': str}).to_dict('records')[0]

    need_bg = (r['truth'] != 'observed' and r['suite'] != 'orig_p19_benchmark_64')
    if need_bg:
        jd, bg = _load_or_build_bg(W, V, r)
    else:
        jd = B19.load_real_joint(W, r, include_kmtnet=True)
        bg = None

    p19_inj_dir = W / '03_validation/phase19/blind/injections'
    if str(r['suite']) == 'orig_p19_benchmark_64':
        with np.load(p19_inj_dir / f'{sid}_{trial}.npz', allow_pickle=False) as z:
            pack = {k: z[k].copy() for k in z.files}
        syn = dict(
            ratios={s.name: pack[f'ratio_{B19._safe_key(s.name)}'] for s in jd.streams},
            fluxes={s.name: pack[f'f_{B19._safe_key(s.name)}'] for s in jd.streams},
            al_shift=pack['al_shift'],
            wa=pack['wa'],
        )
        bg_r = dict(
            f_bg={s.name: pack[f'f_bg_{B19._safe_key(s.name)}'] for s in jd.streams},
            base={s.name: float(pack[f'base_{B19._safe_key(s.name)}']) for s in jd.streams},
            wa_bg=pack['wa_bg'],
        )
    else:
        syn = R20._synth_p20_trial(jd, bg, r)
        bg_r = bg

    inj_dir = V / 'injections'
    inj_dir.mkdir(parents=True, exist_ok=True)
    npz_path = inj_dir / f'{sid}_{trial}.npz'
    if not npz_path.exists():
        pack_out = dict(wa=syn['wa'], al_shift=syn['al_shift'])
        for s in jd.streams:
            sk = B19._safe_key(s.name)
            pack_out[f'ratio_{sk}'] = syn['ratios'][s.name]
            pack_out[f'f_{sk}'] = syn['fluxes'][s.name]
            if r['truth'] != 'observed':
                pack_out[f'f_bg_{sk}'] = bg_r['f_bg'][s.name]
                pack_out[f'base_{sk}'] = np.array(bg_r['base'][s.name], dtype=float)
        if r['truth'] != 'observed':
            pack_out['wa_bg'] = bg_r['wa_bg']
        pack_out['stream_names'] = np.array([s.name for s in jd.streams])
        np.savez_compressed(npz_path, **pack_out)

    jd_run = jd if r['truth'] == 'observed' else B19._apply_synthetic_to_jd(jd, syn)
    ev_dir = V / 'evidence' / f'{sid}_{trial}'
    res = D20.screen_joint_v2(jd_run, delta_chi2_min=dchi2_min, cfg=cfg, evidence_dir=ev_dir)
    row = {
        'source_id': sid, 'event': str(r['event']), 'cohort': str(r['cohort']),
        'catalogue': str(r['catalogue']), 'field': str(r.get('field', '')),
        'split': str(r.get('split', '')), 'survey_mode': str(r.get('survey_mode', '')),
        'gaia_g_mag': float(r.get('gaia_g_mag', np.nan)),
        'trial': trial, 'truth': str(r['truth']), 'suite': str(r['suite']),
        'draw_regime': str(r.get('draw_regime', '')),
        'true_t0': float(r.get('true_t0', np.nan)), 'true_tE': float(r.get('true_tE', np.nan)),
        'true_u0': float(r.get('true_u0', np.nan)), 'true_thetaE': float(r.get('true_thetaE', np.nan)),
        'true_piE': float(r.get('true_piE', np.nan)), 'true_phi': float(r.get('true_phi', np.nan)),
        'true_frac_I': float(r.get('true_frac_I', np.nan)),
        'true_frac_K': float(r.get('true_frac_K', np.nan)),
        'true_frac_G': float(r.get('true_frac_G', np.nan)),
        **{k: v for k, v in res.items() if k not in ('source_id', 'event')},
    }
    P14.atomic_csv(pd.DataFrame([row]), tshard)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--lock-dir', default='/home/antigravity/ellis_p20_work/blind')
    ap.add_argument('--suites', nargs='*', default=None, help='Optional suite filter (e.g. orig_p19_benchmark_64)')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--max-wall-s', type=float, default=420.0)
    args = ap.parse_args()

    W = Path(args.work_dir).resolve()
    V = Path(args.lock_dir).resolve()
    R20.verify_lock(V)
    cfg = R20._load_cfg(ROOT / '03_validation/phase20/phase20_config.json')
    meta = json.loads((V / 'lock_meta.json').read_text())
    dchi2_min = float(meta['delta_chi2_min_locked'])
    draws = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)

    # Import any already-completed source shards into trial_shards seamlessly!
    sd = V / 'shards'
    ts_dir = V / 'trial_shards'
    ts_dir.mkdir(parents=True, exist_ok=True)
    if sd.exists():
        for sp in sorted(sd.glob('*.csv')):
            sdf = pd.read_csv(sp, dtype={'source_id': str, 'trial': str})
            for row in sdf.to_dict('records'):
                tp = ts_dir / f"{row['source_id']}__{row['trial']}.csv"
                if not tp.exists():
                    P14.atomic_csv(pd.DataFrame([row]), tp)

    done_keys = {p.stem for p in ts_dir.glob('*.csv')}
    sub_draws = draws if not args.suites else draws[draws.suite.isin(args.suites)].copy()
    # Priority order: orig64 -> ocvs -> fresh_bench -> fresh_ov -> fresh_grid -> explicit_null
    prio = {'orig_p19_benchmark_64': 0, 'explicit_null_ocvs': 1, 'fresh_benchmark': 2,
            'fresh_signal_in_overlap': 3, 'fresh_sensitivity_grid': 4,
            'explicit_null_pure': 5, 'explicit_null_canonical': 6, 'explicit_null_adversarial': 7}
    sub_draws['_p'] = sub_draws.suite.map(lambda s: prio.get(s, 9))
    sub_draws = sub_draws.sort_values(['_p', 'source_id', 'trial']).drop(columns=['_p'])

    pending = [r for r in sub_draws.to_dict('records') if f"{r['source_id']}__{r['trial']}" not in done_keys]
    print(f'BATCH VAL: total_target={len(sub_draws)} done_all={len(done_keys)} pending={len(pending)}', flush=True)

    # Precompute bg_cache sequentially ONLY for fresh sources needed in this batch (avoids race writing same bg_cache!)
    need_sids = {}
    for r in pending:
        if r['truth'] != 'observed' and r['suite'] != 'orig_p19_benchmark_64':
            need_sids.setdefault(str(r['source_id']), r)
    missing_bg = [r for sid, r in need_sids.items() if not (V / 'bg_cache' / f'{sid}.npz').exists()]
    if missing_bg:
        print(f'  Precomputing bg_cache for {len(missing_bg)} fresh sources...', flush=True)
        for r in missing_bg:
            _load_or_build_bg(W, V, r)
        print('  bg_cache ready.', flush=True)

    t0 = time.time()
    n_done_new = 0
    if pending:
        it = iter([(str(W), str(V), r, dchi2_min, cfg) for r in pending])
        in_flight = {}
        with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
            for _ in range(min(args.workers, len(pending))):
                gr = next(it, None)
                if gr is not None:
                    in_flight[ex.submit(_trial_worker, gr)] = True
            while in_flight:
                done, _ = cf.wait(in_flight.keys(), return_when=cf.FIRST_COMPLETED)
                for fu in done:
                    in_flight.pop(fu)
                    fu.result()
                    n_done_new += 1
                    if n_done_new % 20 == 0 or len(in_flight) == 0:
                        print(f'  +{n_done_new}/{len(pending)} {time.time()-t0:.1f}s', flush=True)
                if (time.time() - t0) < float(args.max_wall_s):
                    while len(in_flight) < args.workers:
                        gr = next(it, None)
                        if gr is None:
                            break
                        in_flight[ex.submit(_trial_worker, gr)] = True

    # Consolidate all trial_shards into val_scores.csv and per-source shards!
    all_rows = [pd.read_csv(p, dtype={'source_id': str, 'trial': str}).to_dict('records')[0] for p in sorted(ts_dir.glob('*.csv'))]
    df = pd.DataFrame(all_rows)
    P14.atomic_csv(df, V / 'val_scores.csv')
    if len(df) == int(meta['trials_total']):
        sd.mkdir(parents=True, exist_ok=True)
        for sid, g in df.groupby('source_id', sort=True):
            sp = sd / f'{sid}.csv'
            if not sp.exists():
                P14.atomic_csv(g, sp)
    print(f'CONSOLIDATED val_scores={len(df)}/{meta["trials_total"]} (new={n_done_new}, cand={int(df.candidate.sum())}, err={int(df.status.ne("evaluated").sum())})', flush=True)
    if len(df):
        for su, g in df.groupby('suite'):
            print(f'  {su:28s}: {int(g.candidate.sum()):3d}/{len(g):3d} ({100*g.candidate.mean():5.1f}%) err={int(g.status.ne("evaluated").sum())}')


if __name__ == '__main__':
    main()
