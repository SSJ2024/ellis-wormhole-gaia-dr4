"""Phase 17 hash-locked blind validation on sky-disjoint Gaia DR4 cohort Q01-Q06.

Freezes draws and code checksums in LOCK.sha256 strictly BEFORE scoring begins.
Runs the full unchanged P13b -> P15R -> P16 cascade plus the new leakage-free
Phase 17 `point_trend` veto on 19 trials per eligible source (including real
uninjected `observed` observations and 4 new adversarial drift/spot/parallax
stress tests).
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
import time
import traceback
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase11_simulate as S11
import phase12_galactic_sim as G12
import phase13_detector as P13
import phase13_fitter as UW
import phase15_detector as P15
import phase16_blind as B16
import phase16_identifiability as P16
import phase17_identifiability as P17
from phase6_wide import Wide
from phase4_physics import theta_mas, MAS, PC, RSUN
from phase6_develop import draw_until
from phase14_calibrate import atomic_csv, sha

ROOT = Path(__file__).resolve().parents[1]
NAMESPACE = 'phase17-blind-draws-20261228-v1'
N_TRIALS = 19
warnings.filterwarnings('ignore', category=RuntimeWarning)

LOCKED_CODE = [
    '03_validation/phase17/PROTOCOL.md',
    '02_code/lens.py',
    '02_code/dev_fit.py',
    '02_code/phase8_detector.py',
    '02_code/phase13_fitter.py',
    '02_code/phase13_detector.py',
    '02_code/phase13_competitors.py',
    '02_code/phase13b_detector.py',
    '02_code/phase15_competitor.py',
    '02_code/phase15_detector.py',
    '02_code/phase16_identifiability.py',
    '02_code/phase16_blind.py',
    '02_code/phase17_identifiability.py',
    '02_code/phase17_blind.py',
]


def rng(sid, key):
    return np.random.default_rng(int.from_bytes(hashlib.sha256(f'{NAMESPACE}:{sid}:{key}'.encode()).digest()[:8], 'big'))


def _trend_params(u, tp, kind):
    if kind == 'quad_drift':
        return dict(drift_c1=float(u.uniform(-0.02, 0.02)), drift_c2=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)))
    if kind == 'cubic_drift':
        return dict(
            drift_c1=float(u.uniform(-0.02, 0.02)),
            drift_c2=float(u.uniform(-0.02, 0.02)),
            drift_c3=float(u.choice([-1.0, 1.0]) * u.uniform(0.005, 0.03)),
        )
    if kind == 'sin_spot':
        return dict(
            spot_amp=float(u.uniform(0.005, 0.03)),
            spot_period=float(np.exp(u.uniform(np.log(200.0), np.log(1800.0)))),
            spot_phase=float(u.uniform(0.0, 1.0)),
            spot_epoch=float(tp.min()),
        )
    raise ValueError(kind)


def build_draws(work_root):
    W = Path(work_root).resolve()
    D = W / '01_data/phase17_fresh'
    A = W / '03_validation/phase17/acquisition'
    V = W / '03_validation/phase17/blind'
    V.mkdir(parents=True, exist_ok=True)
    if (V / 'draws.csv').exists():
        raise ValueError('Phase 17 blind draws already frozen; refusing to overwrite')

    sample = pd.read_csv(D / 'sample.csv', dtype={'source_id': str})
    ing = pd.read_csv(A / 'ingest.csv', dtype={'source_id': str})
    ok_ids = set(ing.loc[ing.status.eq('ok'), 'source_id'])
    sample['paired_ingested'] = sample.source_id.isin(ok_ids)
    atomic_csv(sample, V / 'coverage.csv')

    cad = sample[~sample.previously_seen.astype(bool) & sample.paired_ingested].copy()
    cad['data_dir'] = '01_data/phase17_fresh'
    cad['origin'] = 'p17_fresh_' + cad['group'].astype(str)
    cad = cad.sort_values(['field', 'group', 'random_index', 'source_id']).reset_index(drop=True)
    assert cad.source_id.is_unique and len(cad) > 0

    rows = []
    for rec in cad.to_dict('records'):
        sid = rec['source_id']
        F.D = W / rec['data_dir']
        p, a = F.load(sid)
        l, b = G12.gal_lb(float(rec['ra']), float(rec['dec']))
        meta = dict(
            source_id=sid, field=rec['field'], group=rec['group'],
            origin=rec['origin'], data_dir=rec['data_dir'], gal_l=l, gal_b=b,
        )

        def phys(k, key):
            return G12.physical_draw(rng(sid, key), p, rec, k, l, b, theta_mas, MAS, PC, RSUN, draw_until)

        def nuis(fam, key):
            return S11.nuisance(rng(sid, key), p, a, 'scan_correlated' if fam == 'scan_correlated_h3' else fam)

        def add(trial, truth, suite, z=None, sec='', q=None):
            z = z or {}
            rows.append(dict(**meta, trial=trial, truth=truth, suite=suite, secondary_truth=sec, **z, **{f'second_{k}': v for k, v in (q or {}).items()}))

        # 1. Real uninjected observation
        add('observed', 'observed', 'real')
        # 2-7. Matched Ellis & canonical point across decades 4, 5, 6
        for k in (4, 5, 6):
            z = phys(k, f'physical_{k}')
            add(f'r{k}_ellis', 'ellis', 'signal', z)
            add(f'r{k}_point', 'point', 'canonical', z)
        # 8-10. Adversarial point + smooth G variability (targets Phase 16 failure mode + OOD!)
        for kind in ('quad_drift', 'cubic_drift', 'sin_spot'):
            z = phys(4, f'adv_{kind}_phys')
            z.update(_trend_params(rng(sid, f'adv_{kind}_trend'), p.g_obs_time.to_numpy(), kind))
            add(f'point_r4_{kind}', f'point_{kind}', 'adversarial', z)
        # 11. Adversarial short-duration high-parallax point lens
        u = rng(sid, 'adv_high_piE')
        hp = dict(
            true_t0=float(u.uniform(p.g_obs_time.min(), p.g_obs_time.max())),
            true_tE=float(u.uniform(7.0, 25.0)),
            true_u0=float(u.choice([-1.0, 1.0]) * u.uniform(1.0, 2.0)),
            true_phi=float(u.uniform(-np.pi, np.pi)),
            true_piE=float(u.uniform(1.2, 2.8)),
            true_thetaE=float(u.uniform(2.0, 20.0)),
            source_fraction=float(u.uniform(0.35, 1.0)),
            rho=0.001,
        )
        add('point_r5_high_piE', 'point_high_piE', 'adversarial', hp)
        # 12. Compound point + H3 scan
        add('point_r5_scan3', 'point', 'compound', phys(5, 'point_r5_scan3_phys'), 'scan_correlated_h3', nuis('scan_correlated_h3', 'point_r5_scan3_scan'))
        # 13-15. Canonical / extra nuisance controls
        add('eclipse_blend', 'eclipse_blend', 'canonical', nuis('eclipse_blend', 'eclipse_blend'))
        add('multivisit_confound', 'multivisit_confound', 'canonical', nuis('multivisit_confound', 'multivisit_confound'))
        add('multivisit_replica', 'multivisit_confound', 'stress_extra', nuis('multivisit_confound', 'replica'))
        # 16-19. Novel model-mismatch controls from Phase 16
        for key in ('asym_multivisit', 'asym_multivisit_scan'):
            u = rng(sid, key + '_shape')
            z = nuis('multivisit_confound', key)
            z.update(
                left_scale=float(u.uniform(0.4, 1.5)), right_scale=float(u.uniform(0.4, 1.5)),
                left_width=float(u.uniform(0.6, 1.4)), right_width=float(u.uniform(0.6, 1.4)),
                al_width_scale=float(u.uniform(0.5, 1.5)),
            )
            add(key, 'asym_multivisit', 'novel_stress', z, 'scan_correlated_h3' if key.endswith('scan') else '', nuis('scan_correlated_h3', key + '_scan') if key.endswith('scan') else None)
        z = nuis('multivisit_confound', 'multivisit_common_visit')
        u = rng(sid, 'multivisit_common_visit_cov')
        z.update(jitter_mas=float(u.uniform(0.15, 0.8)), jitter_seed=int(u.integers(1, 2**31 - 1)))
        add('multivisit_common_visit', 'multivisit_common_visit', 'novel_stress', z)
        z = nuis('multivisit_confound', 'photocentre_blend')
        u = rng(sid, 'photocentre_blend_blend')
        z.update(blend_frac=float(u.uniform(0.2, 0.8)), separation_mas=float(u.uniform(1.0, 30.0)))
        add('photocentre_blend', 'photocentre_blend', 'novel_stress', z)

    draws = pd.DataFrame(rows)
    assert len(draws) == len(cad) * N_TRIALS
    assert (draws.truth == 'ellis').sum() == len(cad) * 3
    assert (draws.truth == 'observed').sum() == len(cad)
    assert not draws.duplicated(['source_id', 'trial']).any()
    atomic_csv(cad, V / 'cadences.csv')
    atomic_csv(draws, V / 'draws.csv')
    manifest = dict(
        namespace=NAMESPACE,
        sources=int(len(cad)),
        stable_sources=int(cad.group.eq('stable').sum()),
        unclassified_sources=int(cad.group.eq('unclassified').sum()),
        classified_sources=int(cad.group.eq('classified').sum()),
        draws=int(len(draws)),
        trials_per_source=N_TRIALS,
        sha256=sha(V / 'draws.csv'),
        cadences_sha256=sha(V / 'cadences.csv'),
        coverage_sha256=sha(V / 'coverage.csv'),
    )
    (V / 'draws_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    lock_lines = [f'{sha(ROOT / p)}  repo:{p}\n' for p in LOCKED_CODE]
    for p in (V / 'cadences.csv', V / 'draws.csv', V / 'coverage.csv'):
        lock_lines.append(f'{sha(p)}  work:{p.relative_to(W)}\n')
    (V / 'LOCK.sha256').write_text(''.join(lock_lines))
    print('P17 LOCKED', json.dumps(manifest), flush=True)


def verify_lock(work_root):
    W = Path(work_root).resolve()
    V = W / '03_validation/phase17/blind'
    for line in (V / 'LOCK.sha256').read_text().splitlines():
        h, ref = line.split(maxsplit=1)
        kind, rel = ref.split(':', 1)
        target = (ROOT if kind == 'repo' else W) / rel
        assert sha(target) == h, f'LOCK MISMATCH: {ref}'


def signals(s, c, r):
    truth = r['truth']
    if truth == 'observed':
        return np.ones(len(s.tp), dtype=float), np.zeros(len(c), dtype=float)
    if truth in ('point_quad_drift', 'point_cubic_drift', 'point_sin_spot'):
        ratio, shift = G12.gen_signal(s, c, {**r, 'truth': 'point'}, S11, P8)
        tn = (s.tp - float(s.tp.mean())) / max(0.5 * float(s.tp.max() - s.tp.min()), 1.0)
        if truth == 'point_quad_drift':
            trend = r['drift_c1'] * tn + r['drift_c2'] * tn ** 2
        elif truth == 'point_cubic_drift':
            trend = r['drift_c1'] * tn + r['drift_c2'] * tn ** 2 + r['drift_c3'] * tn ** 3
        else:
            trend = r['spot_amp'] * np.sin(2.0 * np.pi * ((s.tp - r['spot_epoch']) / r['spot_period'] + r['spot_phase']))
        # Ensure strictly positive flux ratio even under strong negative drift.
        ratio = np.maximum(ratio + trend, 0.05)
        return ratio, shift
    if truth == 'point_high_piE':
        return G12.gen_signal(s, c, {**r, 'truth': 'point'}, S11, P8)
    return B16.signals(s, c, r)


def arrays(s, c, r):
    ratio, shift = signals(s, c, r)
    if isinstance(r.get('secondary_truth'), str) and r['secondary_truth']:
        rr = {k[7:]: v for k, v in r.items() if k.startswith('second_')}
        x, y = signals(s, c, {**rr, 'truth': r['secondary_truth']})
        ratio = ratio + x - 1.0
        shift = shift + y
    assert np.isfinite(ratio).all() and (ratio > 0).all() and np.isfinite(shift).all()
    f = s.ft + s.fbase * (ratio - 1.0)
    al = P8.convert_shift(c, shift, s.a.transit_id)
    w = s.wa + al
    return dict(ratio=ratio, ccd_shift=shift, G_flux=f, AL=w, al_shift=al)


def worker(job):
    work_root, sid, records, deadline = job
    W = Path(work_root).resolve()
    V = W / '03_validation/phase17/blind'
    dat = W / records[0]['data_dir']
    F.D = dat
    shard = V / 'shards' / f'{sid}.csv'
    rows = pd.read_csv(shard, dtype={'source_id': str, 'trial': str}, low_memory=False).to_dict('records') if shard.exists() else []
    done = {r['trial'] for r in rows}
    if len(done) == len(records) or time.time() >= deadline:
        return sid, len(rows), 0
    s = F.Search(sid, 1.0, 1.0)
    c = P8.ccd_data(s, dat, sid)
    wide = Wide(s)
    uw = UW.UltraWide(s, te_max=P13.TE_MAX, thmax=P13.THMAX, pie_max=P13.PIE_MAX)
    added = 0
    for r in records:
        if r['trial'] in done:
            continue
        if time.time() >= deadline:
            break
        rec = dict(**r)
        try:
            a = arrays(s, c, r)
            ip = V / 'injections' / f"{sid}_{r['trial']}.npz"
            ip.parent.mkdir(parents=True, exist_ok=True)
            tmp = ip.with_suffix('.tmp')
            with tmp.open('wb') as out:
                np.savez_compressed(out, **a)
            tmp.replace(ip)
            f, w, shift = a['G_flux'], a['AL'], a['ccd_shift']
            old = s.compare(f, w, 'joint')
            q = wide.compare(f, w, old)
            ep = V / 'evidence' / f"{sid}_{r['trial']}"
            z15 = P15.screen(s, sid, f, w, c, shift, dat, old, q, ep, uw)
            z16 = P16.veto(s, sid, c, f, shift, dat, z15, ep)
            z17 = P17.veto(s, sid, c, f, shift, dat, z16, ep)
            rec.update({**z15, **z16, **z17}, injection_sha256=sha(ip), injection_path=str(ip.relative_to(W)), n_transits=len(s.a))
        except Exception as exc:
            rec.update(p17_screened=False, p17_status='error', p17_error=repr(exc), trace=traceback.format_exc())
        rows.append(rec)
        atomic_csv(pd.DataFrame(rows), shard)
        added += 1
    return sid, len(rows), added


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_work_p17')
    ap.add_argument('--draw-only', action='store_true')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--budget', type=int, default=7200)
    args = ap.parse_args()
    W = Path(args.work_dir).resolve()
    V = W / '03_validation/phase17/blind'
    if args.draw_only:
        build_draws(W)
        verify_lock(W)
        return
    verify_lock(W)
    d = pd.read_csv(V / 'draws.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    print('P17 LOCK VERIFIED:', len(d), 'trials across', d.source_id.nunique(), 'sources', flush=True)
    deadline = time.time() + args.budget
    (V / 'shards').mkdir(exist_ok=True)
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        jobs = [ex.submit(worker, (str(W), sid, g.to_dict('records'), deadline)) for sid, g in d.groupby('source_id', sort=False)]
        for fut in cf.as_completed(jobs):
            print('P17 SOURCE', *fut.result(), flush=True)
    files = sorted((V / 'shards').glob('*.csv'))
    if files:
        z = pd.concat([pd.read_csv(p, dtype={'source_id': str, 'trial': str}, low_memory=False) for p in files], ignore_index=True)
        assert not z.duplicated(['source_id', 'trial']).any()
        atomic_csv(z, V / 'scores.csv')
        print('P17 SCORED', len(z), '/', len(d), flush=True)


if __name__ == '__main__':
    main()
