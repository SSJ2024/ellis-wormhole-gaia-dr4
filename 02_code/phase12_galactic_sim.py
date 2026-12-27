"""Phase 12 Galactic physical selection function & F13-F18 disjoint holdout simulator.

Uses real F13-F18 stable-labelled Gaia DR4 cadences (zero reused Phase 1-11 cadences),
uncertainty-aware `gaiadr4.ap_xp` GSP-Phot/FLAME source distances and stellar radii
(no bare inverse parallaxes), sightline-weighted Galactic disk+bulge lens distance priors,
latitude-dependent transverse velocity priors, 3 throat-radius decades (10^4-10^7 km),
and 8 nuisance families including DPAC-like 3rd-AL-harmonic `scan_correlated_h3`.

Evaluates ALL frozen tiers side-by-side: P8, P9, P10, locked P12, and locked P12b addendum.
Saves atomic per-source shards with a soft wall-clock budget for clean resumption.
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
import sys
import time
import traceback
from pathlib import Path
import numpy as np
import pandas as pd

FAMILIES = [
    'visit_artifact',
    'double_visit_artifact',
    'multivisit_confound',
    'scan_correlated',
    'scan_correlated_h3',
    'eccentric_binary',
    'variable_blend_point',
    'eclipse_blend',
]
R_DECADES = [4, 5, 6]


def gal_lb(ra_deg, dec_deg):
    r, d = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    aNGP, dNGP, lNCP = np.deg2rad(192.85948), np.deg2rad(27.12825), np.deg2rad(122.93192)
    sb = np.sin(dNGP) * np.sin(d) + np.cos(dNGP) * np.cos(d) * np.cos(r - aNGP)
    b = float(np.rad2deg(np.arcsin(np.clip(sb, -1.0, 1.0))))
    y = np.cos(d) * np.sin(r - aNGP)
    x = np.cos(dNGP) * np.sin(d) - np.sin(dNGP) * np.cos(d) * np.cos(r - aNGP)
    l = float((np.rad2deg(lNCP - np.arctan2(y, x)) + 360.0) % 360.0)
    return l, b


def gal_density(d_kpc, l_deg, b_deg):
    """Axisymmetric thin disk + thick disk + bulge density (arbitrary relative units)."""
    R0 = 8.2
    l = np.deg2rad(l_deg)
    b = np.deg2rad(b_deg)
    cb, sb = np.cos(b), np.sin(b)
    x = R0 - d_kpc * cb * np.cos(l)
    y = d_kpc * cb * np.sin(l)
    z = d_kpc * sb
    R = np.hypot(x, y)
    r_sph = np.sqrt(R * R + z * z)
    thin = np.exp(-(R - R0) / 2.6 - np.abs(z) / 0.30)
    thick = 0.12 * np.exp(-(R - R0) / 2.0 - np.abs(z) / 0.90)
    bulge = 12.0 * np.exp(-0.5 * (r_sph / 0.85) ** 2)
    return np.maximum(thin + thick + bulge, 0.0)


def sample_split_normal(rng, med, lo, hi, clamp_lo, clamp_hi):
    sig_lo = max(med - lo, 1e-4)
    sig_hi = max(hi - med, 1e-4)
    for _ in range(100):
        z = rng.normal()
        val = med + (z * sig_hi if z >= 0 else z * sig_lo)
        if clamp_lo <= val <= clamp_hi:
            return float(val)
    return float(np.clip(med, clamp_lo, clamp_hi))


def sample_ds(rng, meta, l_deg, b_deg):
    d0 = meta.get('distance_gspphot', np.nan)
    dlo = meta.get('distance_gspphot_lower', np.nan)
    dhi = meta.get('distance_gspphot_upper', np.nan)
    if np.isfinite(d0) and np.isfinite(dlo) and np.isfinite(dhi) and 0 < dlo <= d0 <= dhi:
        return sample_split_normal(rng, float(d0) / 1000.0, float(dlo) / 1000.0, float(dhi) / 1000.0, 0.2, 15.0), 'gspphot'
    # Sightline density prior: p(D) ~ D^2 * rho_Gal(D, l, b)
    grid = np.linspace(0.2, 15.0, 300)
    w = (grid ** 2) * gal_density(grid, l_deg, b_deg)
    w /= w.sum()
    return float(rng.choice(grid, p=w)), 'galactic_model'


def sample_dl(rng, ds_kpc, l_deg, b_deg):
    # Microlensing cross-section weight along sightline: sqrt(Dl*(Ds-Dl)/Ds) * rho_Gal(Dl, l, b)
    u = np.linspace(0.05, 0.95, 200)
    dl = u * ds_kpc
    w = np.sqrt(dl * (ds_kpc - dl) / ds_kpc) * gal_density(dl, l_deg, b_deg)
    w /= w.sum()
    return float(rng.choice(dl, p=w))


def sample_rstar(rng, meta):
    for prefix, src in [('radius_gspphot', 'gspphot'), ('radius_flame', 'flame')]:
        r0 = meta.get(prefix, np.nan)
        rlo = meta.get(f'{prefix}_lower', np.nan)
        rhi = meta.get(f'{prefix}_upper', np.nan)
        if np.isfinite(r0) and np.isfinite(rlo) and np.isfinite(rhi) and 0 < rlo <= r0 <= rhi:
            return sample_split_normal(rng, float(r0), float(rlo), float(rhi), 0.1, 80.0), src
    giant = rng.random() < 0.25
    rr = 10.0 ** rng.uniform(*np.log10([3.0, 30.0] if giant else [0.6, 2.0]))
    return float(rr), 'prior'


def rng_for(sid, family, rep):
    key = f'phase12-holdout-locked-20261227:{sid}:{family}:{rep}'
    return np.random.default_rng(int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], 'big'))


def physical_draw(rng, p, meta, k, l_deg, b_deg, theta_mas, MAS, PC, RSUN, draw_until):
    rad = 10.0 ** rng.uniform(k, k + 1)
    ds, ds_src = sample_ds(rng, meta, l_deg, b_deg)
    dl = sample_dl(rng, ds, l_deg, b_deg)
    rr, r_src = sample_rstar(rng, meta)
    ab = abs(b_deg)
    sig_v = 45.0 if ab < 15.0 else (70.0 if ab < 35.0 else 100.0)
    speed = draw_until(rng, lambda: rng.rayleigh(sig_v), 10.0, 400.0)
    theta = theta_mas(rad, dl, ds)
    te = theta * MAS * dl * 1000.0 * PC / (speed * 1000.0 * 86400.0)
    pie = (1.0 / dl - 1.0 / ds) / theta
    rho = rr * RSUN / (ds * 1000.0 * PC) / (theta * MAS)
    return dict(
        log10_radius_lower=k, radius_km=float(rad),
        Ds_kpc=float(ds), ds_source=ds_src, Dl_kpc=float(dl),
        speed_kms=float(speed), sigma_v_kms=float(sig_v),
        stellar_radius_rsun=float(rr), rstar_source=r_src,
        rho=float(rho), source_fraction=float(rng.uniform(0.35, 1.0)),
        true_t0=float(rng.uniform(p.g_obs_time.min(), p.g_obs_time.max())),
        true_tE=float(te), true_thetaE=float(theta), true_piE=float(pie),
        true_u0=float(rng.choice([-1.0, 1.0]) * rng.uniform(0.05, 2.0)),
        true_phi=float(rng.uniform(-np.pi, np.pi)),
        old_in_bounds=bool(10.0 <= te <= 500.0 and pie <= 1.0 and theta <= 20.0),
        wide_in_bounds=bool(5.0 <= te <= 1000.0 and pie <= 3.0 and theta <= 40.0),
    )


def build_draws(data_root, repo_root):
    sys.path.insert(0, str(data_root / '02_code'))
    import dev_fit as F
    import phase11_simulate as S11
    from phase4_physics import theta_mas, MAS, PC, RSUN
    from phase6_develop import draw_until

    D = data_root / '01_data/phase12'
    V_real = data_root / '03_validation/phase12_holdout/real'
    sample = pd.read_csv(D / 'sample.csv', dtype={'source_id': str})
    ingest = pd.read_csv(V_real / 'ingest.csv', dtype={'source_id': str})
    ok_ids = set(ingest.loc[ingest.status.eq('ok'), 'source_id'])
    cad = sample[sample.group.eq('stable') & sample.previously_seen.eq(False) & sample.source_id.isin(ok_ids)].sort_values('source_id').reset_index(drop=True)

    rows = []
    F.D = D
    for rec in cad.to_dict('records'):
        sid = rec['source_id']
        l_deg, b_deg = gal_lb(float(rec['ra']), float(rec['dec']))
        p, a = F.load(sid)
        base_meta = dict(
            source_id=sid, field=rec['field'], group=rec['group'],
            data_dir='01_data/phase12', phot_g_mean_mag=float(rec['phot_g_mean_mag']),
            gal_l=l_deg, gal_b=b_deg, abs_b=abs(b_deg),
        )
        for k in R_DECADES:
            pr = physical_draw(rng_for(sid, f'phys_{k}', 0), p, rec, k, l_deg, b_deg, theta_mas, MAS, PC, RSUN, draw_until)
            for truth in ['ellis', 'point']:
                rows.append(dict(**base_meta, trial=f'r{k}_0_{truth}', truth=truth, **pr))
        for fam in FAMILIES:
            nr = S11.nuisance(rng_for(sid, fam, 0), p, a, 'scan_correlated' if fam == 'scan_correlated_h3' else fam)
            rows.append(dict(**base_meta, trial=f'{fam}_0', truth=fam, **nr))
    return cad, pd.DataFrame(rows)


def gen_signal(s, c, r, S11, P8):
    truth = r['truth']
    if truth == 'scan_correlated_h3':
        # DPAC-like stress test: 3rd AL scan-angle harmonic + 2nd G harmonic
        ang = np.arctan2(c.sin.to_numpy(), c.cos.to_numpy()) - r['orientation']
        ap = P8.match(np.arctan2(s.s, s.c), s.a.transit_id, s.p.transit_id) - r['orientation']
        env = lambda t: np.exp(-0.5 * ((t - r['t0']) / r['width']) ** 2)
        ratio = 1.0 + r['flux_amp'] * np.cos(2 * ap) * env(s.tp)
        shift = r['offset_amp_mas'] * np.cos(3 * ang) * env(c.t.to_numpy()) * np.where(c.agis, 1.0, 1.75)
        assert np.isfinite(ratio).all() and (ratio > 0).all() and np.isfinite(shift).all()
        return ratio, np.asarray(shift)
    return S11.signals(s, c, r)


def _worker(args):
    data_root, repo_root, sid, records, deadline = args
    data_root = Path(data_root)
    repo_root = Path(repo_root)
    sys.path.insert(0, str(data_root / '02_code'))
    sys.path.append(str(repo_root / '02_code'))
    import dev_fit as F
    import phase8_detector as P8
    import phase9_detector as P9
    import phase10_influence as P10
    import phase11_simulate as S11
    import phase12b_detector as P12B_DET
    from phase6_wide import Wide

    V = data_root / '03_validation/phase12_holdout/sim'
    dat = data_root / records[0]['data_dir']
    F.D = dat
    s = F.Search(sid, 1.0, 1.0)
    c = P8.ccd_data(s, dat, sid)
    W = Wide(s)
    _, aq = P8.quality_tables(s, c)
    shard = V / 'shards' / f'{sid}.csv'
    rows = pd.read_csv(shard, dtype={'source_id': str, 'trial': str, 'old_drop_transit': str, 'wide_drop_transit': str}, low_memory=False).to_dict('records') if shard.exists() else []
    done = {r['trial'] for r in rows}
    errors = []
    added = 0

    for r in records:
        if r['trial'] in done:
            continue
        if time.time() >= deadline:
            break
        try:
            ep = V / 'evidence' / f"{sid}_{r['trial']}"
            ratio, shift = gen_signal(s, c, r, S11, P8)
            f = s.ft + s.fbase * (ratio - 1.0)
            alshift = P8.convert_shift(c, shift, s.a.transit_id)
            w = s.wa + alshift

            # Visibility diagnostics (purely physical SNR before any fitting)
            n_g_3sig = int(np.sum(np.abs(s.fbase * (ratio - 1.0)) / s.sf >= 3.0))
            n_al_3sig = int(np.sum(np.abs(alshift) / s.sw >= 3.0))
            phys_vis = bool(n_g_3sig >= 2 or n_al_3sig >= 2)

            out_inj = V / 'injections'
            out_inj.mkdir(parents=True, exist_ok=True)
            ip = out_inj / f"{sid}_{r['trial']}.npz"
            tmp = ip.with_suffix('.tmp')
            with tmp.open('wb') as of:
                np.savez_compressed(of, ratio=ratio, ccd_shift=shift, G_flux=f, AL=w, al_shift=alshift)
            tmp.replace(ip)
            inj_sha = hashlib.sha256(ip.read_bytes()).hexdigest()

            ref, q = P8.reference(s, sid, f, w, dat, W)
            z8 = P8.screen(s, sid, f, w, c, shift, q, ref, dat, ep)
            z9 = P9.screen(s, sid, f, w, c, shift, q, ref, dat, z8, ep)
            z10 = P10.screen(s, sid, f, c, shift, dat, z9, ep)
            z12 = P12B_DET.screen(s, sid, f, w, c, shift, dat, {**ref, **z8, **z9, **z10}, ep)

            rec = dict(
                **r, **ref, **z8, **z9, **z10, **z12,
                n_transits=len(s.p), n_agis_transits=len(aq),
                agis_ccd_fraction=float(c.agis.mean()),
                n_g_3sig=n_g_3sig, n_al_3sig=n_al_3sig,
                physical_visible=phys_vis,
                injection_sha256=inj_sha,
                injection_path=str(ip.relative_to(data_root)),
                min_ratio=float(ratio.min()), max_shift_mas=float(np.max(np.abs(alshift))),
            )
            rows.append(rec)
            tcsv = shard.with_suffix('.tmp')
            pd.DataFrame(rows).to_csv(tcsv, index=False)
            tcsv.replace(shard)
            added += 1
        except Exception as exc:
            errors.append(dict(source_id=sid, trial=r['trial'], error=repr(exc), traceback=traceback.format_exc()))
            (V / 'shards' / f'{sid}_errors.json').write_text(json.dumps(errors, indent=2))
            print('ERROR', sid, r['trial'], repr(exc), flush=True)
        finally:
            F.D = dat
    return sid, len(rows), added, len(errors)


def combine(V, planned):
    parts = [pd.read_csv(p, dtype={'source_id': str, 'trial': str, 'old_drop_transit': str, 'wide_drop_transit': str}, low_memory=False) for p in sorted((V / 'shards').glob('*.csv'))]
    rows = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=['source_id', 'trial', 'truth'])
    assert not rows.duplicated(['source_id', 'trial']).any()
    tmp = (V / 'injection_scores.csv').with_suffix('.tmp')
    rows.to_csv(tmp, index=False)
    tmp.replace(V / 'injection_scores.csv')
    status = dict(planned=int(planned), scored=int(len(rows)), source_clusters=int(rows.source_id.nunique()), status='complete' if len(rows) == planned else 'incomplete')
    (V / 'status.json').write_text(json.dumps(status, indent=2) + '\n')
    return rows, status


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data-root', default='/home/antigravity/ellis_work/Ellis_Wormhole')
    ap.add_argument('--repo-root', default='/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--budget', type=int, default=420)
    ap.add_argument('--draw-only', action='store_true')
    args = ap.parse_args()

    data_root = Path(args.data_root).resolve()
    repo_root = Path(args.repo_root).resolve()
    V = data_root / '03_validation/phase12_holdout/sim'
    (V / 'shards').mkdir(parents=True, exist_ok=True)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

    # Verify both frozen Phase 12 and Phase 12b locks before drawing/scoring
    for mf in ['frozen_code.json', 'p12b_frozen_code.json']:
        for name, h in json.loads((repo_root / '03_validation/phase12' / mf).read_text()).items():
            cand = (repo_root / '02_code' / name) if name.startswith('phase12') else (data_root / '02_code' / name)
            assert sha(cand) == h, f'Hash mismatch on {name}'

    draws_path = V / 'draws.csv'
    cad_path = V / 'cadences.csv'
    man_path = V / 'draws_manifest.json'
    if draws_path.exists() and cad_path.exists() and man_path.exists():
        man = json.loads(man_path.read_text())
        assert sha(draws_path) == man['draws.csv'] and sha(cad_path) == man['cadences.csv']
        z = pd.read_csv(draws_path, dtype={'source_id': str, 'trial': str})
        cad = pd.read_csv(cad_path, dtype={'source_id': str})
    else:
        cad, z = build_draws(data_root, repo_root)
        cad.to_csv(cad_path, index=False)
        z.to_csv(draws_path, index=False)
        man = {'cadences.csv': sha(cad_path), 'draws.csv': sha(draws_path)}
        man_path.write_text(json.dumps(man, indent=2) + '\n')

    n_per = len(R_DECADES) * 2 + len(FAMILIES)
    print(f'PHASE12_GAL_LOCKED sources={len(cad)} trials={len(z)} per_source={n_per} ds_gspphot={int((z.ds_source=="gspphot").sum())}/{int(z.truth.isin(["ellis","point"]).sum())} rstar_gspphot={int((z.rstar_source=="gspphot").sum())}/{int(z.truth.isin(["ellis","point"]).sum())}', flush=True)
    if args.draw_only:
        return

    deadline = time.time() + args.budget
    jobs = []
    skipped = 0
    for sid, g in z.groupby('source_id'):
        sp = V / 'shards' / f'{sid}.csv'
        done_n = len(pd.read_csv(sp, dtype={'source_id': str, 'trial': str})) if sp.exists() else 0
        if done_n >= len(g):
            skipped += 1
            continue
        recs = [{k: v for k, v in r.items() if not pd.isna(v)} for r in g.to_dict('records')]
        jobs.append((len(g) - done_n, str(data_root), str(repo_root), sid, recs, deadline))
    jobs.sort(key=lambda x: (x[0], x[3]))
    print(f'CHUNK_START skipped={skipped} incomplete_sources={len(jobs)} remaining={sum(x[0] for x in jobs)} budget={args.budget}s', flush=True)
    if not jobs:
        rows, st = combine(V, len(z))
        print('ALL_COMPLETE', st, flush=True)
        return

    t0 = time.time()
    added_tot = 0
    err_tot = 0
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_worker, j[1:]) for j in jobs]
        for fut in cf.as_completed(futs):
            sid, nrows, added, nerr = fut.result()
            added_tot += added
            err_tot += nerr
            if added or nerr:
                print(f'SHARD {sid} rows={nrows}/{n_per} +{added} errs={nerr} elapsed={time.time()-t0:.1f}s', flush=True)

    rows, st = combine(V, len(z))
    print(f"CHUNK_DONE scored={st['scored']}/{st['planned']} +{added_tot} errs={err_tot} remaining={st['planned']-st['scored']} elapsed={time.time()-t0:.1f}s", flush=True)


if __name__ == '__main__':
    main()
