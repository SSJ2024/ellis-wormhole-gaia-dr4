"""Resume frozen Phase 11 calibration shards cleanly with a soft wall-clock budget.

Reads the SHA-256 verified frozen draws.csv (avoiding a 1-ULP libm text-serialization
difference in `assert z.to_csv(index=False) == draws.csv.read_text()`), verifies
numeric agreement (rtol=1e-12, atol=1e-12) against freshly regenerated draws,
and processes remaining events via `phase11_simulate.score` using the exact same
atomic shard format as `phase11_simulate.work`. Stops gracefully once the soft
time budget expires so worker processes finish cleanly without orphaned children.
"""
import concurrent.futures as cf
import io
import json
import sys
import time
import traceback
from pathlib import Path
import pandas as pd

ROOT = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
sys.path.insert(0, str(ROOT / '02_code'))
import dev_fit as F
import phase8_detector as P8
import phase11_simulate as S
from phase6_wide import Wide


def work_budget(job):
    sid, which, records, deadline = job
    dat = ROOT / records[0]['data_dir']
    F.D = dat
    s = F.Search(sid, 1., 1.)
    c = P8.ccd_data(s, dat, sid)
    W = Wide(s)
    _, aq = P8.quality_tables(s, c)
    path = S.V / which / 'shards' / f'{sid}.csv'
    rows = (
        pd.read_csv(path, dtype={'source_id': str, 'trial': str, 'old_drop_transit': str, 'wide_drop_transit': str})
        .to_dict('records')
        if path.exists() else []
    )
    done = {r['trial'] for r in rows}
    errors = []
    added = 0
    for r in records:
        if r['trial'] in done:
            continue
        if time.time() >= deadline:
            break
        try:
            z = S.score(s, c, W, sid, dat, r)
            z.update(n_transits=len(s.p), n_agis_transits=len(aq), agis_ccd_fraction=float(c.agis.mean()))
            rows.append(z)
            S.table(path, pd.DataFrame(rows))
            added += 1
        except Exception as e:
            errors.append(dict(source_id=sid, trial=r['trial'], error=repr(e), traceback=traceback.format_exc()))
            S.dump(S.V / which / 'shards' / f'{sid}_errors.json', errors)
            print('ERROR', which, sid, r['trial'], repr(e), flush=True)
        finally:
            F.D = dat
    return sid, len(rows), added, len(errors)


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    budget = int(sys.argv[2]) if len(sys.argv) > 2 else 450
    which = 'calibration'
    dest = S.V / which
    manifest = json.loads((dest / 'draws_manifest.json').read_text())
    for name, expected in manifest.items():
        actual = S.sha(dest / name)
        assert actual == expected, f'{name} sha mismatch: {actual} != {expected}'

    d_frozen = pd.read_csv(dest / 'cadences.csv', dtype={'source_id': str})
    z_frozen = pd.read_csv(dest / 'draws.csv', dtype={'source_id': str, 'trial': str})

    d_regen = S.cohort(which)
    z_regen = S.draw(which, d_regen)
    pd.testing.assert_frame_equal(
        pd.read_csv(io.StringIO(d_regen.to_csv(index=False)), dtype={'source_id': str}),
        d_frozen, check_exact=False, rtol=1e-12, atol=1e-12,
    )
    pd.testing.assert_frame_equal(
        pd.read_csv(io.StringIO(z_regen.to_csv(index=False)), dtype={'source_id': str, 'trial': str}),
        z_frozen, check_exact=False, rtol=1e-12, atol=1e-12,
    )

    deadline = time.time() + budget
    jobs = []
    skipped = 0
    for sid, g in z_frozen.groupby('source_id'):
        shard = dest / 'shards' / f'{sid}.csv'
        done_n = len(pd.read_csv(shard, dtype={'source_id': str, 'trial': str})) if shard.exists() else 0
        if done_n >= len(g):
            skipped += 1
            continue
        recs = [{k: v for k, v in r.items() if not pd.isna(v)} for r in g.to_dict('records')]
        jobs.append((len(g) - done_n, sid, which, recs))

    jobs.sort(key=lambda x: (x[0], x[1]))
    rem_events = sum(x[0] for x in jobs)
    print(f'CHUNK_START skipped={skipped} incomplete_sources={len(jobs)} remaining={rem_events} workers={workers} budget={budget}s', flush=True)
    if not jobs:
        rows = S.combine(which)
        print(f'ALL_COMPLETE {len(rows)}/{len(z_frozen)}', flush=True)
        return

    t0 = time.time()
    total_added = 0
    total_errs = 0
    with cf.ProcessPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(work_budget, (sid, w, recs, deadline)) for _, sid, w, recs in jobs]
        for fut in cf.as_completed(futs):
            sid, nrows, added, nerr = fut.result()
            total_added += added
            total_errs += nerr
            if added or nerr:
                print(f'SHARD {sid} rows={nrows}/32 +{added} errs={nerr} elapsed={time.time()-t0:.1f}s', flush=True)

    rows = S.combine(which)
    rem_after = len(z_frozen) - len(rows)
    print(f'CHUNK_DONE scored={len(rows)}/{len(z_frozen)} +{total_added} errs={total_errs} remaining={rem_after} elapsed={time.time()-t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
