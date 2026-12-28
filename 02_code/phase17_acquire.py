"""Acquire brand-new sky-disjoint Phase 17 Gaia DR4 cohort (Q01-Q06).

Uses async ESA UWS TAP with minimal-column equivalent ADQL (proven reliable in
Phase 16 when LEFT JOIN ap_xp timed out/aborted) plus gentle DataLink batching
(timeout 120s, batch sizes 5 -> 3 -> 2) with full SHA-256 receipts.

Also optionally ingests the 10 completed Phase 16 fresh R03/R04 addendum sources
when `--ingest-r03-r04` is passed, keeping Phase 16 raw files immutable.
"""
import argparse
import concurrent.futures as cf
import csv
import hashlib
import io
import json
import shutil
import time
import urllib.parse
import urllib.request
from pathlib import Path
import pandas as pd
import dev_prepare as P
import phase7_catalogue as Q
import phase13b_acquire as A

ROOT = Path(__file__).resolve().parents[1]
FIELDS = [
    ('Q01', 240.0, -65.0),  # low-lat l=321.2, b=-9.1, min_sep=20.7 deg
    ('Q02', 100.0, 0.0),    # low-lat l=211.6, b=-2.5, min_sep=20.6 deg
    ('Q03', 70.0, 5.0),     # mid-lat l=191.8, b=-26.2, min_sep=24.5 deg
    ('Q04', 330.0, 20.0),   # mid-lat l=77.0, b=-27.2, min_sep=24.4 deg
    ('Q05', 190.0, 5.0),    # high-lat l=295.4, b=+67.7, min_sep=30.0 deg
    ('Q06', 200.0, 60.0),   # high-lat l=116.4, b=+56.8, min_sep=25.8 deg
]
GROUPS = [
    ('stable', 8, "gs.phot_variable_flag='NON_VARIABLE'"),
    ('unclassified', 4, "gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL"),
    ('classified', 4, "gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('MICROLENSING')"),
]
DL = 'https://gea.esac.esa.int/data-server/data?'


def minimal_query(cell, limit):
    q = A.build_query(cell, limit)
    start = q.index(', ap.distance_gspphot')
    end = q.index(' FROM gaiadr4.gaia_source')
    q = q[:start] + q[end:]
    return q.replace('LEFT JOIN gaiadr4.ap_xp AS ap ON gs.source_id=ap.source_id ', '')


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    return sha_bytes(p.read_bytes())


def dl_batch(ids, product, raw_dir, batch_dir, work_root, timeout=120):
    tag = sha_bytes(','.join(ids).encode())[:14]
    bp = batch_dir / f'{tag}_{product}.csv'
    url = DL + urllib.parse.urlencode(dict(
        ID=','.join(ids), RELEASE='Gaia DR4', FORMAT='CSV',
        DATA_STRUCTURE='DATAMODEL_GAIA', RETRIEVAL_TYPE=product.upper(),
    ))
    log = dict(requested=list(ids), product=product, url=url)
    t0 = time.time()
    try:
        if bp.exists():
            raw = bp.read_bytes()
        else:
            req = urllib.request.Request(url, headers={'User-Agent': 'ellis-wormhole-phase17/1.0'})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read()
        text = raw.decode('utf-8-sig')
        reader = csv.reader(io.StringIO(text))
        head = next(reader)
        ix = head.index('source_id')
        out = {}
        id_set = set(ids)
        for row in reader:
            if len(row) != len(head) or row[ix] not in id_set:
                raise ValueError(f'Unexpected CSV row for {product}')
            out.setdefault(row[ix], []).append(row)
        bp.parent.mkdir(parents=True, exist_ok=True)
        bp.write_bytes(raw)
        rec = []
        for sid, rows in sorted(out.items()):
            path = raw_dir / sid / f'{product}.csv'
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open('w', newline='') as f:
                w = csv.writer(f)
                w.writerow(head)
                w.writerows(rows)
            rec.append(dict(
                source_id=sid,
                file=str(path.relative_to(work_root)),
                sha256=sha_file(path),
                rows=len(rows),
                bytes=path.stat().st_size,
            ))
        log.update(
            status='ok',
            elapsed_s=round(time.time() - t0, 2),
            file=str(bp.relative_to(work_root)),
            sha256=sha_bytes(raw),
            received=rec,
            missing=sorted(id_set - set(out)),
        )
    except Exception as exc:
        log.update(status='failed', elapsed_s=round(time.time() - t0, 2), error=repr(exc), received=[], missing=list(ids))
    print('P17 DL', product, log['status'], len(log['received']), '/', len(ids), f"{log['elapsed_s']}s", flush=True)
    return log


def collect_prior_ids(work_root):
    prior = {'4511290951726598656', '4700349128558770560'}
    for base in (ROOT, work_root):
        for p in sorted((base / '01_data').glob('*/sample.csv')):
            if p.parent.name == 'phase17_fresh':
                continue
            try:
                prior.update(pd.read_csv(p, dtype={'source_id': str}, usecols=['source_id']).source_id.dropna())
            except Exception:
                pass
    for base in (ROOT, work_root):
        for p in sorted((base / '03_validation').rglob('cadences.csv')):
            if 'phase17' in p.parts:
                continue
            try:
                prior.update(pd.read_csv(p, dtype={'source_id': str}, usecols=['source_id']).source_id.dropna())
            except Exception:
                pass
    return prior


def ingest_r03_r04_addendum(work_root):
    """Pair & ingest the 10 completed R03/R04 sources into phase16_fresh_addendum."""
    src_fresh = work_root / '01_data/phase16_fresh'
    add_dir = work_root / '01_data/phase16_fresh_addendum'
    if not (add_dir / 'manifest.json').exists():
        print('No R03/R04 addendum manifest found; skipping.', flush=True)
        return
    ids = [
        '2873385661360172288', '2867149605068959104', '2861241310617405824',
        '2867224204356994432', '2861105692730222720',
        '6367720540274580736', '6367765796347268864', '6366630035195577600',
        '6366308767344907136', '6366555401546236672',
    ]
    P.D = add_dir
    P.R = add_dir / 'raw'
    P.O = add_dir / 'derived'
    P.O.mkdir(parents=True, exist_ok=True)
    rows = []
    for sid in ids:
        dst_phot = P.R / sid / 'epoch_photometry.csv'
        src_phot = src_fresh / 'raw' / sid / 'epoch_photometry.csv'
        if src_phot.exists() and not dst_phot.exists():
            dst_phot.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src_phot, dst_phot)
        if not (dst_phot.exists() and (P.R / sid / 'epoch_astrometry.csv').exists()):
            rows.append(dict(source_id=sid, status='missing_product'))
            continue
        try:
            r = P.process(sid)
        except Exception as exc:
            r = dict(source_id=sid, status='error', error=repr(exc))
        rows.append(r)
        print('ADDENDUM INGEST', sid, r.get('status'), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(add_dir / 'ingest.csv', index=False)
    print('R03/R04 ADDENDUM COMPLETE:', int(df.status.eq('ok').sum()), '/', len(ids), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_work_p17')
    ap.add_argument('--skip-catalogue', action='store_true')
    ap.add_argument('--skip-datalink', action='store_true')
    ap.add_argument('--ingest-r03-r04', action='store_true')
    ap.add_argument('--r03-r04-root', default='/home/antigravity/ellis_work')
    ap.add_argument('--budget', type=int, default=1800)
    ap.add_argument('--workers', type=int, default=3)
    args = ap.parse_args()
    end = time.time() + args.budget

    if args.ingest_r03_r04:
        ingest_r03_r04_addendum(Path(args.r03_r04_root).resolve())

    W = Path(args.work_dir).resolve()
    D = W / '01_data/phase17_fresh'
    V = W / '03_validation/phase17/acquisition'
    for p in (D / 'catalogue', D / 'raw', D / 'batches', D / 'derived', V / 'jobs'):
        p.mkdir(parents=True, exist_ok=True)

    Q.ROOT = W
    Q.V = V
    Q.D = D
    Q.C = D / 'catalogue'
    Q.query = minimal_query

    cells = [(f, g, r, d, n, clause, 50_000_000) for f, r, d in FIELDS for g, n, clause in GROUPS]
    mpath = V / 'catalogue_manifest.json'
    logs = json.loads(mpath.read_text()) if mpath.exists() else []

    def fetch_cell(cell):
        res = []
        for lim in (50_000_000, 500_000_000, None):
            if time.time() >= end:
                break
            y = Q.one(cell, lim)
            res.append(y)
            if y['status'] == 'terminal_error':
                label = str(lim) if lim else 'full'
                jp = V / 'jobs' / f'{cell[0]}_{cell[1]}_{label}.json'
                if jp.exists():
                    old = jp.with_name(jp.stem + '_first_attempt.json')
                    if not old.exists():
                        jp.rename(old)
                        y = Q.one(cell, lim)
                        res.append(y)
            if y['status'] != 'short_prefix':
                break
        return res

    if not args.skip_catalogue:
        todo = [z for z in cells if not (D / 'catalogue' / f'{z[0]}_{z[1]}.csv').exists()]
        if todo:
            with cf.ThreadPoolExecutor(max_workers=3) as ex:
                for fut in cf.as_completed([ex.submit(fetch_cell, z) for z in todo]):
                    res = fut.result()
                    logs.extend(res)
                    Q.save(mpath, logs)
                    print('P17 CAT', res[-1]['field'], res[-1]['group'], res[-1]['status'], res[-1].get('n'), flush=True)

    prior = collect_prior_ids(Path(args.r03_r04_root).resolve())
    frames = []
    for f, _, _ in FIELDS:
        for g, _, _ in GROUPS:
            cp = D / 'catalogue' / f'{f}_{g}.csv'
            if not cp.exists():
                continue
            t = pd.read_csv(cp, dtype={'source_id': str})
            t['field'] = f
            t['group'] = g
            t['previously_seen'] = t.source_id.isin(prior)
            frames.append(t)
    if not frames:
        print('NO CATALOGUE CELLS RETRIEVED', flush=True)
        return
    sample = pd.concat(frames, ignore_index=True)
    assert sample.source_id.is_unique
    sample.to_csv(D / 'sample.csv', index=False)
    sample.to_csv(V / 'selected_full_sample.csv', index=False)
    ids = sample.loc[~sample.previously_seen, 'source_id'].tolist()
    print(f'P17 SELECTED {len(sample)} (disjoint={len(ids)}, overlap={int(sample.previously_seen.sum())}, cells={len(frames)}/{len(cells)})', flush=True)

    bpath = V / 'batch_manifest.json'
    blogs = json.loads(bpath.read_text()) if bpath.exists() else []
    if not args.skip_datalink:
        for size, workers in ((5, args.workers), (3, 2), (2, 2), (1, 2)):
            received = {(x['source_id'], r['product']) for r in blogs for x in r.get('received', [])}
            jobs = []
            for prod in ('epoch_photometry', 'epoch_astrometry'):
                rem = [i for i in ids if (i, prod) not in received]
                jobs += [(rem[j:j + size], prod) for j in range(0, len(rem), size)]
            if not jobs or time.time() >= end:
                break
            print(f'P17 DATALINK pass size={size} workers={workers} jobs={len(jobs)}', flush=True)
            with cf.ThreadPoolExecutor(max_workers=workers) as ex:
                futs = [ex.submit(dl_batch, j[0], j[1], D / 'raw', D / 'batches', W, 120) for j in jobs]
                for fut in cf.as_completed(futs):
                    r = fut.result()
                    blogs.append(r)
                    Q.save(bpath, blogs)

    products = {(x['source_id'], r['product']): x for r in blogs for x in r.get('received', [])}
    acq = sample[['source_id', 'field', 'group', 'previously_seen']].copy()
    acq['has_phot'] = acq.source_id.map(lambda s: (s, 'epoch_photometry') in products)
    acq['has_ast'] = acq.source_id.map(lambda s: (s, 'epoch_astrometry') in products)
    acq.to_csv(V / 'acquisition_audit.csv', index=False)

    ing_path = V / 'ingest.csv'
    rows = pd.read_csv(ing_path, dtype={'source_id': str}).to_dict('records') if ing_path.exists() else []
    done = {r['source_id'] for r in rows if r.get('status') == 'ok'}
    P.D = D
    P.R = D / 'raw'
    P.O = D / 'derived'
    for sid in ids:
        if sid in done or not all((sid, prod) in products for prod in ('epoch_photometry', 'epoch_astrometry')):
            continue
        for prod in ('epoch_photometry', 'epoch_astrometry'):
            rec = products[(sid, prod)]
            assert sha_file(W / rec['file']) == rec['sha256'], (sid, prod)
        try:
            r = P.process(sid)
        except Exception as exc:
            r = dict(source_id=sid, status='error', error=repr(exc))
        rows = [q for q in rows if q['source_id'] != sid] + [r]
        pd.DataFrame(rows).to_csv(ing_path, index=False)
    print(
        'P17 ACQ DONE:', len(ids), 'disjoint,',
        int((acq.has_phot & acq.has_ast).sum()), 'paired,',
        sum(r.get('status') == 'ok' for r in rows), 'ingested',
        flush=True,
    )


if __name__ == '__main__':
    main()
