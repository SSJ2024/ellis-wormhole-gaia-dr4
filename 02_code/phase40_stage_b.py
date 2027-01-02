"""Phase 40 Stage B (Objective 3): Public Gaia DR4 Epoch DataLink & KMTNet DIAPL Retrieval.

Strict KMTNet data policy compliance (https://kmtnet.kasi.re.kr/kmtnet-eng/02/):
  - Raw KMTNet light-curve CSVs and raw Gaia DR4 epoch CSVs are written ONLY to
    the .gitignored directory `03_validation/phase40/raw_private/`.
  - Only SHA-256 hashes, row/file counts, match separations, marker counts, and
    timing metadata are written to `03_validation/phase40/results/` for public reproducibility.

Notes:
  - KMTNet POST batch endpoint returned Apache HTTP 403; the public read-only GET
    endpoint (`?search_type=radec&...`) + `?action=download_lc&lcid=...` works with
    HTTP 200 and exposes the full `kmtnetSearchMarkers` list within 5.0" for
    crossmatch ambiguity auditing (including overlapping BLG02/42 and BLG03/43 fields).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import pathlib
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import phase33_transport as T33

KMTNET_SEARCH_URL = 'https://kmtnet.kasi.re.kr/search/'
UA = 'EllisWormhole-Phase40/1.0 (public archive feasibility pilot)'


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _http_get(url: str, timeout: int = 120, accept: str = '*/*', retries: int = 3) -> bytes:
    err = None
    for att in range(retries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': UA, 'Accept': accept})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            err = exc
            if isinstance(exc, urllib.error.HTTPError) and exc.code in (400, 403, 404):
                break
            time.sleep(2.5 * (att + 1))
    raise err


def _fetch_one_gaia_batch(
    kind: str,
    tag: str,
    allow,
    b_idx: int,
    group: list[str],
    raw_dir: pathlib.Path,
    out_per_star: pathlib.Path,
    timeout: int,
) -> tuple[list[dict], list[str]]:
    if all((out_per_star / f'{sid}_{tag}.csv').exists() and (out_per_star / f'{sid}_{tag}.csv').stat().st_size > 0 for sid in group):
        return [{'source_id': sid, 'kind': kind, 'status': 'CACHED', 'bytes': (out_per_star / f'{sid}_{tag}.csv').stat().st_size,
                 'sha256': sha256_file(out_per_star / f'{sid}_{tag}.csv'), 'batch': b_idx} for sid in group], []
    zip_p = raw_dir / f'bulk_{tag}_b{b_idx:02d}.zip'
    uri = T33.bulk_url(group, kind)
    t0 = time.time()
    for att in range(3):
        try:
            if zip_p.exists() and zip_p.stat().st_size > 0 and att == 0:
                data = zip_p.read_bytes()
            else:
                data = _http_get(uri, timeout=timeout, accept='application/zip,text/csv,*/*', retries=1)
            parts = T33.split_payload(data, group, allow)
            zip_p.write_bytes(data)
            recs = []
            for sid, payload in parts.items():
                sp = out_per_star / f'{sid}_{tag}.csv'
                sp.write_bytes(payload)
                recs.append({'source_id': sid, 'kind': kind, 'status': 'OK',
                             'bytes': len(payload), 'sha256': sha256_bytes(payload), 'batch': b_idx})
            print(f'[P40-GAIA] {tag} b{b_idx:02d}: {len(group)}/{len(group)} OK ({len(data):,} B, {time.time()-t0:.1f}s)', flush=True)
            return recs, []
        except Exception as exc:
            print(f'[P40-GAIA] {tag} b{b_idx:02d} att{att} err: {exc}', flush=True)
            time.sleep(3 * (att + 1))

    # Fallback per ID
    recs = []
    failed = []
    for sid in group:
        sp = out_per_star / f'{sid}_{tag}.csv'
        if sp.exists() and sp.stat().st_size > 0:
            recs.append({'source_id': sid, 'kind': kind, 'status': 'CACHED', 'bytes': sp.stat().st_size,
                         'sha256': sha256_file(sp), 'batch': b_idx})
            continue
        try:
            d1 = _http_get(T33.bulk_url([sid], kind), timeout=timeout, accept='application/zip,text/csv,*/*', retries=2)
            parts1 = T33.split_payload(d1, [sid], allow)
            sp.write_bytes(parts1[sid])
            recs.append({'source_id': sid, 'kind': kind, 'status': 'OK_SINGLE',
                         'bytes': len(parts1[sid]), 'sha256': sha256_bytes(parts1[sid]), 'batch': b_idx})
            print(f'[P40-GAIA] {tag} single {sid}: OK', flush=True)
        except Exception as exc:
            failed.append(sid)
            recs.append({'source_id': sid, 'kind': kind, 'status': 'FAILED', 'bytes': 0, 'sha256': '', 'batch': b_idx, 'error': repr(exc)})
            print(f'[P40-GAIA] {tag} single {sid}: FAILED {exc}', flush=True)
    return recs, failed


def fetch_gaia_epochs(
    cohort_df: pd.DataFrame,
    raw_dir: pathlib.Path,
    batch_size: int = 5,
    workers: int = 4,
    timeout: int = 240,
) -> dict:
    """Retrieve EPOCH_ASTROMETRY & EPOCH_PHOTOMETRY using polite parallel ESA DataLink bulk ZIPs."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    out_per_star = raw_dir / 'per_star'
    out_per_star.mkdir(parents=True, exist_ok=True)
    ids_all = cohort_df['gaia_source_id'].astype(str).tolist()
    jobs = []
    for kind, (tag, allow) in T33.KINDS.items():
        for b_idx, i in enumerate(range(0, len(ids_all), batch_size)):
            jobs.append((kind, tag, allow, b_idx, ids_all[i:i + batch_size]))

    all_recs = []
    failed_by_kind = {k: [] for k in T33.KINDS}
    ok_by_kind = {k: set() for k in T33.KINDS}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_fetch_one_gaia_batch, k, tag, allow, bi, grp, raw_dir, out_per_star, timeout)
                for k, tag, allow, bi, grp in jobs]
        for fut in as_completed(futs):
            recs, fails = fut.result()
            all_recs.extend(recs)
            for r in recs:
                if r['status'].startswith(('OK', 'CACHED')):
                    ok_by_kind[r['kind']].add(r['source_id'])
                else:
                    failed_by_kind[r['kind']].append(r['source_id'])

    summary = {
        k: {'requested': len(ids_all), 'ok': len(ok_by_kind[k]), 'failed': len(failed_by_kind[k]), 'failed_ids': sorted(failed_by_kind[k])}
        for k in T33.KINDS
    }
    return {'summary': summary, 'records': all_recs}


def _fetch_one_kmtnet_star(row: dict, raw_dir: pathlib.Path, arcsec: float, timeout: int) -> dict:
    sid = str(row['gaia_source_id'])
    ra = float(row['gaia_ra'])
    dec = float(row['gaia_dec'])
    field = str(row['field'])
    meta_p = raw_dir / 'markers' / f'{sid}.json'
    csv_dir = raw_dir / 'csv'
    meta_p.parent.mkdir(parents=True, exist_ok=True)
    csv_dir.mkdir(parents=True, exist_ok=True)

    if meta_p.exists():
        m = json.loads(meta_p.read_text())
        if m.get('status') in ('OK', 'NO_MATCH'):
            return m

    q_url = KMTNET_SEARCH_URL + '?' + urllib.parse.urlencode({
        'search_type': 'radec', 'ra': f'{ra:.6f}', 'dec': f'{dec:.6f}',
        'ra_type': 'decimal_degree', 'arcsec': f'{arcsec:.2f}',
    })
    t0 = time.time()
    try:
        html_bytes = _http_get(q_url, timeout=45, retries=3)
        html_txt = html_bytes.decode('utf-8', errors='replace')
        mm = re.search(r'const kmtnetSearchMarkers = (\[.*?\]);', html_txt, re.S)
        markers = json.loads(mm.group(1)) if mm else []
        markers = sorted(markers, key=lambda x: (float(x.get('dist', 999.0)), str(x.get('lcid', ''))))
    except Exception as exc:
        rec = {'source_id': sid, 'field': field, 'status': 'SEARCH_ERROR', 'error': repr(exc), 'n_markers_5as': 0, 'downloaded': []}
        meta_p.write_text(json.dumps(rec, indent=2) + '\n')
        return rec

    if not markers:
        rec = {'source_id': sid, 'field': field, 'status': 'NO_MATCH', 'n_markers_5as': 0,
               'n_within_0p5': 0, 'n_within_1p0': 0, 'n_within_2p0': 0, 'nearest_dist_as': None,
               'nearest_lcid': '', 'second_dist_as': None, 'markers': [], 'downloaded': [],
               'elapsed_s': round(time.time() - t0, 2)}
        meta_p.write_text(json.dumps(rec, indent=2) + '\n')
        return rec

    # Download nearest match, PLUS overlapping field twin if within 0.05" of nearest (e.g. BLG02/42, BLG03/43)
    d0 = float(markers[0]['dist'])
    to_dl = [markers[0]]
    seen_fields = {str(markers[0]['lcid'])[:5]}
    for mk in markers[1:]:
        fl_pref = str(mk['lcid'])[:5]
        if float(mk['dist']) <= min(1.5, d0 + 0.05) and fl_pref not in seen_fields and len(to_dl) < 2:
            to_dl.append(mk)
            seen_fields.add(fl_pref)

    downloaded = []
    for mk in to_dl:
        lcid = str(mk['lcid'])
        cp = csv_dir / f'{sid}__{lcid}.csv'
        if not (cp.exists() and cp.stat().st_size > 0):
            dl_url = KMTNET_SEARCH_URL + '?' + urllib.parse.urlencode({'action': 'download_lc', 'lcid': lcid})
            csv_b = _http_get(dl_url, timeout=timeout, retries=3)
            if not csv_b.startswith(b'date,flux,'):
                raise RuntimeError(f'Unexpected CSV header for {lcid}: {csv_b[:80]!r}')
            cp.write_bytes(csv_b)
        n_rows = max(0, cp.read_bytes().count(b'\n') - 1)
        downloaded.append({
            'lcid': lcid,
            'field_prefix': lcid[:5],
            'dist_as': round(float(mk['dist']), 4),
            'bytes': cp.stat().st_size,
            'sha256': sha256_file(cp),
            'n_rows': int(n_rows),
        })

    # Measure distinct physical star companions (collapse BLG02/42 same-position twins)
    distinct_d = []
    for mk in markers:
        dm = float(mk['dist'])
        if not distinct_d or abs(dm - distinct_d[-1]) > 0.05:
            distinct_d.append(dm)

    rec = {
        'source_id': sid,
        'field': field,
        'status': 'OK',
        'n_markers_5as': len(markers),
        'n_within_0p5': sum(float(x['dist']) <= 0.5 for x in markers),
        'n_within_1p0': sum(float(x['dist']) <= 1.0 for x in markers),
        'n_within_2p0': sum(float(x['dist']) <= 2.0 for x in markers),
        'n_distinct_within_1p0': sum(d <= 1.0 for d in distinct_d),
        'n_distinct_within_2p0': sum(d <= 2.0 for d in distinct_d),
        'nearest_dist_as': round(d0, 4),
        'nearest_lcid': str(markers[0]['lcid']),
        'second_distinct_dist_as': round(distinct_d[1], 4) if len(distinct_d) >= 2 else None,
        'downloaded': downloaded,
        'elapsed_s': round(time.time() - t0, 2),
    }
    meta_p.write_text(json.dumps(rec, indent=2) + '\n')
    return rec


def fetch_kmtnet_all(
    cohort_df: pd.DataFrame,
    raw_dir: pathlib.Path,
    arcsec: float = 5.0,
    workers: int = 2,
    timeout: int = 120,
) -> dict:
    """Retrieve KMTNet I-band DIAPL CSVs politely via GET /search/ + action=download_lc."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    rows = cohort_df.to_dict('records')
    t0 = time.time()
    results = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_fetch_one_kmtnet_star, r, raw_dir, arcsec, timeout) for r in rows]
        for idx, fut in enumerate(as_completed(futs), 1):
            rec = fut.result()
            results.append(rec)
            if idx % 10 == 0 or idx == len(rows):
                ok = sum(x['status'] == 'OK' for x in results)
                nm = sum(x['status'] == 'NO_MATCH' for x in results)
                er = len(results) - ok - nm
                print(f'[P40-KMT] {idx}/{len(rows)} (OK={ok}, NO_MATCH={nm}, ERR={er}, {time.time()-t0:.1f}s)', flush=True)

    results.sort(key=lambda x: (x['field'], x['source_id']))
    tot_bytes = sum(d['bytes'] for x in results for d in x.get('downloaded', []))
    tot_files = sum(len(x.get('downloaded', [])) for x in results)
    by_field = {}
    for f in sorted({x['field'] for x in results}):
        sub = [x for x in results if x['field'] == f]
        by_field[f] = {
            'n': len(sub),
            'ok': sum(x['status'] == 'OK' for x in sub),
            'no_match': sum(x['status'] == 'NO_MATCH' for x in sub),
            'err': sum(x['status'] not in ('OK', 'NO_MATCH') for x in sub),
            'match_le_0p5': sum(x['status'] == 'OK' and x['nearest_dist_as'] <= 0.5 for x in sub),
            'match_le_1p0': sum(x['status'] == 'OK' and x['nearest_dist_as'] <= 1.0 for x in sub),
            'n_with_twin_stream': sum(len(x.get('downloaded', [])) >= 2 for x in sub),
        }

    meta = {
        'endpoint': KMTNET_SEARCH_URL,
        'transport': 'GET_radec_and_action_download_lc',
        'post_batch_note': 'Official POST batch_init returned Apache HTTP 403; switched to public read-only GET endpoints which also expose full 5 arcsec kmtnetSearchMarkers.',
        'arcsec_radius': arcsec,
        'n_requested': len(rows),
        'ok_count': sum(x['status'] == 'OK' for x in results),
        'no_match_count': sum(x['status'] == 'NO_MATCH' for x in results),
        'error_count': sum(x['status'] not in ('OK', 'NO_MATCH') for x in results),
        'total_csv_files': tot_files,
        'total_bytes': tot_bytes,
        'elapsed_s': round(time.time() - t0, 2),
        'by_field': by_field,
        'targets': results,
        'redistribution_note': 'Raw KMTNet CSVs retained ONLY in .gitignored raw_private/ per KASI policy (no third-party redistribution).',
    }
    return meta


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', choices=['all', 'gaia', 'kmtnet'], default='all')
    ap.add_argument('--gaia-batch-size', type=int, default=5)
    ap.add_argument('--gaia-workers', type=int, default=4)
    ap.add_argument('--kmt-workers', type=int, default=2)
    ap.add_argument('--kmt-arcsec', type=float, default=5.0)
    args = ap.parse_args()

    out_dir = ROOT / '03_validation/phase40/results'
    priv_dir = ROOT / '03_validation/phase40/raw_private'
    coh_path = out_dir / 'cohort_100_catalog.csv'
    cohort = pd.read_csv(coh_path, dtype={'gaia_source_id': str})
    assert len(cohort) == 100, f'Expected 100 stars, got {len(cohort)}'

    if args.only in ('all', 'kmtnet'):
        print('=== P40 STAGE B: KMTNet GET Retrieval ===', flush=True)
        kmt_meta = fetch_kmtnet_all(cohort, priv_dir / 'kmtnet', arcsec=args.kmt_arcsec, workers=args.kmt_workers)
        (out_dir / 'kmtnet_acquisition_summary.json').write_text(json.dumps(kmt_meta, indent=2) + '\n')
        print(f'[P40-KMT] DONE: OK={kmt_meta["ok_count"]}, NO_MATCH={kmt_meta["no_match_count"]}, '
              f'ERR={kmt_meta["error_count"]}, files={kmt_meta["total_csv_files"]}, bytes={kmt_meta["total_bytes"]:,}', flush=True)

    if args.only in ('all', 'gaia'):
        print('=== P40 STAGE B: Gaia DR4 Epoch Retrieval ===', flush=True)
        g_meta = fetch_gaia_epochs(cohort, priv_dir / 'gaia_epochs', batch_size=args.gaia_batch_size, workers=args.gaia_workers)
        (out_dir / 'gaia_acquisition_summary.json').write_text(json.dumps(g_meta['summary'], indent=2) + '\n')
        print(f'[P40-GAIA] DONE: {json.dumps(g_meta["summary"], indent=2)}', flush=True)


if __name__ == '__main__':
    main()

