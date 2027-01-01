"""Phase 35 Part B Stage A: Deterministic metadata-only enrollment across the 20 northern cones.

Reuses Phase 33's audited Gaia DR4 TAP helpers (separate all_source_flags and nss_multiplicity
IN queries, no multi-table joins, no epoch access) with:
  - Namespace: phase35-northern-completion-v1:{field}:{gaia_source_id}
  - Quota: 27 new eligible stars per field x 20 fields = 540 max (no inter-field replacement)
  - Exclusions: exact verified union of 6,869 historical Gaia DR4 IDs
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import pathlib
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal

from scipy.spatial import cKDTree

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase25_cadence as C
import phase25_metadata as P
import phase28_stage_a as A28
import phase28_stage_b as B28
import phase32_common as C32
import phase32_stage_a as A32
import phase33_stage_a as A33

NS = 'phase35-northern-completion-v1'
QUOTA_PER_FIELD = 27
FIELDS = A33.FIELDS  # exact 20 northern cones in Phase 33 interleaved longitude order
WINDOWS = A32.WINDOWS_99
EXPECTED_EXCLUSIONS_COUNT = 6869
EXPECTED_EXCLUSIONS_SHA256 = '223d1e0a495d3152201d130bfcd3b86bae7a05c382422088b9cf4f81277f3f08'
MAX_BATCH_SIZE = 100


def exclusions_sha256(ids: set[str]) -> str:
    payload = ('\n'.join(sorted(ids, key=int)) + '\n').encode('ascii')
    return hashlib.sha256(payload).hexdigest()


def build_exclusions(repo_root: pathlib.Path = pathlib.Path('.')) -> tuple[set[str], dict]:
    """Build and verify the exact 6,869 historical exclusion union from committed repo records."""
    with (repo_root / '03_validation/phase32/results/historical_exclusions_gaia.csv').open() as fh:
        p32_old = {r['source_id'].strip() for r in csv.DictReader(fh)}
    with (repo_root / '03_validation/phase32/results/cohort_lock.csv').open() as fh:
        p32_enr = {r['gaia_source_id'].strip() for r in csv.DictReader(fh)}
    comm_ptr = json.loads((repo_root / '03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json').read_text())
    with zipfile.ZipFile(repo_root / comm_ptr['archive_path']) as zf:
        p33_comm = {
            r['gaia_source_id'].strip()
            for r in csv.DictReader(line.decode() for line in zf.open('cohort_lock.csv'))
        }
    prog = json.loads((repo_root / '03_validation/phase33/expansion/PROGRESS_SUMMARY.json').read_text())
    p33_exp: set[str] = set()
    n_batches = 0
    for b in prog['by_batch']:
        bp = b['batch']
        if bp.startswith('/tmp/'):
            continue
        n_batches += 1
        with (repo_root / bp / 'cohort_lock.csv').open() as fh:
            p33_exp |= {r['gaia_source_id'].strip() for r in csv.DictReader(fh)}

    union = p32_old | p32_enr | p33_comm | p33_exp
    sha = exclusions_sha256(union)
    assert len(p32_old) == 3809 and len(p32_enr) == 160 and not (p32_old & p32_enr)
    assert len(p33_comm) == 100 and len(p33_exp) == 2800 and n_batches == 29
    assert not ((p32_old | p32_enr) & (p33_comm | p33_exp))
    assert not (p33_comm & p33_exp)
    assert len(union) == EXPECTED_EXCLUSIONS_COUNT, f'Exclusions count mismatch: {len(union)} != {EXPECTED_EXCLUSIONS_COUNT}'
    assert sha == EXPECTED_EXCLUSIONS_SHA256, f'Exclusions SHA mismatch: {sha} != {EXPECTED_EXCLUSIONS_SHA256}'
    meta = {
        'p32_historical_exclusions': len(p32_old),
        'p32_enrolled': len(p32_enr),
        'p33_commissioning_enrolled': len(p33_comm),
        'p33_expansion_batches': n_batches,
        'p33_expansion_enrolled': len(p33_exp),
        'exact_union_excluded': len(union),
        'sha256_sorted_exclusions': sha,
    }
    return union, meta


def enroll_field(raw: A28.RawP28, field: str, geo: tuple, excl: set[str], quota: int = QUOTA_PER_FIELD) -> tuple[list[dict], list[dict]]:
    """Enroll up to `quota` new isolated stars in `field` using Part B hash namespace."""
    rows = A33.field_parent(raw, field, geo)
    ranked = sorted(rows, key=lambda x: hashlib.sha256(f"{NS}:{field}:{x['source_id']}".encode('ascii')).hexdigest())
    ledger: list[dict] = []
    eligible: list[dict] = []
    for rank, g in enumerate(ranked, 1):
        sid = g['source_id']
        pm = (C.fl(g['pmra']), C.fl(g['pmdec']))
        r = dict(
            field=field,
            sha256_order_rank=rank,
            sha256_key=hashlib.sha256(f'{NS}:{field}:{sid}'.encode('ascii')).hexdigest(),
            **g,
            disposition='NOT_CHECKED',
        )
        if sid in excl:
            r['disposition'] = 'HISTORICAL_EXCLUDED'
        elif not C.valid(*pm) or math.hypot(*pm) > 50.0:
            r['disposition'] = 'PM_UNKNOWN_OR_GT50'
        else:
            eligible.append(r)
        ledger.append(r)

    selected: list[dict] = []
    for i in range(0, len(eligible), 50):
        if len(selected) >= quota:
            break
        batch = eligible[i:i + 50]
        key = f'{field}_b{i // 50:03}'
        fm = A33.query_ids(raw, key + '_flags', 'gaiadr4.all_source_flags', A32.FLAG_COLS, [r['source_id'] for r in batch])
        candidates: list[dict] = []
        for r in batch:
            flag = fm.get(r['source_id'])
            if not flag:
                r['disposition'] = 'FLAGS_UNKNOWN'
                continue
            if not flag['has_epoch_astrometry'].strip() or not flag['has_epoch_photometry'].strip():
                r['disposition'] = 'FLAGS_UNKNOWN'
                continue
            if not (P.boolean(flag['has_epoch_astrometry']) is True and P.boolean(flag['has_epoch_photometry']) is True):
                r['disposition'] = 'FLAGS_NOT_BOTH_TRUE'
                continue
            candidates.append(r)
        if not candidates:
            continue
        nb = A33.neighbor_rows(raw, key + '_neighbors', candidates)
        tree = cKDTree(A33.xyz([float(n['ra']) for n in nb], [float(n['dec']) for n in nb]))
        for g in candidates:
            if len(selected) >= quota:
                break
            sid = g['source_id']
            star = dict(gaia_source_id=sid, gaia_ra=g['ra'], gaia_dec=g['dec'], gaia_g_mag=g['phot_g_mean_mag'])
            local = [nb[j] for j in tree.query_ball_point(A33.xyz(float(g['ra']), float(g['dec'])), 2 * math.sin(math.radians(26 / 3600) / 2))]
            st = C32.compute_crowding_multiradius(star, local)
            g.update({k: st[k] for k in ('f_frac_16as', 'n_brighter_16as', 'n_nbr_2as')})
            if st['f_frac_16as'] < 0.8 or st['n_brighter_16as'] != 0 or st['n_nbr_2as'] != 0:
                g['disposition'] = 'CROWDING_FAIL'
                continue
            g['disposition'] = 'ENROLLED'
            selected.append(dict(
                field=field,
                sha256_order_rank=g['sha256_order_rank'],
                sha256_key=g['sha256_key'],
                **star,
                gaia_l=g['l'],
                gaia_b=g['b'],
                gaia_ref_epoch=g['ref_epoch'],
                gaia_pmra=g['pmra'],
                gaia_pmdec=g['pmdec'],
                gaia_ruwe=g['ruwe'],
                gaia_aen_mas=g['astrometric_excess_noise'],
                has_epoch_astrometry=True,
                has_epoch_photometry=True,
                nss_number_of_pairs='',
                nss_multiplicity_flag=False,
                nss_status='UNKNOWN',
                **st,
            ))

    for i in range(0, len(selected), 100):
        batch = selected[i:i + 100]
        nm = A33.query_ids(
            raw,
            f'{field}_nss_{i // 100:03}',
            'gaiadr4.nss_multiplicity',
            ['source_id', 'number_of_pairs AS nss_number_of_pairs'],
            [r['gaia_source_id'] for r in batch],
        )
        for r in batch:
            v = nm.get(r['gaia_source_id'], {}).get('nss_number_of_pairs', '')
            r['nss_number_of_pairs'] = v
            r['nss_multiplicity_flag'] = bool(v != '' and Decimal(v) > 0)
            r['nss_status'] = 'OK'

    print(field, 'parent', len(rows), 'enrolled', len(selected), 'quota', quota, flush=True)
    return selected, ledger


def split_batches(stage_a_dir: pathlib.Path, dest: pathlib.Path, excl: set[str], max_batch: int = MAX_BATCH_SIZE) -> list[dict]:
    """Split locked Stage A cohort into immutable <=100-source batches."""
    B28.verify_sha_lock(stage_a_dir, 'STAGE_A_LOCK.sha256')
    with (stage_a_dir / 'cohort_lock.csv').open() as fh:
        cohort = list(csv.DictReader(fh))
    with (stage_a_dir / 'cohort_windows_lock.csv').open() as fh:
        windows = list(csv.DictReader(fh))
    ids = [m['gaia_source_id'] for m in cohort]
    assert len(ids) == len(set(ids)) and not (set(ids) & excl)
    assert len(ids) <= QUOTA_PER_FIELD * len(FIELDS)
    assert len(windows) == 99 * len(ids)
    assert {w['gaia_source_id'] for w in windows} == set(ids)
    assert not dest.exists(), f'Batch root already exists: {dest}'
    dest.mkdir(parents=True)

    records: list[dict] = []
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    for i in range(0, len(cohort), max_batch):
        chunk = cohort[i:i + max_batch]
        sub = {m['gaia_source_id'] for m in chunk}
        d = dest / f'batch_{i // max_batch:03d}'
        d.mkdir()
        P.csv_write(d / 'cohort_lock.csv', chunk, list(chunk[0]))
        P.csv_write(d / 'cohort_windows_lock.csv', [w for w in windows if w['gaia_source_id'] in sub], list(windows[0]))
        ancestry = {
            'namespace': NS,
            'parent_stage_a_lock_sha256': sha(stage_a_dir / 'STAGE_A_LOCK.sha256'),
            'parent_cohort_sha256': sha(stage_a_dir / 'cohort_lock.csv'),
            'parent_windows_sha256': sha(stage_a_dir / 'cohort_windows_lock.csv'),
            'first_index': i,
            'last_index': i + len(chunk) - 1,
            'ids': [m['gaia_source_id'] for m in chunk],
        }
        (d / 'PARENT_LOCK.json').write_text(json.dumps(ancestry, indent=2) + '\n')
        (d / 'STAGE_A_LOCK.sha256').write_text(
            ''.join(f'{sha(d / n)}  {n}\n' for n in ('cohort_lock.csv', 'cohort_windows_lock.csv', 'PARENT_LOCK.json'))
        )
        records.append({
            'batch': d.name,
            'n': len(chunk),
            'stage_a_lock_sha256': sha(d / 'STAGE_A_LOCK.sha256'),
        })
    (dest / 'CHUNKS.json').write_text(json.dumps(records, indent=2) + '\n')
    return records


def run(out: str | pathlib.Path, offline: bool = False, workers: int = 2, quota: int = QUOTA_PER_FIELD) -> dict:
    assert 1 <= quota <= QUOTA_PER_FIELD, f'Cap violation: quota={quota} > {QUOTA_PER_FIELD}'
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    raw = A28.RawP28(out / 'raw_gaia_meta', offline=offline)
    excl, excl_meta = build_exclusions()
    fields = list(FIELDS)
    P.csv_write(out / 'historical_exclusions_gaia.csv', [{'source_id': s} for s in sorted(excl, key=int)], ['source_id'])

    results: dict[str, tuple[list[dict], list[dict]]] = {}
    states: dict[str, str] = {}

    def task(field: str):
        try:
            return field, enroll_field(raw, field, FIELDS[field], excl, quota), 'OK'
        except Exception as exc:
            return field, ([], []), f'UNKNOWN:{type(exc).__name__}:{exc}'

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for f, res, st in ex.map(task, fields):
            results[f] = res
            states[f] = st
            print(f, st, flush=True)

    if any(st != 'OK' for st in states.values()):
        bad = {f: st for f, st in states.items() if st != 'OK'}
        raise RuntimeError(f'Stage A field query failure(s): {bad}')

    rows = [r for f in fields for r in results[f][0]]
    ledger = [r for f in fields for r in results[f][1]]
    ids = {r['gaia_source_id'] for r in rows}
    assert len(ids) == len(rows) and not (ids & excl)
    assert len(rows) <= QUOTA_PER_FIELD * len(FIELDS)

    P.csv_write(out / 'cohort_lock.csv', rows, list(rows[0]) if rows else ['field', 'gaia_source_id'])
    lcols = list(dict.fromkeys(k for r in ledger for k in r)) if ledger else ['field', 'source_id', 'disposition']
    P.csv_write(out / 'parent_dispositions.csv', ledger, lcols)
    windows = [dict(field=r['field'], gaia_source_id=r['gaia_source_id'], t0_tcb=t0, tE_days=te) for r in rows for t0, te in WINDOWS]
    P.csv_write(out / 'cohort_windows_lock.csv', windows, ['field', 'gaia_source_id', 't0_tcb', 'tE_days'])

    by_field = dict(collections.Counter(r['field'] for r in rows))
    shortfalls = {f: quota - by_field.get(f, 0) for f in fields if by_field.get(f, 0) < quota}
    disp_counts = dict(collections.Counter(r['disposition'] for r in ledger))
    summary = {
        'namespace': NS,
        'quota_per_field': quota,
        'max_total_enrollment': QUOTA_PER_FIELD * len(FIELDS),
        'field_status': states,
        'field_parent_counts': {f: len(results[f][1]) for f in fields},
        'enrolled_total': len(rows),
        'by_field': {f: by_field.get(f, 0) for f in fields},
        'field_shortfalls': shortfalls,
        'disposition_counts': disp_counts,
        'exclusions': excl_meta,
        'source_windows_locked': len(windows),
        'n_ruwe_gt_1p4': sum(C.fl(r['gaia_ruwe']) > 1.4 for r in rows),
        'n_nss_multiplicity': sum(bool(r['nss_multiplicity_flag']) for r in rows),
        'ruwe_missing': sum(not math.isfinite(C.fl(r['gaia_ruwe'])) for r in rows),
    }
    (out / 'stage_a_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    names = ['historical_exclusions_gaia.csv', 'cohort_lock.csv', 'parent_dispositions.csv', 'cohort_windows_lock.csv', 'stage_a_summary.json']
    (out / 'STAGE_A_LOCK.sha256').write_text(''.join(f'{P.hashb((out / n).read_bytes())}  {n}\n' for n in names))
    chunks = split_batches(out, out / 'batches', excl)
    summary['n_batches'] = len(chunks)
    print(json.dumps(summary, indent=2), flush=True)
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True, type=pathlib.Path)
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--workers', type=int, default=2)
    ap.add_argument('--quota', type=int, default=QUOTA_PER_FIELD)
    args = ap.parse_args()
    run(args.out, offline=args.offline, workers=args.workers, quota=args.quota)
