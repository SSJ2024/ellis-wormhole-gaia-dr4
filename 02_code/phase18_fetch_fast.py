"""Fast, O(1)-append, resumable per-source Gaia DR4 DataLink fetcher + Phase 18 ingester.

Benchmarked against ESA Gaia DR4 DataLink on 2026-12-28:
  - `size=5` batch CSV took ~90 s (~18 s/source).
  - `size=1` parallel CSV (`16` workers) took ~26 s/request (2.3 s/source, 16/16 ok).
Appends SHA-256 receipts to `gaia_dl_receipts.jsonl` (avoiding O(N^2) JSON rewrites),
writes each CSV atomically, backs off cleanly on HTTP 429/5xx, and optionally runs
Gaia (`dev_prepare.process`) + OGLE (`phase18_ephem.read_ogle_phot`) ingestion.
"""
import argparse
import concurrent.futures as cf
import csv
import hashlib
import io
import json
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

import dev_prepare as P
import phase18_ephem as E

DATALINK = 'https://gea.esac.esa.int/data-server/data?'
_LOCK = threading.Lock()


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def fetch_one(sid, prod, raw_dir, work_root, timeout=90, retries=2):
    dst = raw_dir / sid / f'{prod}.csv'
    url = DATALINK + urllib.parse.urlencode(dict(
        ID=sid, RELEASE='Gaia DR4', FORMAT='CSV',
        DATA_STRUCTURE='DATAMODEL_GAIA', RETRIEVAL_TYPE=prod.upper(),
    ))
    last_err = ''
    for attempt in range(retries + 1):
        t0 = time.time()
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'ellis-wormhole-phase18/1.1'})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read()
            text = raw.decode('utf-8-sig')
            reader = csv.reader(io.StringIO(text))
            head = next(reader)
            ix = head.index('source_id')
            n_rows = 0
            for row in reader:
                if len(row) != len(head) or row[ix] != sid:
                    raise ValueError(f'unexpected row in {sid}/{prod}')
                n_rows += 1
            if n_rows == 0:
                raise ValueError(f'empty CSV for {sid}/{prod}')
            dst.parent.mkdir(parents=True, exist_ok=True)
            tmp = dst.with_suffix('.tmp')
            tmp.write_bytes(raw)
            tmp.replace(dst)
            return dict(
                source_id=sid, product=prod, status='ok',
                file=str(dst.relative_to(work_root)),
                sha256=sha_bytes(raw), rows=n_rows, bytes=len(raw),
                elapsed_s=round(time.time() - t0, 2), attempt=attempt + 1, url=url,
            )
        except urllib.error.HTTPError as e:
            last_err = f'HTTPError {e.code}'
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(4.0 * (attempt + 1))
                continue
            break
        except Exception as exc:
            last_err = repr(exc)
            time.sleep(2.5 * (attempt + 1))
    return dict(source_id=sid, product=prod, status='failed', error=last_err, url=url)


def ingest_all(work_dir):
    W = Path(work_dir).resolve()
    D = W / '01_data/phase18'
    A = W / '03_validation/phase18/acquisition'
    raw_gaia = D / 'raw_gaia'
    raw_ogle = D / 'raw_ogle'
    der_gaia = D / 'derived'
    der_ogle = D / 'derived_ogle'
    der_gaia.mkdir(parents=True, exist_ok=True)
    der_ogle.mkdir(parents=True, exist_ok=True)

    sel = pd.read_csv(D / 'cohort_selected.csv', dtype={'source_id': str, 'event': str, 'subfield': str})
    errcorr = E.load_errcorr_table(D / 'metadata/errcorr-OIV-BLG-I.dat')
    P.D = D
    P.R = raw_gaia
    P.O = der_gaia
    ing_rows = []
    for k, rec in enumerate(sel.to_dict('records'), 1):
        sid = rec['source_id']
        ev = rec['event']
        has_g = (raw_gaia / sid / 'epoch_photometry.csv').is_file() and (raw_gaia / sid / 'epoch_astrometry.csv').is_file()
        ogle_p = raw_ogle / f'{ev}.dat'
        has_o = ogle_p.is_file() and ogle_p.stat().st_size > 0
        row = dict(source_id=sid, event=ev, cohort=rec['cohort'], catalogue=rec['catalogue'], has_gaia_pair=has_g, has_ogle=has_o, status='missing_product')
        if not (has_g and has_o):
            ing_rows.append(row)
            continue
        try:
            g_stat = P.process(sid)
            if g_stat['status'] != 'ok':
                row.update(status='gaia_' + g_stat['status'], gaia_n=int(g_stat.get('matched_transits', 0)))
                ing_rows.append(row)
                continue
            ec = errcorr.get(rec['subfield']) if rec['catalogue'] == 'OGLE_EWS' else None
            hjd_off = 2450000.0 if rec['catalogue'] == 'OCVS_GD_LPV' else 0.0
            odf, ometa = E.read_ogle_phot(
                ogle_p, float(rec['ra']), float(rec['dec']),
                errcorr_coeff=ec, hjd_offset=hjd_off,
                t0_hjd=rec['t0_hjd'] if np.isfinite(rec.get('t0_hjd', np.nan)) else None,
                tau=rec['tau'] if np.isfinite(rec.get('tau', np.nan)) else None,
            )
            odf.to_csv(der_ogle / f'{sid}.csv', index=False)
            g_ast = pd.read_csv(der_gaia / sid / 'astrometry_transit.csv', dtype={'transit_id': str})
            g_t = g_ast.t.to_numpy()
            visits = np.unique(np.r_[0, np.cumsum(np.diff(np.sort(g_t)) > 1.0)])
            t0_g = float(E.hjd_utc_to_gaia_tcb(np.array([rec['t0_hjd']]))[0]) if np.isfinite(rec.get('t0_hjd', np.nan)) else np.nan
            tau_g = float(rec['tau']) if np.isfinite(rec.get('tau', np.nan)) else np.nan
            n_g_in_event = int(np.sum(np.abs(g_t - t0_g) < 2.0 * max(tau_g, 30.0))) if np.isfinite(t0_g) and np.isfinite(tau_g) else int(len(g_t))
            ok = (ometa['n_clean'] >= 50) and (ometa['n_baseline'] >= 20) and (len(visits) >= 4) and (n_g_in_event >= 1)
            row.update(
                status='ok' if ok else 'failed_min_coverage',
                gaia_n=int(len(g_ast)),
                gaia_visits=int(len(visits)),
                gaia_in_event=n_g_in_event,
                ogle_n_raw=int(ometa['n_raw']),
                ogle_n_clean=int(ometa['n_clean']),
                ogle_n_baseline=int(ometa['n_baseline']),
                ogle_i_ref=float(ometa['i_ref']) if np.isfinite(ometa['i_ref']) else np.nan,
                ogle_mad_norm_raw=float(ometa['mad_norm_raw']) if np.isfinite(ometa['mad_norm_raw']) else np.nan,
                ogle_mad_scale=float(ometa['mad_scale']),
                ogle_errcorr_applied=bool(ec is not None),
            )
        except Exception as exc:
            row.update(status='error', error=repr(exc))
        ing_rows.append(row)
        if k % 250 == 0:
            print(f'  INGEST {k}/{len(sel)}', flush=True)
    ing = pd.DataFrame(ing_rows)
    ing.to_csv(A / 'ingest_audit.csv', index=False)
    print('INGEST SUMMARY:', ing.groupby(['cohort', 'status']).size().to_dict(), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p18_work')
    ap.add_argument('--workers', type=int, default=24)
    ap.add_argument('--budget', type=int, default=540)
    ap.add_argument('--ingest-only', action='store_true')
    ap.add_argument('--ingest-after', action='store_true')
    args = ap.parse_args()

    W = Path(args.work_dir).resolve()
    D = W / '01_data/phase18'
    A = W / '03_validation/phase18/acquisition'
    raw_gaia = D / 'raw_gaia'
    receipts_p = A / 'gaia_dl_receipts.jsonl'
    A.mkdir(parents=True, exist_ok=True)

    if args.ingest_only:
        ingest_all(W)
        return

    # Deterministic order: VAL_SKY first, then DISCOVERY_GD_BLG, then DISCOVERY_EWS (hash-ordered)
    sel = pd.read_csv(D / 'cohort_selected.csv', dtype={'source_id': str, 'event': str})
    prio = {'VAL_SKY_GD': 0, 'VAL_SKY_OCVS_ECL': 1, 'VAL_SKY_OCVS_LPV': 2, 'DISCOVERY_GD_BLG': 3, 'DISCOVERY_EWS': 4}
    sel['_p'] = sel.cohort.map(prio)
    sel['_h'] = sel.source_id.map(lambda s: hashlib.sha256(s.encode()).hexdigest())
    sel = sel.sort_values(['_p', '_h']).reset_index(drop=True)

    jobs = []
    for sid in sel.source_id:
        for prod in ('epoch_photometry', 'epoch_astrometry'):
            p = raw_gaia / sid / f'{prod}.csv'
            if not (p.is_file() and p.stat().st_size > 0):
                jobs.append((sid, prod))

    print(f'FAST DL: {len(jobs)} remaining files (of {len(sel)*2} total), workers={args.workers}, budget={args.budget}s', flush=True)
    end = time.time() + args.budget
    done_ok = 0
    done_fail = 0
    t_start = time.time()
    idx = 0
    with receipts_p.open('a') as rf, cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        in_flight = set()
        while (idx < len(jobs) or in_flight) and time.time() < end:
            while idx < len(jobs) and len(in_flight) < args.workers and time.time() < end - 30:
                sid, prod = jobs[idx]
                idx += 1
                in_flight.add(ex.submit(fetch_one, sid, prod, raw_gaia, W))
            if not in_flight:
                break
            finished, in_flight = cf.wait(in_flight, timeout=5.0, return_when=cf.FIRST_COMPLETED)
            for fut in finished:
                rec = fut.result()
                rf.write(json.dumps(rec) + '\n')
                if rec['status'] == 'ok':
                    done_ok += 1
                else:
                    done_fail += 1
                if (done_ok + done_fail) % 40 == 0:
                    rf.flush()
                    el = max(time.time() - t_start, 1e-3)
                    print(f'  DL ok={done_ok} fail={done_fail} rem={len(jobs)-done_ok-done_fail} rate={done_ok/el:.2f}/s elapsed={el:.0f}s', flush=True)
        # Drain in-flight futures cleanly before exiting
        for fut in cf.as_completed(in_flight):
            rec = fut.result()
            rf.write(json.dumps(rec) + '\n')
            if rec['status'] == 'ok':
                done_ok += 1
            else:
                done_fail += 1
        rf.flush()

    rem_after = sum(1 for sid in sel.source_id for prod in ('epoch_photometry', 'epoch_astrometry') if not ((raw_gaia / sid / f'{prod}.csv').is_file() and (raw_gaia / sid / f'{prod}.csv').stat().st_size > 0))
    print(f'FAST DL WAVE DONE: ok={done_ok} fail={done_fail} remaining={rem_after} elapsed={time.time()-t_start:.1f}s', flush=True)
    if args.ingest_after or rem_after == 0:
        ingest_all(W)


if __name__ == '__main__':
    main()
