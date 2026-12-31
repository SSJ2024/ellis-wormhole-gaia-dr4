"""Receipt integrity and signal-sealed checkpoint inventory (never parse signals)."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import pathlib

import phase28_stage_a as A28
import phase33_transport as T
import phase33_ztf_bulk as Z


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(root):
    root = pathlib.Path(root)
    entries = []
    for p in sorted(root.glob('raw_*/*.response')):
        q = p.with_suffix('.json')
        if not q.is_file():
            raise ValueError(f'unpaired receipt: {p}')
        r = json.loads(q.read_text())
        if r.get('sha256') != digest(p) or r.get('bytes') != p.stat().st_size:
            raise ValueError(f'corrupt receipt: {p}')
        if p.parent.name == 'raw_gaia' and r.get('derived_from_bulk'):
            parent = root / 'raw_gaia_bulk' / (r['derived_from_bulk'] + '.response')
            if digest(parent) != r['parent_sha256']:
                raise ValueError(f'corrupt bulk Gaia parent: {parent}')
        if p.parent.name == 'raw_ztf' and r.get('derived_from_bulk'):
            for stem, sha in r['parents']:
                parent = root / 'raw_ztf_bulk' / (stem + '.response')
                if digest(parent) != sha:
                    raise ValueError(f'corrupt bulk ZTF parent: {parent}')
        entries.extend((p, q))
    if not entries:
        raise ValueError('no raw receipts')
    return sorted(entries)


def lock_raw(root):
    root = pathlib.Path(root)
    files = inventory(root)
    lock = root / 'RAW_RECEIPTS.sha256'
    content = ''.join(f'{digest(p)}  {p.relative_to(root)}\n' for p in files)
    if lock.exists() and lock.read_text() != content:
        raise ValueError('receipt inventory changed after lock')
    lock.write_text(content)
    return len(files) // 2


def verify_raw(root):
    root = pathlib.Path(root)
    if not (root / 'RAW_RECEIPTS.sha256').is_file():
        raise ValueError('no raw receipt lock; real data remain sealed')
    lock_raw(root)


def checkpoint(root):
    """Record transport only. A valid receipt is not a qualifying cadence or a search."""
    root = pathlib.Path(root)
    inv = inventory(root)
    cohort = list(csv.DictReader((root / 'cohort_lock.csv').open()))
    gaia = A28.RawP28(root / 'raw_gaia', offline=True)
    ztf = A28.RawP28(root / 'raw_ztf', offline=True)
    rows = []
    for m in cohort:
        sid, field = m['gaia_source_id'], m['field']
        states = {}
        for kind, (tag, allow) in T.KINDS.items():
            _, states[tag] = T.read_source(gaia, field, sid, kind, allow)
        _, states['ztf'] = Z.read_source(ztf, m)
        rows.append(dict(source_id=sid, field=field, **states))
    with (root / 'partial_transport_status.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    def tally(k):
        return sum(r[k] == 'OK' for r in rows)
    state = dict(enrolled=len(rows), valid_gaia_al=tally('gaia_al'), valid_gaia_g=tally('gaia_g'), valid_gaia_both=sum(r['gaia_al']==r['gaia_g']=='OK' for r in rows), valid_ztf=tally('ztf'), valid_all_three=sum(r['gaia_al']==r['gaia_g']==r['ztf']=='OK' for r in rows), raw_receipt_pairs=len(inv)//2, stage_b='NOT_LOCKED', stage_c='NOT_RUN', stage_d='NOT_RUN', real_searched=0, real_survivors=None)
    (root / 'partial_transport_summary.json').write_text(json.dumps(state, indent=2)+'\n')
    return state

if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--out', required=True)
    args = parser.parse_args(); print(json.dumps(checkpoint(args.out), indent=2))
