"""Gentle retry for aborted F13/F15 UWS cells and rate-limited DataLink batches."""
import concurrent.futures as cf
import json
import shutil
import sys
import time
from pathlib import Path
import pandas as pd

ROOT = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
REPO = Path('/home/antigravity/SSJ2024/ellis-wormhole-gaia-dr4')
sys.path.insert(0, str(ROOT / '02_code'))
sys.path.append(str(REPO / '02_code'))
import phase7_catalogue as Q
import phase6_pilot as B
import phase12_catalogue as C12

V = ROOT / '03_validation/phase12_holdout'
D = ROOT / '01_data/phase12'
C = D / 'catalogue'
Q.V = V; Q.D = D; Q.C = C; Q.query = C12.build_query
B.D = D; B.R = D / 'raw'; B.B = D / 'batches'; B.C = C; B.V = V

# 1. Preserve aborted attempt-1 job JSONs and retry those 4 cells gently (2 workers)
arch = V / 'jobs_aborted_attempt1'
arch.mkdir(exist_ok=True)
for jp in sorted((V / 'jobs').glob('*.json')):
    j = json.loads(jp.read_text())
    if j.get('status') == 'terminal_error':
        shutil.move(str(jp), str(arch / jp.name))
        print('RETRYING_CELL', jp.name, flush=True)

def fetch_cell(cell):
    out = []
    for lim in [50_000_000, 500_000_000, None]:
        r = Q.one(cell, lim)
        out.append(dict(r))
        if r['status'] != 'short_prefix':
            break
    return out

logs = json.loads((V / 'catalogue_manifest.json').read_text()) if (V / 'catalogue_manifest.json').exists() else []
with cf.ThreadPoolExecutor(max_workers=2) as pool:
    for fut in cf.as_completed([pool.submit(fetch_cell, z) for z in C12.CELLS]):
        res = fut.result()
        logs += res
        Q.save(V / 'catalogue_manifest.json', logs)
        print('CAT', res[-1]['field'], res[-1]['group'], res[-1]['status'], res[-1].get('n'), flush=True)

prior = {'4511290951726598656'}
for p in (ROOT / '01_data').glob('*/sample.csv'):
    if p.parent != D:
        prior.update(pd.read_csv(p, dtype={'source_id': str}).source_id)

frames = []
for f, k, *_ in C12.CELLS:
    p = C / f'{f}_{k}.csv'
    if p.exists():
        t = pd.read_csv(p, dtype={'source_id': str})
        t['field'] = f; t['group'] = k; t['previously_seen'] = t.source_id.isin(prior)
        frames.append(t)
t = pd.concat(frames, ignore_index=True)
assert t.source_id.is_unique
t.to_csv(D / 'sample.csv', index=False)
ids = t.loc[t.previously_seen.eq(False), 'source_id'].tolist()
print(f'SELECTED_AFTER_RETRY {len(ids)}/216 overlap={int(t.previously_seen.sum())}', flush=True)

# 2. Gentle DataLink acquisition (2 workers, 3 passes: batch 4 -> 2 -> 1)
bpath = V / 'real/batch_manifest.json'
blogs = json.loads(bpath.read_text()) if bpath.exists() else []
# Keep only ok batches in manifest for resume tracking, archive failed attempts cleanly
ok_logs = [r for r in blogs if r.get('status') == 'ok']
fail_logs = [r for r in blogs if r.get('status') != 'ok']
Q.save(V / 'real/batch_manifest_attempt1_failed.json', fail_logs)
all_logs = list(ok_logs)

products = ['epoch_photometry', 'epoch_astrometry']
for bsize in [5, 3]:
    received = {(x['source_id'], r['product']) for r in all_logs if r.get('status') == 'ok' for x in r.get('received', [])}
    jobs = []
    for prod in products:
        rem = [i for i in ids if (i, prod) not in received]
        jobs += [(rem[i:i + bsize], prod) for i in range(0, len(rem), bsize)]
    if not jobs:
        break
    print(f'DL_PASS bsize={bsize} jobs={len(jobs)}', flush=True)
    with cf.ThreadPoolExecutor(max_workers=2) as pool:
        for fut in cf.as_completed([pool.submit(B.batch, j) for j in jobs]):
            res = fut.result()
            all_logs.append(res)
            Q.save(bpath, all_logs)
            time.sleep(0.3)

received = {(x['source_id'], r['product']) for r in all_logs if r.get('status') == 'ok' for x in r.get('received', [])}
acq = pd.DataFrame([
    dict(
        source_id=r.source_id, field=r.field, group=r.group,
        previously_seen=bool(r.previously_seen),
        has_phot=(r.source_id, 'epoch_photometry') in received,
        has_ast=(r.source_id, 'epoch_astrometry') in received,
    )
    for r in t.itertuples()
])
acq.to_csv(V / 'real/acquisition_audit.csv', index=False)
pairs = int((acq.has_phot & acq.has_ast).sum())
print(f'ACQ_FINAL selected={len(acq)} phot={int(acq.has_phot.sum())} ast={int(acq.has_ast.sum())} pairs={pairs}', flush=True)
