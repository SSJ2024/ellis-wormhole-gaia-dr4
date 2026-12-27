"""Finish missing DataLink epoch products for the 188 selected F13-F18 Gaia DR4 sources."""
import concurrent.futures as cf
import json
import sys
import time
from pathlib import Path
import pandas as pd

ROOT = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
sys.path.insert(0, str(ROOT / '02_code'))
import phase7_catalogue as Q
import phase6_pilot as B

V = ROOT / '03_validation/phase12_holdout'
D = ROOT / '01_data/phase12'
C = D / 'catalogue'
Q.V = V; Q.D = D; Q.C = C
B.D = D; B.R = D / 'raw'; B.B = D / 'batches'; B.C = C; B.V = V

t = pd.read_csv(D / 'sample.csv', dtype={'source_id': str})
ids = t.loc[t.previously_seen.eq(False), 'source_id'].tolist()
bpath = V / 'real/batch_manifest.json'
all_logs = json.loads(bpath.read_text()) if bpath.exists() else []
# Keep only ok batches for tracking
all_logs = [r for r in all_logs if r.get('status') == 'ok']
products = ['epoch_photometry', 'epoch_astrometry']
deadline = time.time() + float(sys.argv[1] if len(sys.argv) > 1 else 450)
bsize = int(sys.argv[2] if len(sys.argv) > 2 else 5)
workers = int(sys.argv[3] if len(sys.argv) > 3 else 3)

received = {(x['source_id'], r['product']) for r in all_logs for x in r.get('received', [])}
jobs = []
for prod in products:
    rem = [i for i in ids if (i, prod) not in received]
    jobs += [(rem[i:i + bsize], prod) for i in range(0, len(rem), bsize)]
print(f'DL_FINISH selected={len(ids)} already_have_phot={sum((i,"epoch_photometry") in received for i in ids)} already_have_ast={sum((i,"epoch_astrometry") in received for i in ids)} todo_batches={len(jobs)} bsize={bsize} workers={workers}', flush=True)

ok_n = 0; fail_n = 0
with cf.ThreadPoolExecutor(max_workers=workers) as pool:
    it = iter(jobs)
    inflight = {}
    for _ in range(min(workers, len(jobs))):
        j = next(it, None)
        if j is not None:
            inflight[pool.submit(B.batch, j)] = j
    while inflight:
        done, _ = cf.wait(inflight, return_when=cf.FIRST_COMPLETED)
        for fut in done:
            inflight.pop(fut)
            res = fut.result()
            all_logs.append(res)
            Q.save(bpath, all_logs)
            if res.get('status') == 'ok':
                ok_n += 1
            else:
                fail_n += 1
            if time.time() < deadline:
                j = next(it, None)
                if j is not None:
                    inflight[pool.submit(B.batch, j)] = j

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
print(f'DL_DONE ok_batches={ok_n} fail_batches={fail_n} phot={int(acq.has_phot.sum())} ast={int(acq.has_ast.sum())} pairs={pairs}', flush=True)
