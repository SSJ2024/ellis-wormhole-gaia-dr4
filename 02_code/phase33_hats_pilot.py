"""Two fixed transport-only witnesses from the latest sealed Phase 33 checkpoint."""
from __future__ import annotations
import argparse,csv,hashlib,json,pathlib,time
import phase33_hats as H
from phase33_checkpoint import verify_manifest


def run(root,out):
    root=pathlib.Path(root);out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=True)
    verify_manifest(root,'CHECKPOINT_SHA256.txt');verify_manifest(root,'STAGE_A_LOCK.sha256')
    with (root/'cohort_lock.csv').open() as f:cohort=list(csv.DictReader(f))
    with (root/'partial_transport_status.csv').open() as f:status={r['source_id']:r['ztf'] for r in csv.DictReader(f)}
    targets=[next(m for m in cohort if status[m['gaia_source_id']]==kind) for kind in ('NO_VALID_ZTF_RECEIPT','OK')]
    results=[]
    for m in targets:
        sid=m['gaia_source_id'];ra=float(m['gaia_ra']);dec=float(m['gaia_dec']);t=time.monotonic()
        row=dict(source_id=sid,prior_receipt=status[sid],object_count=None,curve_count=None,epoch_count=None,status='FAILED')
        try:
            objects=H.objects_in_cone(ra,dec);ids=[o['oid'] for o in objects]
            row['object_count']=len(ids);row['object_bands']=[o['filtercode'] for o in objects]
            (out/f'{sid}_objects.json').write_bytes(H.object_payload(objects,ra,dec))
            if not ids:raise ValueError('no catalog objects; cannot demonstrate curve transport')
            records=H.fetch_in_cone(ra,dec,ids);row['curve_count']=len(records)
            (out/f'{sid}_lightcurves.json').write_bytes(H.raw_payload(records,ids))
            if set(ids)!=set(records):raise ValueError('incomplete HATS object/lightcurve reconciliation')
            data,n=H.materialize_source(records,{o['oid']:o for o in objects})
            (out/f'{sid}_source.csv').write_bytes(data);row.update(epoch_count=n,status='OK')
        except Exception as e:row['error']=repr(e)
        row['elapsed_seconds']=round(time.monotonic()-t,2);results.append(row)
        print(json.dumps(row),flush=True)
    summary=dict(pilot='TRANSPORT_ONLY',results=results,passed=all(r['status']=='OK' for r in results),real_searched=0,stage_c_scored=0)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    files=sorted(p for p in out.iterdir() if p.is_file() and p.name!='SHA256SUMS.txt')
    (out/'SHA256SUMS.txt').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n' for p in files))
    return summary['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--out',required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.root,a.out) else 1)
