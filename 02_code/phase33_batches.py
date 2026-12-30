"""Freeze <=100-source chunks of a locked wave; aggregate only complete disjoint evaluated sources."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import pathlib

import phase25_metadata as P
import phase28_stage_b as B28
import phase33_stage_a as A
import phase32_common as C32


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read_csv(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def split(wave, dest):
    wave=pathlib.Path(wave);dest=pathlib.Path(dest)
    B28.verify_sha_lock(wave,'STAGE_A_LOCK.sha256')
    cohort=read_csv(wave/'cohort_lock.csv');windows=read_csv(wave/'cohort_windows_lock.csv')
    ids=[m['gaia_source_id'] for m in cohort]
    assert len(ids)==len(set(ids)) and not set(ids)&A.exclusions()
    assert len(windows)==99*len(ids) and {w['gaia_source_id'] for w in windows}==set(ids)
    assert not dest.exists(), 'chunk root already exists; resume existing locks'
    dest.mkdir(parents=True)
    records=[]
    for i in range(0,len(cohort),100):
        chunk=cohort[i:i+100];sub={m['gaia_source_id'] for m in chunk};d=dest/f'batch_{i//100:03d}';d.mkdir()
        P.csv_write(d/'cohort_lock.csv',chunk,list(chunk[0]))
        P.csv_write(d/'cohort_windows_lock.csv',[w for w in windows if w['gaia_source_id'] in sub],list(windows[0]))
        ancestry=dict(parent_stage_a_lock_sha256=sha(wave/'STAGE_A_LOCK.sha256'),parent_cohort_sha256=sha(wave/'cohort_lock.csv'),parent_windows_sha256=sha(wave/'cohort_windows_lock.csv'),first_index=i,last_index=i+len(chunk)-1,ids=[m['gaia_source_id'] for m in chunk])
        (d/'PARENT_LOCK.json').write_text(json.dumps(ancestry,indent=2)+'\n')
        (d/'STAGE_A_LOCK.sha256').write_text(''.join(f'{sha(d/n)}  {n}\n' for n in ('cohort_lock.csv','cohort_windows_lock.csv','PARENT_LOCK.json')))
        records.append(dict(batch=d.name,n=len(chunk),stage_a_lock_sha256=sha(d/'STAGE_A_LOCK.sha256')))
    (dest/'CHUNKS.json').write_text(json.dumps(records,indent=2)+'\n')
    return records


def aggregate(roots):
    seen=set();complete=set();survivors=set();enrollment=0;details=[];pending=0
    for raw in roots:
        d=pathlib.Path(raw);B28.verify_sha_lock(d,'STAGE_A_LOCK.sha256')
        ids={m['gaia_source_id'] for m in read_csv(d/'cohort_lock.csv')}
        assert not ids&seen and not ids&A.exclusions(),'duplicate/historical enrolled IDs'
        seen|=ids;enrollment+=len(ids);p=d/'real_search'/'summary.json'
        if not p.is_file():pending+=len(ids);details.append(dict(batch=str(d),enrolled=len(ids),status='NOT_COMPLETE'));continue
        s=json.loads(p.read_text());cs=set(s['complete_source_ids']);ss=set(s['candidate_source_ids'])
        assert cs<=ids and ss<=ids and len(cs)==s['complete_searched_stars']
        # Cross-check the per-job score ledger, not the headline alone.
        rows=read_csv(d/'real_search'/'scores.csv')
        assert len(rows)==s['full']['jobs']+s['windows']['jobs'],'scores.csv row count mismatch'
        flag_ids={r['gaia_source_id'] for r in rows if r['candidate'].lower() in ('true','1')}
        assert flag_ids==ss
        good={}
        for r in rows:good[r['gaia_source_id']]=good.get(r['gaia_source_id'],True) and r['status']=='evaluated'
        assert {i for i,v in good.items() if v}==cs
        complete|=cs;survivors|=ss;details.append(dict(batch=str(d),enrolled=len(ids),complete=len(cs),flags=len(ss),status='REAL_EVALUATED'))
    n=212+len(complete)
    return dict(data_domain='REAL_SKY',enrolled_new=enrollment,unprocessed_enrolled=pending,complete_new=len(complete),survivor_ids=sorted(survivors),survivors_new=len(survivors),unique_combined_complete=n,upper_95_iid=C32.exact_one_sided_95_ub(n) if not survivors else None,first_milestone=n>=1000,survey_ready=n>=2995 and not survivors,detection_claim=False,by_batch=details)


if __name__=='__main__':
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='cmd',required=True)
    a=sub.add_parser('split');a.add_argument('--wave',required=True);a.add_argument('--dest',required=True)
    a=sub.add_parser('aggregate');a.add_argument('roots',nargs='+');a.add_argument('--output',required=True)
    args=p.parse_args()
    if args.cmd=='split':print(json.dumps(split(args.wave,args.dest),indent=2))
    else:
        result=aggregate(args.roots);pathlib.Path(args.output).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
