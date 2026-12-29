"""Conditional frozen v4 real search. No outcome-related selection or refitting."""
import argparse, json, traceback
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import phase22_inputs as I
import phase22_runner as R
import phase22_detector as V
import phase19_blind as B

def worker(x):
    work, out, r = x
    sid=str(r["source_id"]); O=Path(out); path=O/"real_shards"/f"{sid}.json"
    if path.exists(): return json.loads(path.read_text())
    try:
        jd=B.load_real_joint(work,r)
        v=V.screen_joint_v4(jd,delta_chi2_min=25.0,cfg=R.config(),evidence_dir=O/"real_evidence"/sid,fit_path=O/"real_fits"/f"{sid}.npz")
    except Exception:
        v=dict(status="error",candidate=False,reject_stage="exception",error=traceback.format_exc())
    row={**r,**v,"data_domain":"REAL_SKY_BWSB_DISCOVERY"}
    tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(row,default=str));tmp.rename(path)
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument("--work",required=True);p.add_argument("--lock",required=True);p.add_argument("--workers",type=int,default=8);a=p.parse_args()
    W,L=Path(a.work),Path(a.lock)
    R.verify(W,L)
    verdict=R.report(L)
    if not verdict["survey_ready"]:
        (L/"real_sky_status.json").write_text(json.dumps({"status":"NOT_RUN","reason":"prospective gate did not pass","primary_n":None,"extended_n":None,"detection_claim":False},indent=2)+"\n")
        print("REAL SKY: NOT RUN (failed prospective gate)",flush=True);return
    d=I.read(I.pfile(19,"discovery_bwsb_g185_cadences"));primary=set(I.read(I.pfile(19,"discovery_bwsb_g18_cadences")).source_id)
    assert len(d)==884 and d.source_id.nunique()==884 and len(primary)==613
    I.prepare(W,set(d.source_id),a.workers)
    # Commit input identity before opening real v4 scores.
    for pth in ("real_shards","real_fits","real_evidence"):(L/pth).mkdir(exist_ok=True)
    d.to_csv(L/"real_cadences.csv",index=False)
    if not (L/"REAL_LOCK.sha256").exists():
        entries=[f"{I.sha(L/'real_cadences.csv')}  real_cadences.csv"]
        for sid in sorted(d.source_id):
            base=W/"01_data/phase19"
            for q in [base/"derived_ogle"/f"{sid}.csv",*sorted((base/"derived_gaia"/sid).glob("*.csv")),*sorted((base/"derived_kmtnet"/sid).glob("*.csv"))]:
                entries.append(f"{I.sha(q)}  work:{q.relative_to(W)}")
        (L/"REAL_LOCK.sha256").write_text("\n".join(entries)+"\n")
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        rows=list(ex.map(worker,[(str(W),str(L),r) for r in d.to_dict("records")]))
    s=pd.DataFrame(rows);s.to_csv(L/"real_scores.csv",index=False)
    z=s[s.source_id.isin(primary)]
    result=dict(status="COMPLETE" if s.status.eq("evaluated").all() else "ERRORS",
        primary_n=len(z),primary_flags=int(z.candidate.sum()),extended_n=len(s),extended_flags=int(s.candidate.sum()),
        errors=int(s.status.ne("evaluated").sum()),independent_followup_required=bool(s.candidate.any()),detection_claim=False)
    (L/"real_sky_status.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result,flush=True)

if __name__=="__main__":main()
