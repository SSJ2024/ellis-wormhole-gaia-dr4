"""Hash-locked Phase 22 validation only. No real discovery path in this runner."""
import argparse, hashlib, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
import phase19_blind as B
import phase22_inputs as I
import phase22_draws as D
import phase22_detector as V

ROOT=I.ROOT
PROTO=ROOT/"03_validation/phase22"
CONFIG=PROTO/"phase22_config.json"
INPUTS=["02_code/"+p.name for p in sorted((ROOT/"02_code").glob("*.py")) if p.name.startswith(("phase22_","phase21_","phase20_","phase19_","phase18_","phase16_","phase14_","phase12_","phase8_","dev_fit","lens","prepare","physical_injections"))]
LOCK_CODE=INPUTS+["02_code/requirements.txt","03_validation/phase22/PREREGISTRATION.md","03_validation/phase22/phase22_config.json"]
def config():
    cfg=json.loads(CONFIG.read_text())
    if cfg!=V.DEFAULT_CONFIG_V4:
        raise ValueError("config differs from frozen implemented defaults")
    return cfg

def setup(work,lock,workers):
    W,L=Path(work),Path(lock);L.mkdir(parents=True,exist_ok=True)
    if (L/"LOCK.sha256").exists(): raise ValueError("lock already exists")
    config()
    fresh=I.select_fresh()
    orig=I.read(I.pfile(19,"draws"));orig=orig[orig.suite.eq("sensitivity_benchmark")]
    ocvs=I.read(I.pfile(19,"blind_ocvs_cadences"))
    sids=set(fresh.source_id)|set(orig.source_id)|set(ocvs.source_id)
    I.prepare(W,sids,workers)
    I.unpack_injections(19,W/"p19")
    draws, fresh,_,_=D.build_draws(W)
    fresh.to_csv(L/"fresh_cadences.csv",index=False)
    draws.to_csv(L/"draws.csv",index=False)
    assert len(draws)==1339 and len(draws[draws.suite.str.startswith("explicit_null_")])==891
    # Hash input cadence files, raw P19 original arrays and fixed draw table.
    lines=[f"{I.sha(ROOT/p)}  repo:{p}\n" for p in LOCK_CODE]
    for p in ("draws.csv","fresh_cadences.csv"):
        lines.append(f"{I.sha(L/p)}  lock:{p}\n")
    for sid in sorted(sids):
        base=W/"01_data/phase19"
        paths=[base/"derived_ogle"/f"{sid}.csv",*sorted((base/"derived_gaia"/sid).glob("*.csv")),*sorted((base/"derived_kmtnet"/sid).glob("*.csv"))]
        for p in paths: lines.append(f"{I.sha(p)}  work:{p.relative_to(W)}\n")
    for r in orig.itertuples():
        p=original_path(W,r.source_id,r.trial)
        lines.append(f"{I.sha(p)}  work:{p.relative_to(W)}\n")
    (L/"LOCK.sha256").write_text("".join(lines))
    print("LOCKED",len(draws),draws.suite.value_counts().to_dict(),flush=True)

def original_path(work,sid,trial):
    p=Path(work)/"p19"/"03_validation/phase19/blind/injections"/f"{sid}_{trial}.npz"
    if not p.exists(): raise ValueError(f"original missing {p}")
    return p

def verify(work,lock):
    for line in (Path(lock)/"LOCK.sha256").read_text().splitlines():
        sha,ref=line.split(maxsplit=1);kind,p=ref.split(":",1)
        if I.sha({"repo":ROOT,"lock":Path(lock),"work":Path(work)}[kind]/p)!=sha:
            raise ValueError("lock mismatch: "+ref)

def synth(jd,bg,r):
    truth=r["truth"]
    if truth=="pure_null_bg":
        return dict(ratios={s.name:np.ones_like(s.f) for s in jd.streams},fluxes={s.name:bg["f_bg"][s.name].copy() for s in jd.streams},wa=bg["wa_bg"].copy(),al_shift=np.zeros_like(jd.wa))
    if truth=="pure_null_white":
        u=D.rng(jd.source_id,f"wn_{r['trial']}")
        pos=np.linalg.lstsq(jd.Xw,bg["wa_bg"]/jd.swa,rcond=None)[0]
        return dict(ratios={s.name:np.ones_like(s.f) for s in jd.streams},fluxes={s.name:bg["base"][s.name]+u.normal(0,s.sf) for s in jd.streams},wa=jd.X@pos+u.normal(0,jd.swa),al_shift=np.zeros_like(jd.wa))
    if truth=="point_scan3_drift":
        r=dict(r,truth="point_scan3")
        syn=B._synthesize_trial(jd,bg,r)
        for s in jd.streams:
            tn=(s.t-s.t.mean())/max(.5*np.ptp(s.t),1)
            rat=np.maximum(syn["ratios"][s.name]+(r["chrom_ratio"] if not s.is_ground else 1)*(r["drift_c1"]*tn+r["drift_c2"]*tn**2),.05)
            syn["ratios"][s.name]=rat
            syn["fluxes"][s.name]=bg["f_bg"][s.name]+bg["base"][s.name]*(rat-1)
        return syn
    return B._synthesize_trial(jd,bg,r)

def packed(jd,syn,bg):
    pack=dict(wa=syn["wa"],al_shift=syn["al_shift"],stream_names=np.array([s.name for s in jd.streams]))
    if bg is not None: pack["wa_bg"]=bg["wa_bg"]
    for s in jd.streams:
        sk=B._safe_key(s.name)
        pack[f"ratio_{sk}"]=syn["ratios"][s.name];pack[f"f_{sk}"]=syn["fluxes"][s.name]
        if bg is not None:
            pack[f"f_bg_{sk}"]=bg["f_bg"][s.name];pack[f"base_{sk}"]=np.array(bg["base"][s.name])
    return pack

def worker(args):
    work,lock,rows=args
    W,L=Path(work),Path(lock)
    sid=str(rows[0]["source_id"]);jd=B.load_real_joint(W,rows[0])
    need_bg=any(r["suite"]!="orig_p19_benchmark_64" and r["truth"]!="observed" for r in rows)
    bg=B._background_for_injection(jd) if need_bg else None
    results=[]
    for r in rows:
        key=f"{sid}_{r['trial']}";final=L/"shards"/f"{key}.json"
        if final.exists():
            results.append(json.loads(final.read_text()));continue
        t=time.monotonic()
        try:
            if r["suite"]=="orig_p19_benchmark_64":
                with np.load(original_path(W,sid,r["trial"]),allow_pickle=False) as z: pack={k:z[k].copy() for k in z.files}
                syn=dict(wa=pack["wa"],fluxes={s.name:pack[f"f_{B._safe_key(s.name)}"] for s in jd.streams})
            else:
                syn=synth(jd,bg,r) if r["truth"]!="observed" else B._synthesize_trial(jd,None,r)
                pack=packed(jd,syn,bg if r["truth"]!="observed" else None)
            np.savez_compressed(L/"injections"/f"{key}.npz",**pack)
            j=B._apply_synthetic_to_jd(jd,syn)
            result=V.screen_joint_v4(j,delta_chi2_min=25.0,cfg=config(),evidence_dir=L/"evidence"/key,fit_path=L/"fits"/f"{key}.npz")
        except Exception:
            result=dict(status="error",candidate=False,reject_stage="runner_exception",error=traceback.format_exc())
        rec={**r,**result,"data_domain":"REAL_SKY_VARIABLE_CONTROL" if r["truth"]=="observed" else "SIMULATED_INJECTION_ON_REAL_CADENCE","runner_seconds":time.monotonic()-t}
        content=json.dumps(rec,default=lambda x:x.item() if isinstance(x,np.generic) else str(x),allow_nan=True)
        tmp=final.with_suffix(".tmp");tmp.write_text(content);tmp.rename(final)
        results.append(rec)
    return results

def run(work,lock,workers):
    verify(work,lock);config()
    L=Path(lock);d=I.read(L/"draws.csv")
    for name in ("shards","injections","fits","evidence"): (L/name).mkdir(exist_ok=True)
    jobs=[(work,lock,g.to_dict("records")) for _,g in d.groupby("source_id")]
    # Interleave source families deterministically, no outcome-dependent scheduling.
    jobs.sort(key=lambda x:hashlib.sha256(x[2][0]["source_id"].encode()).hexdigest())
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures=[ex.submit(worker,j) for j in jobs]
        for i,f in enumerate(as_completed(futures),1):
            f.result()
            if i%10==0 or i==len(jobs):print(f"Sources complete {i}/{len(jobs)}; trials {len(list((L/'shards').glob('*.json')))}/{len(d)}",flush=True)
    report(lock)

def report(lock):
    L=Path(lock);d=I.read(L/"draws.csv");paths=sorted((L/"shards").glob("*.json"))
    s=pd.DataFrame([json.loads(p.read_text()) for p in paths]);s.to_csv(L/"scores.csv",index=False)
    if len(s)!=len(d): raise ValueError(f"incomplete validation {len(s)}/{len(d)}")
    assert not s.duplicated(["source_id","trial"]).any()
    assert set(zip(s.source_id,s.trial))==set(zip(d.source_id,d.trial))
    subsets={k:g for k,g in s.groupby("suite")}
    subsets["fresh_benchmark_theta4"]=s[s.suite.eq("fresh_benchmark") & s.true_thetaE.eq(4)]
    subsets["fresh_benchmark_theta10"]=s[s.suite.eq("fresh_benchmark") & s.true_thetaE.eq(10)]
    subsets["original_theta4"]=s[s.suite.eq("orig_p19_benchmark_64") & s.true_thetaE.eq(4)]
    subsets["original_theta10"]=s[s.suite.eq("orig_p19_benchmark_64") & s.true_thetaE.eq(10)]
    subsets["explicit_null_all"]=s[s.suite.str.startswith("explicit_null_")]
    from scipy.stats import beta
    summary=[]
    for k,g in subsets.items():
        n=len(g);h=int(g.candidate.sum());errors=int(g.status.ne("evaluated").sum())
        summary.append(dict(subset=k,n=n,flags=h,rate=h/n,errors=errors,ci_low=0 if h==0 else float(beta.ppf(.025,h,n-h+1)),ci_high=1 if h==n else float(beta.ppf(.975,h+1,n-h))))
    q=pd.DataFrame(summary);q.to_csv(L/"summary.csv",index=False);print(q.to_string(index=False),flush=True)
    a=q.set_index("subset")
    gates=dict(complete=len(s)==1339,error_free=bool(s.status.eq("evaluated").all()),null_zero=int(a.loc["explicit_null_all","flags"])==0,
         original_floor=int(a.loc["orig_p19_benchmark_64","flags"])>=25,fresh_benchmark=float(a.loc["fresh_benchmark","rate"])>=.5,
         theta4=float(a.loc["fresh_benchmark_theta4","rate"])>=.3,overlap=float(a.loc["fresh_signal_in_overlap","rate"])>=.1,
         grid=int(a.loc["fresh_sensitivity_grid","flags"])>=7,all_arrays=len(list((L/"injections").glob("*.npz")))==len(s) and len(list((L/"fits").glob("*.npz")))==len(s))
    verdict=dict(gates=gates,survey_ready=all(gates.values()),real_sky="NOT_RUN (conditional on successful blind gate)",target_90_achieved=float(a.loc["fresh_benchmark","rate"])>=.9)
    (L/"verdict.json").write_text(json.dumps(verdict,indent=2)+"\n");print(verdict,flush=True)
    return verdict

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["setup","run","report"]);p.add_argument("--work",required=True);p.add_argument("--lock",required=True);p.add_argument("--workers",type=int,default=8);a=p.parse_args()
    if a.mode=="setup": setup(a.work,a.lock,a.workers)
    elif a.mode=="run": run(a.work,a.lock,a.workers)
    else: report(a.lock)
