"""Retrospective discovery prioritization. No calls to any detector or lens fitter."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXPECTED_REAL_SHA = "31998448e6751ae358f9fce98a63f03d7cc5124ffda2481466842f8e5299b692"
SUITES = {"fresh_benchmark": 96, "fresh_sensitivity_grid": 192, "fresh_signal_in_overlap": 96}

def verify(root, manifest):
    for line in manifest.read_text().splitlines():
        digest, rel = line.split(maxsplit=1)
        p = root / rel.strip().lstrip("*")
        if hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            raise ValueError(f"archive checksum mismatch: {p}")

def residual(y, X, sigma):
    """Weighted residual after linear nuisance profiling; rank-deficient cases allowed."""
    yw, Xw = y / sigma, X / sigma[:, None]
    return yw - Xw @ np.linalg.lstsq(Xw, yw, rcond=None)[0]

def sq(x):
    return float(x @ x)

def real_queue(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != EXPECTED_REAL_SHA:
        raise ValueError("Phase 21 real scores differ from protocol")
    d = pd.read_csv(path, dtype={"source_id": str}, low_memory=False)
    assert len(d) == 884 and d.source_id.is_unique
    assert d.bwsb_g18.sum() == 613 and d.bwsb_g185.sum() == 884 and d.candidate.sum() == 0
    score = ["dchi2_ground_null", "dchi2_AL_null", "dchi2_joint_point", "dchi2_AL_point"]
    elig = d.status.eq("evaluated") & np.isfinite(d[score]).all(axis=1) & d.dchi2_ground_null.gt(0) & d.dchi2_AL_null.gt(0)
    d["phase23_eligible"] = elig
    d["phase23_lane"] = ""
    d["phase23_rank"] = pd.Series(pd.NA, index=d.index, dtype="Int64")
    d["phase23_priority"] = pd.Series(pd.NA, index=d.index, dtype="Int64")
    d["phase23_disposition"] = "NOT_QUEUED_PRIOR_REJECTED"
    offset = 0
    for lane, col in [("J_joint", "dchi2_joint_point"), ("A_al", "dchi2_AL_point")]:
        pick = d[elig & d.phase23_lane.eq("") & d[col].gt(0)].sort_values([col, "source_id"], ascending=[False, True]).head(10)
        d.loc[pick.index, "phase23_lane"] = lane
        d.loc[pick.index, "phase23_rank"] = np.arange(1, len(pick)+1)
        d.loc[pick.index, "phase23_priority"] = offset + np.arange(1, len(pick)+1)
        d.loc[pick.index, "phase23_disposition"] = "FOLLOWUP_ONLY_REJECTED"
        offset += len(pick)
    d["data_domain"] = "REAL_SKY_ARCHIVED_PHASE21"
    d["independent_followup"] = "NOT_DONE"
    d["v4_real_scoring"] = "NOT_RUN"
    return d

def oracle_row(r, inj, fit):
    names = list(inj["stream_names"])
    assert names == list(fit["stream_names"]) and names.count("Gaia_G") == 1
    al, X, sig, ta, visit = [fit[k] for k in ("observed_al","design_al","sigma_al","ta","visit")]
    shift = inj["al_shift"]
    assert np.array_equal(al, inj["wa"])
    assert np.linalg.matrix_rank(X / sig[:,None]) == 5
    ar = residual(shift, X, sig)
    pervisit = pd.Series(ar**2).groupby(visit).sum()
    k = visit != pervisit.idxmax()
    lovo = sq(residual(shift[k], X[k], sig[k])) if np.linalg.matrix_rank(X[k]/sig[k,None]) == 5 else np.nan
    # Archived feasible point shift; change only linear astrometric nuisance.
    pshift = fit["point_pred_al"] - X @ fit["point_pos"]
    point_al = sq(residual(shift - pshift, X, sig))
    ground = gg = pg = pgg = 0.
    n_ground_in = n_g_in = 0
    for i, name in enumerate(names):
        key = name.replace("-","_").replace(" ","_")
        t, sigma, point = [fit[f"s{i}_{k}"] for k in ("time","sigma","point_pred")]
        y = float(inj[f"base_{key}"]) * inj[f"ratio_{key}"]
        assert np.array_equal(fit[f"s{i}_flux"], inj[f"f_{key}"])
        rr = residual(y, np.ones((len(y),1)), sigma)
        # Feasible positive rescaling of source+blend together, retaining Gaia fraction.
        p, v = point/sigma, y/sigma
        scale = max(float(p @ v / (p @ p)), np.finfo(float).tiny) if p @ p > 0 else 1.
        distance = sq(v - scale*p)
        n_in = int(np.sum(np.abs(t-r.true_t0) <= r.true_tE))
        if name == "Gaia_G":
            gg += sq(rr); pgg += distance; n_g_in += n_in
        else:
            ground += sq(rr); pg += distance; n_ground_in += n_in
    total = ground + gg + sq(ar)
    point_total = pg + pgg + point_al
    return dict(source_id=r.source_id, trial=r.trial, suite=r.suite, data_domain="SIMULATED_INJECTION_ON_REAL_CADENCE",
                recovered=bool(r.candidate), reject_stage=r.reject_stage, thetaE_mas=r.true_thetaE, G=r.gaia_g_mag,
                tE_days=r.true_tE, abs_u0=abs(r.true_u0), survey_mode=r.survey_mode,
                n_visits=len(pervisit), visits_within_tE=len(np.unique(visit[abs(ta-r.true_t0)<=r.true_tE])),
                ground_epochs_within_tE=n_ground_in, G_epochs_within_tE=n_g_in,
                S2_ground=ground, S2_G=gg, S2_AL=sq(ar), S2_joint=total, S2_AL_lovo=lovo,
                top_visit_fraction=float(pervisit.max()/sq(ar)) if sq(ar)>0 else 0.,
                point_distance_ground=pg, point_distance_G=pgg, point_distance_AL=point_al,
                point_distance_joint=point_total, conventional_distance_upper=min(total,point_total),
                info_AL9=sq(ar)>=9, info_lovo625=lovo>=6.25, info_ground16=ground>=16,
                info_joint59=total>=59, info_all=bool(sq(ar)>=9 and lovo>=6.25 and ground>=16 and total>=59))

def map_information(root):
    verify(root, root/"SHA256SUMS_v0.22.0.txt")
    s = pd.read_csv(root/"scores.csv",dtype={"source_id":str},low_memory=False)
    s = s[s.truth.eq("ellis") & s.suite.isin(SUITES)].copy()
    assert s.groupby("suite").size().to_dict() == SUITES
    assert s.status.eq("evaluated").all() and not s.duplicated(["source_id","trial"]).any()
    zs = [ZipFile(z) for z in sorted(root.glob("injections_part*.zip"))+sorted(root.glob("fits_part*.zip"))]
    lookup = {}
    for z in zs:
        for name in z.namelist():
            if name in lookup: raise ValueError("duplicate archive entry")
            lookup[name] = z
    try:
        rows=[]
        for r in s.itertuples():
            filename=f"{r.source_id}_{r.trial}.npz"
            with np.load(io.BytesIO(lookup["injections/"+filename].read("injections/"+filename)),allow_pickle=False) as inj, np.load(io.BytesIO(lookup["fits/"+filename].read("fits/"+filename)),allow_pickle=False) as fit:
                rows.append(oracle_row(r,inj,fit))
        return pd.DataFrame(rows)
    finally:
        for z in zs: z.close()

def summarize(a):
    names = {"thetaE_mas":[0,1,2.5,4,10,np.inf],"G":[0,15,16,17,18,np.inf],"tE_days":[0,30,60,120,240,np.inf],"abs_u0":[0,.3,.6,1.2,np.inf],"visits_within_tE":[0,1,2,4,np.inf]}
    out=[]
    for dim, v in [("all",pd.Series("all",index=a.index)),("suite",a.suite),("survey_mode",a.survey_mode),
                   *[(k,pd.cut(a[k],bins,right=False).astype(str)) for k,bins in names.items()],
                   ("oracle_all",a.info_all.astype(str))]:
        for group,g in a.groupby(v,dropna=False):
            out.append(dict(dimension=dim,group=str(group),n=len(g),recovered=int(g.recovered.sum()),recovery_rate=g.recovered.mean(),cadences=g.source_id.nunique(),
                            AL9=int(g.info_AL9.sum()),lovo625=int(g.info_lovo625.sum()),ground16=int(g.info_ground16.sum()),joint59=int(g.info_joint59.sum()),all_four=int(g.info_all.sum()),
                            median_S2_AL=g.S2_AL.median(),median_S2_joint=g.S2_joint.median(),conventional_upper_lt25=int(g.conventional_distance_upper.lt(25).sum()),
                            median_conventional_upper=g.conventional_distance_upper.median(),missing_lovo=int(g.S2_AL_lovo.isna().sum())))
    return pd.DataFrame(out)

def plot_info(a, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1,2,figsize=(12,5.1),layout="constrained")
    for found, g in a.groupby("recovered"):
        label = "Recovered" if found else "Missed"
        axes[0].scatter(g.thetaE_mas,np.maximum(g.S2_AL,1e-6),s=20,alpha=.65,label=label)
        axes[1].scatter(np.maximum(g.S2_joint,1e-6),np.maximum(g.conventional_distance_upper,1e-6),s=20,alpha=.65,label=label)
    axes[0].set(xscale="log",yscale="log",xlabel="Injected thetaE (mas)",ylabel="AL signal distance to null (S²)")
    axes[0].axhline(9,color="0.5",ls="--",lw=1)
    axes[1].set(xscale="log",yscale="log",xlabel="Joint signal distance to null (S²)",ylabel="Conventional distance upper bound (S²)")
    axes[1].axhline(25,color="0.5",ls="--",lw=1)
    axes[1].axvline(59,color="0.5",ls=":",lw=1)
    for ax in axes: ax.legend(frameon=False);ax.grid(alpha=.15)
    fig.suptitle("Phase 23 • 384 SIMULATED Ellis injections; archived Phase 22 recovery")
    fig.savefig(out,dpi=135);plt.close(fig)

def main():
    p=argparse.ArgumentParser();p.add_argument("--phase22",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    a=map_information(args.phase22)
    a.to_csv(out/"oracle_per_injection.csv",index=False)
    s=summarize(a);s.to_csv(out/"oracle_subsets.csv",index=False);plot_info(a,out/"simulated_information.png")
    d=real_queue(ROOT/"archives/v0.21.0/phase21_discovery_scores.csv")
    keep=["source_id","event","bwsb_g18","bwsb_g185","p19_top10_nearmiss","survey_mode","gaia_g_mag","n_ground","n_G","n_AL","n_visits","status","reject_stage","candidate","near_miss","dchi2_ground_null","dchi2_G_null","dchi2_AL_null","dchi2_joint_point","dchi2_AL_point","dchi2_ground_point","dchi2_G_point","phase23_eligible","phase23_lane","phase23_rank","phase23_priority","phase23_disposition","data_domain","independent_followup","v4_real_scoring"]
    d[keep].to_csv(out/"real_rank_ledger.csv",index=False)
    q=d[d.phase23_priority.notna()].sort_values("phase23_priority")
    q.to_csv(out/"real_followup_queue_full_scores.csv",index=False)
    metrics=dict(simulated_trials=len(a),simulated_recovered=int(a.recovered.sum()),simulated_all_four=int(a.info_all.sum()),
                 simulated_recovered_all_four=int(a[a.info_all].recovered.sum()),simulated_low_conventional_upper=int(a.conventional_distance_upper.lt(25).sum()),
                 real_archive_rows=len(d),real_primary=613,real_extended=884,real_phase21_survivors=0,
                 real_eligible=int(d.phase23_eligible.sum()),real_queue=len(q),real_queue_primary=int(q.bwsb_g18.sum()),
                 real_queue_old_p19_top10=int(q.p19_top10_nearmiss.sum()),real_queue_prior_rejections=q.reject_stage.value_counts().to_dict(),
                 real_queue_lanes=q.phase23_lane.value_counts().to_dict(),real_v4_not_run=True,independent_followup_done=0,survey_ready=False)
    (out/"phase23_summary.json").write_text(json.dumps(metrics,indent=2)+"\n")
    print(s.to_string(index=False));print(json.dumps(metrics,indent=2))
if __name__=="__main__": main()
