"""Read-only P20/P21 audit: exact true-trajectory diagnostics distinguish weak data,
model/gate limitations, and indeterminate confounds; no discovery scores loaded."""
from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd
import phase22_inputs as I
import phase21_audit as A
import phase21_models as M
import phase19_blind as B

def categorize(r):
    if r.candidate:
        return "recovered", "recovered"
    stage = r.reject_stage
    # A low projected SNR is evidence under the archived noise model, NOT a proof
    # of a fundamental information-theoretic impossibility.
    if stage == "failed_al_wobble":
        if r.snr2_al_cal < 9:
            if r.snr2_al_raw >= 9 and r.e_agis_check > 0:
                return "information_or_noise_model", "AL below target only with AGIS excess"
            if r.vis_in_1tE == 0:
                return "information_limited", "no Gaia visit within tE"
            return "information_limited", "low projected true AL SNR"
        if r.or_dchi2_al_lin >= 9 and r.fit_gap_total > 15:
            return "detector_design", "oracle AL passes; joint fit worse than truth by >15"
        if r.or_dchi2_al_lin >= 9:
            return "detector_design", "oracle AL passes; fitted trajectory or gate fails"
        return "information_or_noise_model", "realized AL noise fluctuation at known trajectory"
    if stage in ("failed_ground_brightening","failed_gaia_brightening"):
        gr = stage.startswith("failed_ground")
        if (r.dchi2_ground_null >= 16 and r.dchi2_phot_null >= 50 and r.true_peak_rat_gr < 1.01) if gr else (r.dchi2_G_null >= 9 and r.true_peak_rat_g < 1.005):
            return "detector_design", "brightening-only gate rejects dimming"
    if stage.startswith("failed_ground_excursion") or stage == "failed_ground_brightening":
        if r.snr2_gr < 16:
            return "information_limited", "weak true ground photometry"
        return "indeterminate", "ground excursion versus fit/cadence"
    if stage.startswith("failed_gaia_excursion") or stage == "failed_gaia_brightening":
        if r.snr2_g < 9:
            return "information_limited", "weak true Gaia G photometry"
        return "indeterminate", "Gaia excursion versus fit/cadence"
    if stage.startswith("failed_cv") or stage == "failed_lovo":
        if r.snr2_al_lovo_reproj < 6.25 or r.top_v_snr_frac > 0.5:
            return "information_limited", "AL information concentrated in one visit or weak after deletion"
        return "indeterminate", "predictive fit instability or competing model"
    if "wing" in stage:
        return "information_limited", "insufficient observed wing coverage"
    if "joint_point" in stage or "trend" in stage or "competitor" in stage or "noncontradiction" in stage:
        return "indeterminate", "model indistinguishability or competing fit; no proven oracle bound"
    if "chi2" in stage:
        return "indeterminate", "residual noise or model mismatch"
    return "indeterminate", stage

def audit(work, out):
    W, O = Path(work), Path(out); O.mkdir(parents=True, exist_ok=True)
    I.verify_archive(20); I.verify_archive(21)
    d20 = I.read(I.pfile(21,"audit_p20_all_448_ellis"))
    d21 = I.read(I.pfile(21,"val_scores"))
    d21 = d21[d21.truth.eq("ellis")].copy()
    assert len(d20)==len(d21)==448
    I.unpack_injections(21,W/"p21")
    rows=[]
    for sid,g in d21.groupby("source_id"):
        jd = B.load_real_joint(W,g.iloc[0].to_dict())
        for r in g.to_dict("records"):
            with np.load(W/"p21/blind/injections"/f"{sid}_{r['trial']}.npz",allow_pickle=False) as z:
                pack = {k:z[k].copy() for k in z.files}
            # Match actual v3 noise scaling, computed on injection input (not original flux).
            sy = dict(fluxes={s.name:pack[f"f_{B._safe_key(s.name)}"] for s in jd.streams},wa=pack["wa"])
            inj = B._apply_synthetic_to_jd(jd,sy)
            jc = M.calibrate_joint_noise_v3(inj)
            r.update(A._eval_oracle_and_noise(jd,jc,pack,r))
            r["fit_gap_total"] = r["ellis_chi2"]-r["or_chi2_total"]
            rows.append(r)
    d21=pd.DataFrame(rows)
    allrows=[]
    for p,d in [(20,d20),(21,d21)]:
        d=d.copy(); d["phase"]=p; d["data_domain"]="SIMULATED_INJECTION_ON_REAL_CADENCE"
        d[["audit_class","audit_cause"]]=pd.DataFrame([categorize(r) for r in d.itertuples()],index=d.index)
        allrows.append(d)
    a=pd.concat(allrows,ignore_index=True)
    a.to_csv(O/"per_injection_audit.csv",index=False)
    misses=a[~a.candidate]
    summary=misses.groupby(["phase","suite","audit_class","audit_cause"]).size().rename("n").reset_index()
    summary.to_csv(O/"miss_cause_summary.csv",index=False)
    counts=misses.groupby(["phase","audit_class"]).size().unstack(fill_value=0)
    (O/"audit_summary.json").write_text(json.dumps({"trials":a.groupby("phase").size().to_dict(),"misses":misses.groupby("phase").size().to_dict(),"classes":counts.to_dict("index"),"limitations":"Retrospective diagnoses, conditional on archived uncertainties; not an impossibility proof or a new blind result."},indent=2)+"\n")
    print(counts.to_string(),flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",required=True);ap.add_argument("--out",required=True);ap.add_argument("--prepare",action="store_true");args=ap.parse_args()
    if args.prepare:
        d=I.read(I.pfile(21,"val_scores"));ids=set(d[d.truth.eq("ellis")].source_id)
        I.prepare(args.work,ids)
    audit(args.work,args.out)
