"""Reconstruct queued archival epochs and plot descriptive residuals, not new lens fits."""
import argparse,json,io
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import phase22_inputs as I
import phase19_blind as B
import phase21_models as M

def main():
    p=argparse.ArgumentParser();p.add_argument("--work",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--workers",type=int,default=6);args=p.parse_args()
    out=args.out; q=pd.read_csv(out/"real_followup_queue_full_scores.csv",dtype={"source_id":str})
    I.prepare(args.work,set(q.source_id),args.workers)
    ledger=I.ledger().set_index("source_id")
    rows=[]
    fig, axes = plt.subplots(len(q),3,figsize=(12,len(q)*2.0),layout="constrained")
    with ZipFile(out/"real_queued_epoch_arrays.zip","w",compression=ZIP_DEFLATED,compresslevel=6) as z:
        for i,r in enumerate(q.itertuples()):
            rec=ledger.loc[r.source_id].to_dict();rec["source_id"]=r.source_id
            raw=B.load_real_joint(args.work,rec);jd=M.calibrate_joint_noise_v3(raw)
            assert len(jd.ta)==r.n_AL and len(jd.gaia_stream.t)==r.n_G and sum(len(s.t) for s in jd.ground_streams)==r.n_ground
            assert np.isclose(jd.meta["noise_cal"]["e_agis_mas"],r.e_agis_mas,rtol=1e-6,atol=1e-8)
            assert np.isclose(jd.meta["noise_cal"]["k_g"],r.k_g_cal,rtol=1e-6,atol=1e-8)
            pos=np.linalg.lstsq(jd.Xw,jd.wa/jd.swa,rcond=None)[0]
            residual=jd.wa-jd.X@pos
            pack=dict(domain=np.array("REAL_SKY_ARCHIVED_PHASE21"), source_id=np.array(r.source_id),
                      stream_names=np.asarray([s.name for s in jd.streams]),ta=jd.ta,al=jd.wa,sigma_AL=jd.swa,
                      sigma_AL_raw=raw.swa,design_AL=jd.X,AL_5param_residual=residual,
                      scan_angle=jd.psi,visit=jd.visit,transit_id=np.asarray(jd.transit_id,dtype=str))
            for j,s in enumerate(jd.streams):
                ax=axes[i,0 if s.is_ground else 1]
                base=float(np.median(s.f))
                ax.errorbar(s.t,s.f/base,yerr=s.sf/base,fmt=".",ms=1.5,alpha=.5,lw=.35,label=s.name)
                pack.update({f"s{j}_time":s.t,f"s{j}_flux":s.f,f"s{j}_sigma":s.sf,f"s{j}_sigma_raw":raw.streams[j].sf,f"s{j}_median":np.array(base)})
            axes[i,2].errorbar(jd.ta,residual,yerr=jd.swa,fmt=".",ms=2.5,lw=.5,alpha=.75)
            axes[i,2].axhline(0,color=".6",lw=.6)
            for ax in axes[i]:
                ax.axvline(r.ellis_t0,color="tab:orange",ls=":",lw=.9)
                ax.axvspan(r.ellis_t0-r.ellis_tE,r.ellis_t0+r.ellis_tE,color="tab:orange",alpha=.08)
                ax.set_xlim(min(jd.tmin,float(jd.ta.min())),max(jd.tmax,float(jd.ta.max())))
                ax.tick_params(labelsize=7)
            axes[i,0].set_ylabel(f"{r.phase23_priority}. {r.event}\nrelative flux",fontsize=7)
            axes[i,0].legend(fontsize=5,loc="upper left",frameon=False,ncol=2)
            axes[i,1].set_ylabel("relative G flux",fontsize=7)
            axes[i,2].set_ylabel("AL residual (mas)",fontsize=7)
            if i==0:
                for ax,title in zip(axes[i],("Ground photometry","Gaia G","Gaia AL − 5-parameter null")):ax.set_title(title)
            if i==len(q)-1:
                for ax in axes[i]:ax.set_xlabel("Project epoch time (days)")
            bio=io.BytesIO();np.savez_compressed(bio,**pack)
            z.writestr(ZipInfo(f"{r.phase23_priority:02d}_{r.source_id}.npz"),bio.getvalue(),compress_type=ZIP_DEFLATED,compresslevel=6)
            active=np.abs(jd.ta-r.ellis_t0)<=r.ellis_tE
            al_chi2=float(np.sum((residual/jd.swa)**2))
            rows.append(dict(source_id=r.source_id,event=r.event,priority=r.phase23_priority,lane=r.phase23_lane,
                      data_domain="REAL_SKY_ARCHIVED_PHASE21",prior_reject=r.reject_stage,thetaE_mas=r.ellis_thetaE,
                      artificial_cap=r.ellis_artificial_cap,visits_during_fitted_tE=len(np.unique(jd.visit[active])),
                      total_visits=len(np.unique(jd.visit)),G_epochs_during_fitted_tE=int(np.sum(np.abs(jd.gaia_stream.t-r.ellis_t0)<=r.ellis_tE)),
                      AL_null_chi2_reconstructed=al_chi2,AL_null_chi2_archived=r.null_chi2_AL,
                      AL_null_chi2_agreement=bool(np.isclose(al_chi2,r.null_chi2_AL,rtol=1e-6,atol=1e-6)),
                      AL_dchi2_null=r.dchi2_AL_null,AL_dchi2_point=r.dchi2_AL_point,joint_dchi2_point=r.dchi2_joint_point,
                      G_dchi2_null=r.dchi2_G_null,red_chi2_G=r.red_chi2_G,red_chi2_AL=r.red_chi2_AL,
                      comparators="NOT_EVALUATED" if pd.isna(r.pt_trend_chi2) else "SEE_ARCHIVED_FULL_SCORES",
                      cv="NOT_REACHED",independent_followup="NOT_DONE",disposition="FOLLOWUP_ONLY_REJECTED"))
    fig.suptitle("REAL SKY • historical Phase 21 follow-up queue (all rejected); orange = archived Ellis fit t0 ± tE",fontsize=12)
    fig.savefig(out/"real_queued_epoch_panels.png",dpi=100);plt.close(fig)
    pd.DataFrame(rows).to_csv(out/"real_epoch_review.csv",index=False)
    print(pd.DataFrame(rows)[["priority","event","visits_during_fitted_tE","G_epochs_during_fitted_tE","AL_null_chi2_agreement","artificial_cap","prior_reject"]].to_string(index=False))
if __name__=="__main__":main()
