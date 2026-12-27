"""Offline transit-fit source-parallax audit and separate distance-anchored injections."""
import concurrent.futures as cf,hashlib,json
from pathlib import Path
import numpy as np,pandas as pd
from prepare import matrix,fit_agis
from phase4_physics import theta_mas,MAS,PC,RSUN
import phase5_inject as I
from holdout_fit import select_path
import dev_fit as F
ROOT=F.ROOT;V=ROOT/'03_validation/phase5'
A=V/'distance_anchored';A.mkdir(exist_ok=True)
def estimate(sid):
 select_path(True);p,a=F.load(sid);X=matrix(a);sig=np.hypot(a.sigma.to_numpy(),F.FLOOR_A);Xw=X/sig[:,None];w=a.w.to_numpy()/sig
 c=np.linalg.lstsq(Xw,w,rcond=None)[0];r=w-Xw@c;red=float(r@r/(len(w)-5));cov=np.linalg.inv(Xw.T@Xw)*max(1,red);err=float(np.sqrt(cov[4,4]));snr=c[4]/err
 ccd=pd.read_csv(ROOT/'01_data/holdout/derived'/sid/'astrometry_ccd.csv');ag,n=fit_agis(ccd)
 return dict(source_id=sid,parallax_mas=c[4],parallax_error_mas=err,snr=snr,transit_reduced_chi2=red,transits=len(w),agis_reconstructed_parallax_mas=ag[4],agis_ccds=n,parallax_difference_mas=c[4]-ag[4],eligible=bool(c[4]>0 and snr>=5),inverse_parallax_distance_kpc=(1/c[4] if c[4]>0 and snr>=5 else np.nan))
def simulate(job):
 I.V=A
 return I.simulate(job)
if __name__=='__main__':
 d=pd.read_csv(V/'draws.csv',dtype={'source_id':str});ids=d.source_id.unique();par=pd.DataFrame([estimate(sid) for sid in ids]);par.to_csv(A/'parallax_audit.csv',index=False)
 eligible=par[par.eligible];print('DISTANCE ELIGIBLE',len(eligible),'/',len(par),'median',eligible.inverse_parallax_distance_kpc.median(),flush=True)
 d=d[d.log10_radius_lower.isin([4,5])].merge(eligible[['source_id','inverse_parallax_distance_kpc']],on='source_id',validate='many_to_one')
 for i,r in d.iterrows():
  ds=r.inverse_parallax_distance_kpc;dl=ds*(r.lens_distance_kpc/r.source_distance_kpc)
  theta=theta_mas(r.throat_radius_km,dl,ds);te=theta*MAS*dl*1000*PC/(r.speed_kms*1000*86400);pi=(1/dl-1/ds)/theta;rho=r.stellar_radius_rsun*RSUN/(ds*1000*PC)/(theta*MAS)
  d.loc[i,['source_distance_kpc','lens_distance_kpc','true_thetaE','true_tE','true_piE','rho','inside_search_scale_bounds']]=[ds,dl,theta,te,pi,rho,10<=te<=500 and pi<=1 and theta<=F.MAXTH]
 d.to_csv(A/'draws.csv',index=False);(A/'manifest.json').write_text(json.dumps(dict(eligible_sources=len(eligible),draws=len(d),sha256=hashlib.sha256((A/'draws.csv').read_bytes()).hexdigest()),indent=2))
 out=[]
 with cf.ProcessPoolExecutor(max_workers=5) as ex:
  futs=[ex.submit(simulate,(sid,g.to_dict('records'))) for sid,g in d.groupby('source_id')]
  for f in cf.as_completed(futs):
   a=f.result();out.extend(a);pd.DataFrame(out).to_csv(A/'scores.csv',index=False);print('DISTANCE INJECT',len(out),a[0]['source_id'],[(x['log10_radius_lower'],x['truth'],x['final_flag']) for x in a],flush=True)
 print('DISTANCE DONE',len(out),flush=True)
