"""Controlled model-misspecification stress test, on Week 2 development stars only."""
import concurrent.futures as cf
import numpy as np,pandas as pd
import dev_fit as F
from holdout_fit import robust,select_path
ROOT=F.ROOT;V=ROOT/'03_validation/holdout'
# Three source fractions, one new reproducible geometry per original stable star. Matched across model and dilution.
FRACTIONS=[1.,.5,.25]
def worker(job):
 sid,index=job;select_path(False);s=F.Search(sid,1.,1.);rng=np.random.default_rng(813071+index);x,sign,theta=F.geometry(s,index,0,rng);out=[]
 for truth,m in F.MODELS.items():
  _,_,u=F.track(s.tp,s.e,s.n,x,sign);mag,_=m(u)
  ue,un,u=F.track(s.ta,s.ae,s.an,x,sign);maga,sc=m(u);unblended=theta*sc*(ue*s.s+un*s.c)
  for frac in FRACTIONS:
   # Unresolved blend shares baseline sky position and motion; only the lensed source contributes to the changing centroid.
   # Constant blend light dilutes the flux change and centroid. No separation/parallax difference, finite size or added photon noise.
   f=s.ft+s.fbase*frac*(mag-1)
   weight=frac*maga/(1-frac+frac*maga)
   w=s.wa+unblended*weight
   q=s.compare(f,w,'joint');r=robust(s,sid,f,w,q,'joint')
   out.append(dict(source_id=sid,truth=truth,source_fraction=frac,true_t0=x[0],true_tE=np.exp(x[1]),true_thetaE=theta,true_u0=sign*np.exp(x[2]),true_piE=x[4],true_phi=x[3],min_injected_flux_ratio=float(np.min(1+frac*(mag-1))),max_injected_al_shift=float(np.max(np.abs(unblended*weight))),**q,**r))
 return out
if __name__=='__main__':
 s=pd.read_csv(ROOT/'01_data/development/sample.csv',dtype={'source_id':str});s=s[s['class']=='stable'];out=[]
 with cf.ProcessPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(worker,(row.source_id,i)) for i,row in s.iterrows()]):
   a=fut.result();out.extend(a);pd.DataFrame(out).to_csv(V/'blend_stress_scores.csv',index=False);print('BLEND',a[0]['source_id'],[(r['truth'],r['source_fraction'],r['ellis_flag'],r['robust_flag']) for r in a],flush=True)
