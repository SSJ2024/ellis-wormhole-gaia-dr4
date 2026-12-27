"""Paired finite-source injections into Week 2 actual time series, unchanged detector.
Keep Week 3 blend-stress geometry identical across source sizes and truth models.
"""
import concurrent.futures as cf
import numpy as np,pandas as pd
import dev_fit as F
from holdout_fit import robust,select_path
from finite_source import disk
from dip_veto import Dips
ROOT=F.ROOT;V=ROOT/'03_validation/phase4'
RHOS=[0.,.01,.1,.5,1.,2.]
def worker(job):
 sid,index=job;select_path(False);s=F.Search(sid,1.,1.);rng=np.random.default_rng(813071+index);x,sign,theta=F.geometry(s,index,0,rng)
 D=Dips(s);out=[]
 for truth,m in F.MODELS.items():
  _,_,up=F.track(s.tp,s.e,s.n,x,sign);ue,un,ua=F.track(s.ta,s.ae,s.an,x,sign)
  for rho in RHOS:
   mag,_=disk(up,rho,m);_,coef=disk(ua,rho,m);shift=theta*coef*(ue*s.s+un*s.c)
   f=s.ft+s.fbase*(mag-1);w=s.wa+shift
   q=s.compare(f,w,'joint');r=robust(s,sid,f,w,q,'joint');vd=dict(passes_dip_veto=False,final_flag=False,best_dip_model='',dip_minus_ellis=np.nan)
   if r['robust_flag']:
    name,best=D.fit(f,w);gap=best[name]-q['ellis_chi2'];vd=dict(passes_dip_veto=bool(gap>=15),final_flag=bool(gap>=15),best_dip_model=name,dip_minus_ellis=gap)
   row=dict(source_id=sid,truth=truth,rho=rho,true_t0=x[0],true_tE=np.exp(x[1]),true_thetaE=theta,true_u0=sign*np.exp(x[2]),true_piE=x[4],true_phi=x[3],min_sampled_magnification=float(np.min(mag)),max_sampled_magnification=float(np.max(mag)),max_sampled_al_shift=float(np.max(np.abs(shift))),**q,**r,**vd)
   out.append(row)
 return out
if __name__=='__main__':
 s=pd.read_csv(ROOT/'01_data/development/sample.csv',dtype={'source_id':str});s=s[s['class']=='stable'];out=[]
 with cf.ProcessPoolExecutor(max_workers=6) as ex:
  for fut in cf.as_completed([ex.submit(worker,(r.source_id,i)) for i,r in s.iterrows()]):
   a=fut.result();out.extend(a);pd.DataFrame(out).to_csv(V/'finite_stress_scores.csv',index=False);print('FINITE',a[0]['source_id'],[(r['truth'],r['rho'],r['ellis_flag'],r['robust_flag'],r['final_flag']) for r in a],flush=True)
