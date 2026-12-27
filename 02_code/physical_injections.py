"""Physically linked radius, duration, parallax, and finite source injections into real residuals."""
import concurrent.futures as cf
import numpy as np,pandas as pd
import dev_fit as F
from holdout_fit import select_path,robust
from finite_source import disk
from dip_veto import Dips
from phase4_physics import theta_mas,MAS,PC,RSUN
ROOT=F.ROOT;V=ROOT/'03_validation/phase4'
CASES=[(1000,10),(1000,100),(10000,10),(10000,100),(100000,10),(100000,100),(1000000,100)]
def worker(job):
 sid,index=job;select_path(False);s=F.Search(sid,1.,1.);rng=np.random.default_rng(610027+index);x0,sign,_=F.geometry(s,index,0,rng);D=Dips(s);out=[]
 for a,speed in CASES:
  theta=theta_mas(a,4,8);te=theta*MAS*4*1000*PC/(speed*1000*86400);pie=.125/theta;rho=10*RSUN/(8*1000*PC)/(theta*MAS)
  x=x0.copy();x[1]=np.log(te);x[4]=pie;within=10<=te<=500 and pie<=1 and theta<=20
  _,_,up=F.track(s.tp,s.e,s.n,x,sign);ue,un,ua=F.track(s.ta,s.ae,s.an,x,sign)
  for kind,m in F.MODELS.items():
   mag,_=disk(up,rho,m);_,coef=disk(ua,rho,m);shift=theta*coef*(ue*s.s+un*s.c)
   f=s.ft+s.fbase*(mag-1);w=s.wa+shift
   q=s.compare(f,w,'joint');r=robust(s,sid,f,w,q,'joint');vd=dict(final_flag=False,dip_minus_ellis=np.nan,best_dip_model='')
   if r['robust_flag']:
    name,best=D.fit(f,w);gap=best[name]-q['ellis_chi2'];vd=dict(final_flag=bool(gap>=15),dip_minus_ellis=gap,best_dip_model=name)
   out.append(dict(source_id=sid,truth=kind,ellis_scenario_radius_km=a,speed_kms=speed,true_thetaE_mas=theta,true_tE_days=te,true_piE=pie,rho=rho,true_u0=sign*np.exp(x[2]),true_t0=x[0],true_phi=x[3],inside_search_scale_bounds=within,min_sampled_magnification=float(mag.min()),max_sampled_magnification=float(mag.max()),**q,**r,**vd))
 return out
if __name__=='__main__':
 d=pd.read_csv(ROOT/'01_data/development/sample.csv',dtype={'source_id':str});d=d[d['class']=='stable'];out=[]
 with cf.ProcessPoolExecutor(max_workers=6) as ex:
  for fut in cf.as_completed([ex.submit(worker,(r.source_id,i)) for i,r in d.iterrows()]):
   a=fut.result();out.extend(a);pd.DataFrame(out).to_csv(V/'physical_injection_scores.csv',index=False);print('PHYS INJ',a[0]['source_id'],[(r['truth'],r['ellis_scenario_radius_km'],r['speed_kms'],r['final_flag']) for r in a],flush=True)
