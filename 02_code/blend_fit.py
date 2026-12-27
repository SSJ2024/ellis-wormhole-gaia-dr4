"""Exploratory co-located-blend fit on development simulations only; not a frozen detector."""
import numpy as np,pandas as pd,concurrent.futures as cf
from scipy.optimize import least_squares
import dev_fit as F
from holdout_fit import select_path
ROOT=F.ROOT;V=ROOT/'03_validation/holdout'
def solve(s,f,w,model,initial):
 fun=F.MODELS[model];xf=f/s.sf;ya=s.pro(w/s.sw)
 sign=np.sign(initial[model+'_u0']);base=np.array([initial[model+'_t0'],np.log(initial[model+'_tE']),np.log(abs(initial[model+'_u0'])),initial[model+'_phi'],initial[model+'_piE']])
 lo=np.r_[s.lo,.02];hi=np.r_[s.hi,1.]
 def ev(par,sign,details=False):
  x,frac=par[:5],par[5]
  _,_,u=F.track(s.tp,s.e,s.n,x,sign);mag,_=fun(u);m=(1+frac*(mag-1))/s.sf;f0=(m@xf)/(m@m)
  ue,un,u=F.track(s.ta,s.ae,s.an,x,sign);mag,sc=fun(u);weight=frac*mag/(1-frac+frac*mag)
  k=s.pro(sc*(ue*s.s+un*s.c)*weight/s.sw);theta=np.clip((k@ya)/max(k@k,1e-20),0,F.MAXTH)
  rr=np.r_[xf-m*f0,ya-k*theta]
  return (rr,f0,theta) if details else rr
 # Include full unblended solution exactly; new hypothesis cannot be worse from this local search.
 initial_vec=np.r_[base,1.];r=ev(initial_vec,sign);start_chi=float(r@r);assert abs(start_chi-initial[model+'_chi2'])<max(1e-4,abs(start_chi)*1e-8)
 best=(start_chi,initial_vec,sign)
 for sig,frac in [(sign,.999),(sign,.5),(sign,.25),(-sign,.5)]:
  x0=np.clip(np.r_[base,frac],lo+1e-7,hi-1e-7)
  res=least_squares(lambda z:ev(z,sig),x0,bounds=(lo,hi),max_nfev=130,x_scale=[100,1,1,1,.1,.25],ftol=3e-6,xtol=3e-6,gtol=3e-6)
  c=float(res.fun@res.fun)
  if c<best[0]:best=(c,res.x,sig)
 c,x,sig=best;_,f0,theta=ev(x,sig,True)
 return dict(chi2=c,frac=x[5],thetaE=theta,tE=np.exp(x[1]),u0=sig*np.exp(x[2]),t0=x[0])
def worker(group):
 select_path(False);sid=group[0]['source_id'];s=F.Search(sid,1.,1.);out=[]
 for q in group:
  truth=q['truth'];frac=q['source_fraction'];x=np.array([q['true_t0'],np.log(q['true_tE']),np.log(abs(q['true_u0'])),q['true_phi'],q['true_piE']]);sign=np.sign(q['true_u0']);theta=q['true_thetaE'];fun=F.MODELS[truth]
  _,_,u=F.track(s.tp,s.e,s.n,x,sign);mag,_=fun(u);f=s.ft+s.fbase*frac*(mag-1)
  ue,un,u=F.track(s.ta,s.ae,s.an,x,sign);maga,sc=fun(u);weight=frac*maga/(1-frac+frac*maga);w=s.wa+theta*sc*(ue*s.s+un*s.c)*weight
  p=solve(s,f,w,'point',q);e=solve(s,f,w,'ellis',q);delta=p['chi2']-e['chi2'];improve=sum(s.null(f,w))-e['chi2']
  out.append(dict(source_id=sid,truth=truth,source_fraction=frac,unblended_delta=q['delta'],unblended_flag=q['ellis_flag'],blend_delta=delta,blend_improvement=improve,blend_flag=bool(delta>=15 and improve>=25),**{f'{name}_{k}':v for name,d in [('point',p),('ellis',e)] for k,v in d.items()}))
 return out
if __name__=='__main__':
 d=pd.read_csv(V/'blend_stress_scores.csv',dtype={'source_id':str});out=[]
 with cf.ProcessPoolExecutor(max_workers=4) as ex:
  for f in cf.as_completed([ex.submit(worker,g.to_dict('records')) for _,g in d.groupby('source_id')]):
   a=f.result();out.extend(a);pd.DataFrame(out).to_csv(V/'blend_aware_scores.csv',index=False);print('BLEND FIT',a[0]['source_id'],[(r['truth'],r['source_fraction'],r['unblended_flag'],r['blend_flag']) for r in a],flush=True)
