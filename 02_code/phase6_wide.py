"""Development-only wide bound and blend-aware joint fitter; preserves original exact solution."""
import numpy as np
from scipy.optimize import least_squares
import dev_fit as F
from holdout_fit import evidence
DUR=[7,15,30,60,110,200,350,500,750,1000];THMAX=40.
class Wide:
 def __init__(self,s):
  self.s=s;self.lo=np.r_[s.lo,.2];self.hi=np.r_[s.hi,1.]
  self.lo[1]=np.log(5);self.hi[1]=np.log(1000);self.hi[4]=3.
  self.grid=np.array([(t,np.log(te),np.log(b)) for te in DUR for t in np.linspace(s.lo[0],s.hi[0],int(np.ceil((s.hi[0]-s.lo[0])/max(3 if te<15 else 7,te/3)))+1) for b in F.IMP])
  t0,lt,lu=self.grid.T;te=np.exp(lt);b=np.exp(lu);qp=(s.tp[None,:]-t0[:,None])/te[:,None];qa=(s.ta[None,:]-t0[:,None])/te[:,None];self.pre={}
  for name,model in F.MODELS.items():
   mp,_=model(np.hypot(qp,b[:,None]));ma,sc=model(np.hypot(qa,b[:,None]));res=[]
   for frac in [1.,.5]:
    A=(1+frac*(mp-1))/s.sf;A/=np.linalg.norm(A,axis=1)[:,None]
    weight=frac*ma/(1-frac+frac*ma);parts=[]
    for sign in [-1,1]:
     V1=sc*(qa*s.s+sign*b[:,None]*s.c)*weight/s.sw;V2=sc*(qa*s.c-sign*b[:,None]*s.s)*weight/s.sw
     V1-=V1@s.U@s.U.T;V2-=V2@s.U@s.U.T
     m11=np.sum(V1*V1,axis=1);m22=np.sum(V2*V2,axis=1);m12=np.sum(V1*V2,axis=1);det=np.maximum(m11*m22-m12*m12,1e-20)
     parts.append((sign,V1,V2,m11,m22,m12,det))
    res.append((frac,A,parts))
   self.pre[name]=res
 def fit(self,f,w,name,old):
  s=self.s;model=F.MODELS[name];xf=f/s.sf;ya=s.pro(w/s.sw);ent=[]
  for frac,A,parts in self.pre[name]:
   g=xf@xf-(A@xf)**2
   for sign,B1,B2,m11,m22,m12,det in parts:
    v1=B1@ya;v2=B2@ya;b1=(m22*v1-m12*v2)/det;b2=(m11*v2-m12*v1)/det
    theta=np.hypot(b1,b2);rate=np.minimum(1,THMAX/np.maximum(theta,1e-20));b1*=rate;b2*=rate
    score=g+ya@ya-2*(b1*v1+b2*v2)+b1*b1*m11+2*b1*b2*m12
    score+=b2*b2*m22;ang=np.arctan2(b2,b1)
    for ix in np.argsort(score)[:60]:ent.append((float(score[ix]),ix,sign,float(ang[ix]),frac))
  ent.sort();seeds=[]
  for _,ix,sg,ang,fra in ent:
   t0,lt,lu=self.grid[ix]
   if any(abs(t0-x[0])<max(6,np.exp(lt)*.17) and abs(lt-x[1])<.35 and sg==sign and abs(lu-x[2])<.5 for sign,x in seeds):continue
   seeds.append((sg,np.array([t0,lt,lu,ang,.05,fra])))
   if len(seeds)>=3:break
  sg,x=seeds[0];seeds.append((-sg,x.copy()))
  sg=np.sign(old[name+'_u0']);base=np.array([old[name+'_t0'],np.log(old[name+'_tE']),np.log(abs(old[name+'_u0'])),old[name+'_phi'],old[name+'_piE'],1.])
  def calc(par,sign,details=False):
   x=par[:5];frac=par[5];_,_,u=F.track(s.tp,s.e,s.n,x,sign);mag,_=model(u);m=(1+frac*(mag-1))/s.sf;f0=(m@xf)/(m@m)
   ue,un,u=F.track(s.ta,s.ae,s.an,x,sign);ma,sc=model(u);weight=frac*ma/(1-frac+frac*ma)
   v=sc*(ue*s.s+un*s.c)*weight/s.sw;k=s.pro(v);theta=np.clip((k@ya)/max(k@k,1e-20),0,THMAX)
   rr=np.r_[xf-m*f0,ya-k*theta]
   return (rr,f0,theta) if details else rr
  q=calc(base,sg);chi=q@q
  assert chi<=old[name+'_chi2']+max(1e-4,abs(chi)*1e-8),(chi,old[name+'_chi2'])
  best=(float(chi),sg,base,True)
  for frac in [.5,.95]:
   xx=base.copy();xx[-1]=frac;seeds.append((sg,xx))
  for sign,x0 in seeds:
   xx=np.clip(x0,self.lo+1e-7,self.hi-1e-7)
   for init in (xx,):
    q=calc(init,sign);c=float(q@q)
    if c<best[0]:best=(c,sign,init.copy(),True)
    res=least_squares(lambda z:calc(z,sign),init,bounds=(self.lo,self.hi),max_nfev=120,x_scale=[100,1,1,1,.3,.3],ftol=3e-6,xtol=3e-6,gtol=3e-6)
    c=float(res.fun@res.fun)
    if c<best[0]:best=(c,sign,res.x.copy(),bool(res.success))
  c,sign,x,ok=best;_,f0,th=calc(x,sign,True)
  return dict(chi2=c,improvement=sum(s.null(f,w))-c,t0=x[0],tE=np.exp(x[1]),u0=sign*np.exp(x[2]),phi=x[3],piE=x[4],frac=x[5],thetaE=th,base_flux=f0,success=ok,at_bound=bool(np.any(np.isclose(x[:5],self.lo[:5],atol=1e-5)|np.isclose(x[:5],self.hi[:5],atol=1e-5)) or th>THMAX-1e-5))
 def compare(self,f,w,old):
  p=self.fit(f,w,'point',old);e=self.fit(f,w,'ellis',old);out={f'{k}_{key}':v for k,r in [('point',p),('ellis',e)] for key,v in r.items()}
  out['delta']=p['chi2']-e['chi2'];out['ellis_flag']=bool(out['delta']>=15 and e['improvement']>=25);return out
def wide_evidence(s,f,w,q):
 import pandas as pd
 parts={}
 for name,m in F.MODELS.items():
  x=np.array([q[name+'_t0'],np.log(q[name+'_tE']),np.log(abs(q[name+'_u0'])),q[name+'_phi'],q[name+'_piE']]);sgn=np.sign(q[name+'_u0']);frac=q[name+'_frac']
  _,_,u=F.track(s.tp,s.e,s.n,x,sgn);mag,_=m(u);ff=q[name+'_base_flux']*(1+frac*(mag-1))
  ue,un,u=F.track(s.ta,s.ae,s.an,x,sgn);maga,sc=m(u);weight=frac*maga/(1-frac+frac*maga)
  shift=q[name+'_thetaE']*sc*(ue*s.s+un*s.c)*weight
  coeff=np.linalg.lstsq(s.Xw,(w-shift)/s.sw,rcond=None)[0];ww=s.X@coeff+shift
  r=pd.DataFrame({'transit_id':s.p.transit_id,'g':((f-ff)/s.sf)**2}).merge(pd.DataFrame({'transit_id':s.a.transit_id,'al':((w-ww)/s.sw)**2}),on='transit_id',validate='one_to_one')
  assert abs((r.g+r.al).sum()-q[name+'_chi2'])<max(1e-4,abs(q[name+'_chi2'])*1e-8)
  parts[name]=r
 t=parts['point'].merge(parts['ellis'],on='transit_id',suffixes=('_p','_e'),validate='one_to_one');t['gap']=t.g_p+t.al_p-t.g_e-t.al_e
 assert abs(t.gap.sum()-q['delta'])<max(1e-4,abs(q['delta'])*1e-8)
 return t
def wide_robust(s,sid,f,w,q):
 import pandas as pd
 r=dict(robust_flag=False,drop_transit='',refit_delta=np.nan,refit_improvement=np.nan)
 if not q['ellis_flag']:return r
 t=wide_evidence(s,f,w,q);drop=str(t.loc[t.gap.idxmax(),'transit_id']);ss=F.Search(sid,1.,1.,drop_transit=drop)
 f1=pd.Series(f,index=s.p.transit_id).loc[ss.p.transit_id].to_numpy();w1=pd.Series(w,index=s.a.transit_id).loc[ss.a.transit_id].to_numpy()
 b=ss.compare(f1,w1,'joint');a=Wide(ss).compare(f1,w1,b);r.update(robust_flag=bool(a['ellis_flag']),drop_transit=drop,refit_delta=a['delta'],refit_improvement=a['ellis_improvement'])
 return r
