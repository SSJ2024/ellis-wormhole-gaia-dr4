"""Development-only full-window template search and real-cadence injection tests.
All classes and channels use identical search bounds and score definitions.
Independent runs use exact scan-angle projection and relative annual parallax.
"""
import numpy as np,pandas as pd,json,math,os
from pathlib import Path
from scipy.optimize import least_squares
from scipy.stats import median_abs_deviation
from prepare import ROOT,matrix
from lens import point,ellis
D=ROOT/'01_data/development';V=ROOT/'03_validation/development'
MODELS={'point':point,'ellis':ellis};DUR=[15,30,60,110,200,350,500]; IMP=[.08,.25,.55,1.,1.5,2.4]
FLOOR_F=.005;FLOOR_A=.15; MAXTH=20.; SEED=141261226

def load(sid):
 path=D/'derived'/sid
 p=pd.read_csv(path/'photometry_transit.csv',dtype={'transit_id':str}).sort_values('g_obs_time');a=pd.read_csv(path/'astrometry_transit.csv',dtype={'transit_id':str}).sort_values('t')
 assert set(p.transit_id)==set(a.transit_id)
 return p,a

def noise_stats(sid):
 p,a=load(sid); ft=p.g_flux.to_numpy(); w=a.w.to_numpy(); X=matrix(a);sf=np.hypot(p.g_flux_error,FLOOR_F*ft).to_numpy();sw=np.hypot(a.sigma,FLOOR_A).to_numpy();f0=np.sum(ft/sf**2)/np.sum(1/sf**2);coef=np.linalg.lstsq(X/sw[:,None],w/sw,rcond=None)[0];fr=(ft-f0)/sf;ar=(w-X@coef)/sw
 return dict(source_id=sid,n=len(p),base_flux=f0,phot_scaled_mad=float(median_abs_deviation(fr,scale='normal')),al_scaled_mad=float(median_abs_deviation(ar,scale='normal')),phot_fractional_mad=float(median_abs_deviation(ft/f0,scale='normal')),al_mad_mas=float(median_abs_deviation(w-X@coef,scale='normal')),base_chi2=float(fr@fr+ar@ar))

def track(t,e,n,params,sign):
 t0,lt,lu,angle,pie=params;te=np.exp(lt);b=sign*np.exp(lu);q=(t-t0)/te
 ue=q*np.cos(angle)-b*np.sin(angle)-pie*e;un=q*np.sin(angle)+b*np.cos(angle)-pie*n
 return ue,un,np.maximum(np.hypot(ue,un),1e-8)

class Search:
 def __init__(self,sid,noise_f,noise_a,drop_transit=None):
  p,a=load(sid)
  if drop_transit is not None:
   p=p[p.transit_id!=drop_transit].copy();a=a[a.transit_id!=drop_transit].copy()
  self.p,self.a=p,a;self.tp=p.g_obs_time.to_numpy();self.ta=a.t.to_numpy();self.ft=p.g_flux.to_numpy();self.wa=a.w.to_numpy();self.sf=np.hypot(p.g_flux_error,FLOOR_F*self.ft).to_numpy()*noise_f;self.sw=np.hypot(a.sigma,FLOOR_A).to_numpy()*noise_a
  self.e=p.p_e.to_numpy();self.n=p.p_n.to_numpy();self.ae=a.p_e.to_numpy();self.an=a.p_n.to_numpy();self.s=a.sin.to_numpy();self.c=a.cos.to_numpy();self.X=matrix(a); self.Xw=self.X/self.sw[:,None];self.U=np.linalg.svd(self.Xw,full_matrices=False)[0];self.lo=np.array([min(self.tp),np.log(10),np.log(.02),-8*np.pi,0.]);self.hi=np.array([max(self.tp),np.log(500),np.log(3.),8*np.pi,1.]);self.fbase=np.sum(self.ft/self.sf**2)/np.sum(1/self.sf**2)
  # all-window grid: spacing no coarser than about 1/3 of crossing time, including endpoints
  self.grid=np.array([(t,np.log(te),np.log(b)) for te in DUR for t in np.linspace(self.lo[0],self.hi[0],int(np.ceil((self.hi[0]-self.lo[0])/max(7,te/3)))+1) for b in IMP]);self.pre={}
  for name,model in MODELS.items():
   t0,lt,lu=self.grid.T;te=np.exp(lt);b=np.exp(lu);qp=(self.tp[None,:]-t0[:,None])/te[:,None];qa=(self.ta[None,:]-t0[:,None])/te[:,None]
   mag,_=model(np.hypot(qp,b[:,None]));A=mag/self.sf;A/=np.linalg.norm(A,axis=1)[:,None]
   _,sc=model(np.hypot(qa,b[:,None]));parts=[]
   for sign in [-1,1]:
    V1=sc*(qa*self.s+sign*b[:,None]*self.c)/self.sw;V2=sc*(qa*self.c-sign*b[:,None]*self.s)/self.sw
    V1-=V1@self.U@self.U.T;V2-=V2@self.U@self.U.T
    m11=np.sum(V1*V1,axis=1);m22=np.sum(V2*V2,axis=1);m12=np.sum(V1*V2,axis=1);det=m11*m22-m12*m12;det=np.maximum(det,1e-20)
    parts.append((sign,V1,V2,m11,m22,m12,det))
   self.pre[name]=(A,parts)
 def pro(self,y): return y-self.U@(self.U.T@y)
 def null(self,f,w):
  x=f/self.sf;g=1/self.sf;r=x-g*(g@x)/(g@g);a=self.pro(w/self.sw);return float(r@r),float(a@a)
 def inject(self,model,params,sign,theta):
  _,_,u=track(self.tp,self.e,self.n,params,sign);mag,_=MODELS[model](u);ue,un,u=track(self.ta,self.ae,self.an,params,sign);_,sc=MODELS[model](u);shift=theta*sc*(ue*self.s+un*self.c)
  # Add predicted SIGNAL to the actual observations (retains residuals, cadence, bad-noise structure).
  return self.ft+self.fbase*(mag-1), self.wa+shift, mag,shift,u
 def fit(self,f,w,model_name,mode,refine_n=3):
  A,parts=self.pre[model_name];model=MODELS[model_name];xf=f/self.sf;ya=self.pro(w/self.sw);nullg,nulla=self.null(f,w);g=xf@xf-(A@xf)**2
  # Project onto both astrometric orientation basis vectors at piE = 0.
  entries=[]
  for sign,B1,B2,m11,m22,m12,det in parts:
   v1=B1@ya;v2=B2@ya;b1=(m22*v1-m12*v2)/det;b2=(m11*v2-m12*v1)/det;theta=np.hypot(b1,b2);rate=np.minimum(1,MAXTH/np.maximum(theta,1e-20));b1*=rate;b2*=rate
   ag=ya@ya-2*(b1*v1+b2*v2)+b1*b1*m11+2*b1*b2*m12+b2*b2*m22;ang=np.arctan2(b2,b1)
   if mode=='g': score=g
   elif mode=='al': score=ag
   else:score=g+ag
   for ix in np.argsort(score)[:40]:entries.append((float(score[ix]),int(ix),sign,float(ang[ix])))
  entries.sort();seeds=[]
  # Pick diverse local starts. Phot-only angles do not use AL data.
  for score,ix,sign,ang in entries:
   t0,lt,lu=self.grid[ix]
   if any(abs(t0-s[1][0])<max(8,np.exp(lt)*.17) and abs(lt-s[1][1])<.35 and sign==s[0] and abs(lu-s[1][2])<.5 for s in seeds):continue
   if mode=='g':ang=[0.,np.pi/2,np.pi,3*np.pi/2][len(seeds)%4]
   seeds.append((sign,np.array([t0,lt,lu,ang,.05])))
   if len(seeds)>=refine_n:break
  # Include the opposite sign for top grid geometry; this also provides a different annual-parallax start.
  s,x=seeds[0];x=x.copy();x[3]+=np.pi/2 if mode=='g' else 0.;seeds.append((-s,x))
  def ev(x,sign,details=False):
   rr=[];f0=np.nan;th=np.nan
   if mode in ('g','joint'):
    _,_,u=track(self.tp,self.e,self.n,x,sign);m,_=model(u);m=m/self.sf;f0=float((m@xf)/(m@m));rr.append(xf-m*f0)
   if mode in ('al','joint'):
    ue,un,u=track(self.ta,self.ae,self.an,x,sign);_,sc=model(u);k=self.pro(sc*(ue*self.s+un*self.c)/self.sw);th=float(np.clip((k@ya)/max(k@k,1e-20),0.,MAXTH));rr.append(ya-th*k)
   rr=np.concatenate(rr)
   return (rr,f0,th) if details else rr
  best=None
  for sign,x0 in seeds:
   x0=np.clip(x0,self.lo+1e-7,self.hi-1e-7);res=least_squares(lambda z:ev(z,sign),x0,bounds=(self.lo,self.hi),max_nfev=100,x_scale=[100,1,1,1,.1],ftol=3e-6,xtol=3e-6,gtol=3e-6)
   c=float(res.fun@res.fun)
   # Always preserve the better rectilinear-grid seed when the local optimization is poor.
   xx=x0.copy();xx[4]=0.;e0=ev(xx,sign);c0=float(e0@e0)
   if c0<c:pars=xx;c=c0;ok=True
   else:pars=res.x;ok=bool(res.success)
   if best is None or c<best[0]:best=(c,sign,pars,ok)
  chi,sign,x,ok=best;_,f0,th=ev(x,sign,True);t0,lt,lu,ang,pie=x
  base=nullg if mode=='g' else nulla if mode=='al' else nullg+nulla
  return dict(chi2=chi,improvement=base-chi,t0=t0,tE=np.exp(lt),u0=sign*np.exp(lu),thetaE=th,piE=pie,phi=ang,success=ok,at_bound=bool(np.any(np.isclose(x,self.lo,atol=1e-5)|np.isclose(x,self.hi,atol=1e-5))))
 def compare(self,f,w,mode):
  p=self.fit(f,w,'point',mode);e=self.fit(f,w,'ellis',mode);r={f'{key}_{k}':v for key,res in [('point',p),('ellis',e)] for k,v in res.items()};r['delta']=p['chi2']-e['chi2'];r['mode']=mode;r['ellis_flag']=bool(r['delta']>=15 and e['improvement']>=25);return r

def geometry(search,sid_index,k,rng):
 # Balanced across duration and angular scale, impact categories rotated; uniform t0 across entire data span.
 ti=(sid_index+k)%3; ai=(sid_index+2*k+k//3)%3;ui=(2*sid_index+k+k//3)%3
 te=[30.,100.,300.][ti];th=[.5,2.,5.][ai];b=[.25,.75,1.3][ui];t0=rng.uniform(search.lo[0],search.hi[0]);phi=rng.uniform(-np.pi,np.pi);pie=rng.uniform(.01,.15);sign=int(rng.choice([-1,1]));return np.array([t0,np.log(te),np.log(b),phi,pie]),sign,th

def analyze(job):
 sid,kind,index,nf,na,rep,modes=job; rng=np.random.default_rng(SEED+index); search=Search(sid,nf,na);out=[]
 # Real observations are untouched in the null/variable/known lens stress test.
 for mode in modes:
  r=search.compare(search.ft,search.wa,mode);out.append(dict(source_id=sid,truth=kind,trial='observed',**r))
 if kind=='stable':
  for k in range(rep):
   x,sign,th=geometry(search,index,k,rng)
   for truth in ['point','ellis']:
    f,w,mag,shift,u=search.inject(truth,x,sign,th)
    n_dips=int(np.sum(mag<.99));n_peak=int(np.sum(np.abs(search.tp-x[0])<np.exp(x[1])));n_both_dips=bool(np.any((mag<.99)&(search.tp<x[0])) and np.any((mag<.99)&(search.tp>x[0])))
    rec=dict(source_id=sid,truth=truth,trial=str(k),true_t0=x[0],true_tE=np.exp(x[1]),true_u0=sign*np.exp(x[2]),true_thetaE=th,true_piE=x[4],true_phi=x[3],dips_below_1pct=n_dips,both_dips_sampled=n_both_dips,peak_visits=n_peak,peak_sampled_mag=float(mag.max()),min_sampled_mag=float(mag.min()),max_sampled_al_shift=float(np.max(np.abs(shift))))
    # Preserve injected time series on disk for independent audit, separate from scores.
    inj=V/'injections';inj.mkdir(exist_ok=True);pd.DataFrame({'transit_id':search.p.transit_id,'time':search.tp,'flux':f,'flux_error':search.sf,'magnification':mag}).to_csv(inj/f'{sid}_{k}_{truth}_phot.csv',index=False);pd.DataFrame({'transit_id':search.a.transit_id,'time':search.ta,'al':w,'al_error':search.sw,'al_shift':shift}).to_csv(inj/f'{sid}_{k}_{truth}_ast.csv',index=False)
    for mode in modes:out.append(dict(rec,**search.compare(f,w,mode)))
 return out

def main():
 import argparse,concurrent.futures
 ap=argparse.ArgumentParser();ap.add_argument('--rep',type=int,default=3);ap.add_argument('--workers',type=int,default=6);ap.add_argument('--modes',nargs='+',default=['g','al','joint']);ap.add_argument('--tag',default='dev');ap.add_argument('--limit-stable',type=int,default=100);args=ap.parse_args()
 sample=pd.read_csv(D/'sample.csv',dtype={'source_id':str});ing=pd.read_csv(D/'ingest_summary.csv',dtype={'source_id':str});s=sample.merge(ing,on='source_id');s=s[s.status=='ok'].copy();s=s[~s['class'].eq('stable')|s['class'].eq('stable').cumsum().le(args.limit_stable)]
 noise=pd.DataFrame([noise_stats(sid) for sid in s.source_id]);noise=noise.merge(s[['source_id','class','field']],on='source_id');noise.to_csv(V/'noise_calibration.csv',index=False)
 cal=noise[noise['class']=='stable'];nf=max(1.,float(cal.phot_scaled_mad.median())) if len(cal) else 1.;na=max(1.,float(cal.al_scaled_mad.median())) if len(cal) else 1.;print('NOISE',nf,na,'sample',s.groupby('class').size().to_dict(),flush=True)
 settings=dict(seed=SEED,flux_floor=FLOOR_F,al_floor=FLOOR_A,phot_scale=nf,ast_scale=na,grid_durations=DUR,grid_impacts=IMP,modes=args.modes,rep=args.rep,geometry_schedule="9-placement extension cycles duration and angular-scale combinations; first 3 are unchanged for an unchanged source index; source index fixed by original sample CSV",delta_threshold=15,baseline_improvement_threshold=25,theta_max=MAXTH,development_only=True);(V/f'{args.tag}_settings.json').write_text(json.dumps(settings,indent=2))
 jobs=[(r.source_id,r['class'],i,nf,na,args.rep,args.modes) for i,r in s.iterrows()];out=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
  fut={ex.submit(analyze,x):x for x in jobs}
  for f in concurrent.futures.as_completed(fut):
   job=fut[f]
   try:res=f.result();out.extend(res);print('fit',job[0],job[1],len(res),flush=True)
   except Exception as e:print('ERROR',job[0],repr(e),flush=True)
   pd.DataFrame(out).to_csv(V/f'{args.tag}_scores.csv',index=False)
if __name__=='__main__':main()
