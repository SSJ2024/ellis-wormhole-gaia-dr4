"""Exploratory competing dimming models; no use of new-field validation data."""
import numpy as np,pandas as pd,concurrent.futures as cf
from scipy.optimize import least_squares
from scipy.signal import lombscargle
import dev_fit as F
from holdout_fit import select_path
ROOT=F.ROOT;V=ROOT/'03_validation/holdout'
# A proposed third hypothesis: constant astrometry plus non-lensing single, paired or repeating flux dips.
# For development, an Ellis flag must also beat the best of these by >=15 in joint chi2.
def templates(t,kind,par):
 if kind=='single':
  t0,ls=par;sig=np.exp(ls);return np.exp(-.5*((t-t0)/sig)**2)
 if kind=='pair':
  t0,ls,ld=par;sig=np.exp(ls);sep=np.exp(ld);return np.exp(-.5*((t-t0+sep)/sig)**2)+np.exp(-.5*((t-t0-sep)/sig)**2)
 t0,lp,lw=par;per=np.exp(lp);width=np.exp(lw);phase=(t-t0)/per;phase=(phase+.5)%1-.5;secondary=(phase%1)-.5
 return np.exp(-.5*(phase/width)**2)+.5*np.exp(-.5*(secondary/width)**2)

class Dips:
 def __init__(self,s):
  self.s=s;self.t=s.tp;self.w=1/s.sf**2;self.W=self.w.sum()
  t=self.t;dt=t.max()-t.min();self.span=dt
  self.gs=np.array([(c,np.log(sig)) for sig in [3.,8.,15.,30.,60.,120.] for c in np.linspace(t.min(),t.max(),int(np.ceil(dt/max(5,sig/2)))+1)])
  self.gp=np.array([(c,np.log(sig),np.log(sep)) for sig in [5.,12.,25.,50.] for sep in [15.,40.,90.,180.] for c in np.linspace(t.min(),t.max(),int(np.ceil(dt/max(10,sig)))+1)])
  self.sing=np.exp(-.5*((t[None,:]-self.gs[:,0,None])/np.exp(self.gs[:,1,None]))**2)
  self.pair=np.exp(-.5*((t[None,:]-self.gp[:,0,None]+np.exp(self.gp[:,2,None]))/np.exp(self.gp[:,1,None]))**2)+np.exp(-.5*((t[None,:]-self.gp[:,0,None]-np.exp(self.gp[:,2,None]))/np.exp(self.gp[:,1,None]))**2)
 def assess(self,T,f):
  # fit nonnegative dimming amplitude; unconstrained positive baseline. Clip to a conservative bound.
  mu=T@self.w/self.W;mf=self.w@f/self.W
  if T.ndim==1:
   C=T-mu;d=np.clip(-((C*self.w)@(f-mf))/max((C*C)@self.w,1e-20),0,.95*mf);return (f-(mf+d*mu-d*T))/self.s.sf
  C=T-mu[:,None];num=-C@(self.w*(f-mf));den=(C*C)@self.w;d=np.clip(num/np.maximum(den,1e-20),0,.95*mf);res=(f-mf)+d[:,None]*C;return (res*res)@self.w
 def fit(self,f,w):
  t=self.t;best={};lo_t=t.min();hi_t=t.max();span=self.span
  for kind,T,grid,lo,hi in [('single',self.sing,self.gs,[lo_t,np.log(1.)],[hi_t,np.log(250.)]),('pair',self.pair,self.gp,[lo_t,np.log(1.),np.log(2.)],[hi_t,np.log(250.),np.log(500.)])]:
   scores=self.assess(T,f);k=np.argmin(scores);best[kind]=float(scores[k])
   for index in np.argsort(scores)[:4]:
    q=least_squares(lambda par:self.assess(templates(t,kind,par),f),grid[index],bounds=(lo,hi),max_nfev=80,x_scale='jac')
    best[kind]=min(best[kind],float(q.fun@q.fun))
  # Frequency search anchored at the 3 faintest measurements, with 0.05 phase width at grid and local refinement.
  # Approximate grid: 1–200 d, phase width 0.025/0.05, frequency step 0.035/span.
  freq=np.arange(.005,1+1e-9,.035/span);anchors=t[np.argsort(f/self.s.fbase)[:3]];entries=[]
  for anchor in anchors:
   for i in range(0,len(freq),1024):
    fr=freq[i:i+1024];p=(t[None,:]-anchor)*fr[:,None];p=(p+.5)%1-.5;ps=(p%1)-.5
    for width in [.025,.05]:
     T=np.exp(-.5*(p/width)**2)+.5*np.exp(-.5*(ps/width)**2);z=self.assess(T,f)
     for ix in np.argsort(z)[:2]:entries.append((float(z[ix]),anchor,np.log(1/fr[ix]),np.log(width)))
  entries.sort(key=lambda x:x[0]);best['periodic']=entries[0][0]
  for zz,c,lp,lw in entries[:8]:
   per=np.exp(lp);dt=per*.12
   q=least_squares(lambda par:self.assess(templates(t,'periodic',par),f),[c,lp,lw],bounds=([c-dt,max(np.log(.8),lp-.005),np.log(.01)],[c+dt,min(np.log(250),lp+.005),np.log(.15)]),max_nfev=70,x_scale='jac')
   best['periodic']=min(best['periodic'],float(q.fun@q.fun))
  _,nulla=self.s.null(f,w);best={k:v+nulla for k,v in best.items()};name=min(best,key=best.get)
  return name,best
def worker(job):
 sid,group=job;select_path(False);s=F.Search(sid,1.,1.);D=Dips(s);out=[]
 for row in group:
  kind=row['truth']
  if kind=='ellis':
   trial=str(row['trial']);p=pd.read_csv(ROOT/'03_validation/development/injections'/f'{sid}_{trial}_ellis_phot.csv',dtype={'transit_id':str}).set_index('transit_id');a=pd.read_csv(ROOT/'03_validation/development/injections'/f'{sid}_{trial}_ellis_ast.csv',dtype={'transit_id':str}).set_index('transit_id');f=p.loc[s.p.transit_id,'flux'].to_numpy();w=a.loc[s.a.transit_id,'al'].to_numpy()
  else:
   t=s.tp;t0=row['injected_time'];depth=row['depth'];dur=row['duration'];per=row['period']
   if kind=='periodic_eclipses':
    phase=((t-t0)/per+.5)%1-.5;secondary=(phase%1)-.5;curve=-depth*np.exp(-.5*(phase/.035)**2)-.5*depth*np.exp(-.5*(secondary/.04)**2)
   elif kind=='single_dip':curve=-depth*np.exp(-.5*((t-t0)/dur)**2)
   else:curve=-depth*(np.exp(-.5*((t-t0-dur*1.7)/(dur*.55))**2)+np.exp(-.5*((t-t0+dur*1.7)/(dur*.55))**2))
   f=s.ft+s.fbase*curve;w=s.wa
  name,best=D.fit(f,w);gap=best[name]-row['ellis_chi2']
  out.append(dict(source_id=sid,truth=kind,trial=row.get('trial','synthetic'),ellis_chi2=row['ellis_chi2'],best_dip_model=name,dip_chi2=best[name],dip_minus_ellis=gap,passes_dip_veto=bool(gap>=15),**{k+'_chi2':v for k,v in best.items()}))
 return out
if __name__=='__main__':
 r=pd.read_csv(ROOT/'03_validation/development/dev_scores.csv',dtype={'source_id':str,'trial':str});rob=pd.read_csv(ROOT/'03_validation/development/injection_leave_one_out.csv',dtype={'source_id':str,'trial':str});r=r[(r.truth=='ellis')&(r['mode']=='joint')].merge(rob[['source_id','trial','refit_flag']],on=['source_id','trial']);r=r[r.refit_flag]
 c=pd.read_csv(V/'synthetic_confound_scores.csv',dtype={'source_id':str});c=c[c.robust_flag].copy();c['trial']='synthetic'
 d=pd.concat([r,c],ignore_index=True);out=[]
 with cf.ProcessPoolExecutor(max_workers=6) as ex:
  for fut in cf.as_completed([ex.submit(worker,(sid,g.to_dict('records'))) for sid,g in d.groupby('source_id')]):
   a=fut.result();out.extend(a);pd.DataFrame(out).to_csv(V/'dip_veto_scores.csv',index=False);print('VETO',a[0]['source_id'],len(a),sum(x['passes_dip_veto'] for x in a),flush=True)
