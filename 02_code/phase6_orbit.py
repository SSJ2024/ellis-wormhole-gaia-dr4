"""Development-only conventional periodic photometry + photocentre orbit competitor."""
import numpy as np,pandas as pd,concurrent.futures as cf
from scipy.optimize import minimize_scalar
import dev_fit as F
from holdout_fit import select_path
ROOT=F.ROOT;V=ROOT/'03_validation/phase6'
class Orbit:
 def __init__(self,s):
  self.s=s;self.tref=min(s.tp.min(),s.ta.min());self.span=max(s.tp.max(),s.ta.max())-self.tref
  self.grid=np.linspace(1/2000,1/5,int(np.ceil((1/5-1/2000)*5*self.span))+1)
 def fit(self,f,w):
  s=self.s;xf=f/s.sf;ya=s.pro(w/s.sw);tp=s.tp-self.tref;ta=s.ta-self.tref
  def ev(freq,details=False):
   cp=np.cos(2*np.pi*freq*tp);sp=np.sin(2*np.pi*freq*tp);G=np.column_stack([np.ones_like(cp),cp,sp])/s.sf[:,None]
   gc=np.linalg.lstsq(G,xf,rcond=None)[0];gr=xf-G@gc
   c=np.cos(2*np.pi*freq*ta);d=np.sin(2*np.pi*freq*ta)
   B=np.column_stack([c*s.s,d*s.s,c*s.c,d*s.c])/s.sw[:,None];Bp=B-s.U@(s.U.T@B)
   ac=np.linalg.lstsq(Bp,ya,rcond=None)[0];ar=ya-Bp@ac
   z=float(gr@gr+ar@ar)
   return (z,gc,ac,float(gr@gr),float(ar@ar)) if details else z
  chi=np.array([ev(x) for x in self.grid]);i=int(np.argmin(chi));best=(float(chi[i]),float(self.grid[i]))
  for j in np.argsort(chi)[:8]:
   lo=self.grid[max(j-1,0)];hi=self.grid[min(j+1,len(chi)-1)]
   z=minimize_scalar(ev,bounds=(lo,hi),method='bounded',options={'xatol':1e-10})
   if z.fun<best[0]:best=(float(z.fun),float(z.x))
  c,g,a,cg,ca=ev(best[1],True);amp=np.linalg.svd(np.array([[a[0],a[1]],[a[2],a[3]]]),compute_uv=False)[0]
  return dict(orbit_chi2=c,orbit_period_days=1/best[1],orbit_max_projected_amp_mas=float(amp),orbit_flux_fractional_amp=float(np.hypot(g[1],g[2])/max(abs(g[0]),1e-20)),orbit_g_chi2=cg,orbit_al_chi2=ca)
def worker(job):
 sid,rows=job;select_path(False);s=F.Search(sid,1.,1.);O=Orbit(s);out=[]
 for r in rows:
  stem=V/'injections'/f"{sid}_{r['trial']}_{r['truth']}";p=pd.read_csv(str(stem)+'_phot.csv',dtype={'transit_id':str});a=pd.read_csv(str(stem)+'_ast.csv',dtype={'transit_id':str})
  assert p.transit_id.tolist()==s.p.transit_id.tolist() and a.transit_id.tolist()==s.a.transit_id.tolist()
  z=O.fit(p.flux.to_numpy(),a.al.to_numpy())
  row=dict(source_id=sid,trial=r['trial'],truth=r['truth'],**z)
  for name in ['old','wide']:
   gap=z['orbit_chi2']-r[name+'_ellis_chi2'];row[name+'_orbit_gap']=gap;row[name+'_after_orbit']=bool(r[name+'_final_flag'] and gap>=15)
  out.append(row)
 return out
if __name__=='__main__':
 d=pd.read_csv(V/'development_scores.csv',dtype={'source_id':str,'trial':str});assert len(d)==120
 a=d[d.old_final_flag|d.wide_final_flag];out=[]
 with cf.ProcessPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(worker,(sid,g.to_dict('records'))) for sid,g in a.groupby('source_id')]):
   r=fut.result();out.extend(r);print('ORBIT VETO',r[0]['source_id'],[(z['truth'],z['old_after_orbit'],z['wide_after_orbit']) for z in r],flush=True)
 pd.DataFrame(out).to_csv(V/'orbit_competitor.csv',index=False)
