"""Predeclared fresh development paired injections plus three non-lens confounds."""
import argparse,concurrent.futures as cf,hashlib,json,time
import numpy as np,pandas as pd
import dev_fit as F
from finite_source import disk
from holdout_fit import select_path,robust
from dip_veto import Dips
from phase4_physics import theta_mas,MAS,PC,RSUN
from phase6_wide import Wide,wide_robust
ROOT=F.ROOT;V=ROOT/'03_validation/phase6';SEED=621261226
def draw_until(rng,fn,lo,hi):
 while True:
  z=fn()
  if lo<=z<=hi:return z
def make_draws():
 select_path(False);b=pd.read_csv(ROOT/'01_data/development/sample.csv',dtype={'source_id':str});b=b[b['class']=='stable'].sort_values('source_id');assert len(b)==8
 draws=[];nuis=[]
 for i,row in enumerate(b.itertuples(index=False)):
  sid=row.source_id;p,a=F.load(sid);rng=np.random.default_rng(SEED+i)
  for k in [4,5,6]:
   for rep in range(2):
    radius=10**rng.uniform(k,k+1);ds=draw_until(rng,lambda:rng.gamma(3,2),.5,12);x=draw_until(rng,lambda:rng.beta(2,2),.1,.9);dl=ds*x
    v=draw_until(rng,lambda:rng.rayleigh(100),10,400);giant=rng.random()<.25;rr=10**rng.uniform(*np.log10([3,30] if giant else [.6,2]))
    th=theta_mas(radius,dl,ds);te=th*MAS*dl*1000*PC/(v*1000*86400);pi=(1/dl-1/ds)/th;rho=rr*RSUN/(ds*1000*PC)/(th*MAS);t0=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max())
    draws.append(dict(source_id=sid,field=row.field,trial=f'{k}_{rep}',log10_radius_lower=k,radius_km=radius,Ds_kpc=ds,Dl_kpc=dl,speed_kms=v,stellar_radius_rsun=rr,rho=rho,source_fraction=rng.uniform(.35,1),true_t0=t0,true_tE=te,true_thetaE=th,true_piE=pi,true_u0=rng.choice([-1,1])*rng.uniform(.05,2),true_phi=rng.uniform(-np.pi,np.pi),old_in_bounds=10<=te<=500 and pi<=1 and th<=20,wide_in_bounds=5<=te<=1000 and pi<=3 and th<=40))
  for kind in ['orbit','variable_blend','dips_jitter']:
   nuis.append(dict(source_id=sid,field=row.field,trial=kind,truth=kind,period=10**rng.uniform(np.log10(20),np.log10(1200)),phase=rng.uniform(-np.pi,np.pi),orientation=rng.uniform(-np.pi,np.pi),cos_inclination=rng.uniform(-1,1),orbit_amp_mas=rng.uniform(.3,6),blend_frac=rng.uniform(.4,.8),variation=rng.uniform(.03,.25),separation_mas=rng.uniform(5,40),t0=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),depth=rng.uniform(.025,.12),duration=rng.uniform(12,80),jitter_mas=rng.uniform(.2,3),corr_days=rng.uniform(20,150),jitter_seed=int(rng.integers(1,2**31))))
 return pd.DataFrame(draws),pd.DataFrame(nuis)
def nuisance(s,r):
 t=s.tp;ta=s.ta;ori=r['orientation'];kind=r['truth'];ang=lambda t:2*np.pi*(t-t.min())/r['period']+r['phase']
 if kind=='orbit':
  q=ang(ta);e=r['orbit_amp_mas']*(np.cos(q)*np.cos(ori)-r['cos_inclination']*np.sin(q)*np.sin(ori));n=r['orbit_amp_mas']*(np.cos(q)*np.sin(ori)+r['cos_inclination']*np.sin(q)*np.cos(ori));ratio=np.ones_like(t);shift=e*s.s+n*s.c
 elif kind=='variable_blend':
  # Fixed unresolved separation; source flux modulation moves the photocentre.
  frac=r['blend_frac'];ratio=1+frac*r['variation']*np.sin(ang(t));amp=1+frac*r['variation']*np.sin(ang(ta));offset=(frac*(1+r['variation']*np.sin(ang(ta)))/amp-frac)*r['separation_mas'];shift=offset*(np.cos(ori)*s.s+np.sin(ori)*s.c)
 else:
  dur=r['duration'];t0=r['t0'];ratio=1-r['depth']*(np.exp(-.5*((t-t0-1.7*dur)/(.55*dur))**2)+np.exp(-.5*((t-t0+1.7*dur)/(.55*dur))**2))
  K=np.exp(-np.abs(ta[:,None]-ta[None,:])/r['corr_days'])+np.eye(len(ta))*1e-9;z=np.random.default_rng(r['jitter_seed']).standard_normal((len(ta),2));nn=np.linalg.cholesky(K)@z*r['jitter_mas'];shift=nn[:,0]*s.s+nn[:,1]*s.c
 return ratio,shift
def run(job):
 sid,rows,nuis=job;select_path(False);s=F.Search(sid,1.,1.);W=Wide(s);D=Dips(s);out=[]
 def score(rec,ratio,shift):
  truth=rec['truth'];stem=V/'injections'/f"{sid}_{rec['trial']}_{truth}";f=s.ft+s.fbase*(ratio-1);w=s.wa+shift
  assert np.isfinite(ratio).all() and (ratio>0).all() and np.isfinite(shift).all()
  pd.DataFrame(dict(transit_id=s.p.transit_id,time=s.tp,flux=f,error=s.sf,ratio=ratio)).to_csv(str(stem)+'_phot.csv',index=False);pd.DataFrame(dict(transit_id=s.a.transit_id,time=s.ta,al=w,error=s.sw,shift=shift)).to_csv(str(stem)+'_ast.csv',index=False)
  start=time.monotonic();q=s.compare(f,w,'joint');r=robust(s,sid,f,w,q,'joint');old_time=time.monotonic()-start
  start=time.monotonic();a=W.compare(f,w,q);b=wide_robust(s,sid,f,w,a);new_time=time.monotonic()-start
  dip=np.nan;best=''
  if r['robust_flag'] or b['robust_flag']:
   best,scores=D.fit(f,w);dip=scores[best]
  old=dict(**q,**r,final_flag=bool(r['robust_flag'] and dip-q['ellis_chi2']>=15),dip_minus_ellis=dip-q['ellis_chi2'])
  wide=dict(**a,**b,final_flag=bool(b['robust_flag'] and dip-a['ellis_chi2']>=15),dip_minus_ellis=dip-a['ellis_chi2'])
  result=dict(**rec,min_ratio=float(ratio.min()),max_shift=float(np.max(abs(shift))),dip_model=best,old_seconds=old_time,wide_additional_seconds=new_time,**{'old_'+k:v for k,v in old.items()},**{'wide_'+k:v for k,v in wide.items()})
  out.append(result)
 for rec in rows:
  x=np.array([rec['true_t0'],np.log(rec['true_tE']),np.log(abs(rec['true_u0'])),rec['true_phi'],rec['true_piE']]);sg=np.sign(rec['true_u0']);frac=rec['source_fraction'];theta=rec['true_thetaE'];rho=rec['rho']
  _,_,up=F.track(s.tp,s.e,s.n,x,sg);ue,un,ua=F.track(s.ta,s.ae,s.an,x,sg)
  for truth,m in F.MODELS.items():
   mag,_=disk(up,rho,m);ma,coef=disk(ua,rho,m);ratio=1+frac*(mag-1);weight=frac*ma/(1-frac+frac*ma);sh=theta*coef*(ue*s.s+un*s.c)*weight
   score(dict(**rec,truth=truth),ratio,sh)
 for r in nuis:
  ratio,shift=nuisance(s,r);score(r,ratio,shift)
 return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4);args=ap.parse_args();d,n=make_draws()
 for df,file in [(d,'draws.csv'),(n,'nuisance_draws.csv')]:
  p=V/file
  if p.exists():pd.testing.assert_frame_equal(df,pd.read_csv(p,dtype={'source_id':str}),check_exact=False,rtol=1e-12,atol=1e-12)
  else:df.to_csv(p,index=False)
 assert len(d)==48 and len(n)==24
 (V/'injections').mkdir(exist_ok=True);res=V/'development_scores.csv';out=[]
 if res.exists():out=pd.read_csv(res,dtype={'source_id':str,'trial':str}).to_dict('records')
 done={r['source_id'] for r in out};assert all(sum(r['source_id']==sid for r in out)==15 for sid in done)
 with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
  futures=[ex.submit(run,(sid,g.to_dict('records'),n[n.source_id==sid].to_dict('records'))) for sid,g in d.groupby('source_id') if sid not in done]
  for fut in cf.as_completed(futures):
   r=fut.result();out.extend(r);tmp=res.with_suffix('.tmp');pd.DataFrame(out).to_csv(tmp,index=False);tmp.replace(res);print('P6 DEVELOP',len(out),r[0]['source_id'],[(x['truth'],x['old_final_flag'],x['wide_final_flag']) for x in r],flush=True)
 assert len(out)==120
