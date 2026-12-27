"""Transfer the frozen wide plus orbital development rule to fresh simulated placements."""
import time,json,hashlib,concurrent.futures as cf
import numpy as np,pandas as pd
import dev_fit as F
import phase6_develop as DEV
import phase6_orbit as ORB
from holdout_fit import select_path
from phase4_physics import theta_mas,MAS,PC,RSUN
ROOT=F.ROOT;V=ROOT/'03_validation/phase6/transfer';SEED=626261226
def make():
 select_path(True);b=pd.read_csv(ROOT/'03_validation/phase5/prior_88.csv',dtype={'source_id':str});b=b[(b.field=='F1')&(b['class']=='stable')].sort_values('random_index');assert len(b)==30
 par=pd.read_csv(ROOT/'03_validation/phase5/distance_anchored/parallax_audit.csv',dtype={'source_id':str});dist=par[par.eligible].set_index('source_id').inverse_parallax_distance_kpc.to_dict()
 draws=[];ns=[]
 for i,row in enumerate(b.itertuples(index=False)):
  sid=row.source_id;p,a=F.load(sid);r=np.random.default_rng(SEED+i);draw_until=DEV.draw_until
  for k in [5,6]:
   radius=10**r.uniform(k,k+1);ds=dist[sid] if sid in dist else draw_until(r,lambda:r.gamma(3,2),.5,12);frac=draw_until(r,lambda:r.beta(2,2),.1,.9);dl=ds*frac
   speed=draw_until(r,lambda:r.rayleigh(100),10,400);giant=r.random()<.25;rr=10**r.uniform(*np.log10([3,30] if giant else [.6,2]))
   th=theta_mas(radius,dl,ds);te=th*MAS*dl*1000*PC/(speed*1000*86400);pi=(1/dl-1/ds)/th;rho=rr*RSUN/(ds*1000*PC)/(th*MAS)
   draws.append(dict(source_id=sid,field=row.field,trial=f'{k}_0',log10_radius_lower=k,radius_km=radius,Ds_kpc=ds,distance_anchored=sid in dist,Dl_kpc=dl,speed_kms=speed,stellar_radius_rsun=rr,rho=rho,source_fraction=r.uniform(.35,1),true_t0=r.uniform(p.g_obs_time.min(),p.g_obs_time.max()),true_tE=te,true_thetaE=th,true_piE=pi,true_u0=r.choice([-1,1])*r.uniform(.05,2),true_phi=r.uniform(-np.pi,np.pi),old_in_bounds=10<=te<=500 and pi<=1 and th<=20,wide_in_bounds=5<=te<=1000 and pi<=3 and th<=40))
  for kind in ['eccentric_orbit','harmonic_blend']:
   ns.append(dict(source_id=sid,field=row.field,trial=kind,truth=kind,period=10**r.uniform(np.log10(20),np.log10(1200)),phase=r.uniform(-np.pi,np.pi),orientation=r.uniform(-np.pi,np.pi),cos_inclination=r.uniform(-1,1),orbit_amp_mas=r.uniform(.3,6),eccentricity=r.uniform(.2,.7),argument_periapsis=r.uniform(-np.pi,np.pi),blend_frac=r.uniform(.4,.8),variation=r.uniform(.03,.25),separation_mas=r.uniform(5,40),harmonic_ratio=r.uniform(.2,.6),harmonic_phase=r.uniform(-np.pi,np.pi)))
 return pd.DataFrame(draws),pd.DataFrame(ns)
def nuisance(s,r):
 t=s.tp;ta=s.ta;ori=r['orientation'];tr=min(t.min(),ta.min());ang=lambda t:2*np.pi*(t-tr)/r['period']+r['phase']
 if r['truth']=='eccentric_orbit':
  mean=(ang(ta)+np.pi)%(2*np.pi)-np.pi;e=r['eccentricity'];E=mean.copy()
  for _ in range(20):E-=(E-e*np.sin(E)-mean)/(1-e*np.cos(E))
  assert np.max(np.abs(E-e*np.sin(E)-mean))<1e-9
  xx=np.cos(E)-e;yy=np.sqrt(1-e*e)*np.sin(E);arg=r['argument_periapsis'];q=xx*np.cos(arg)-yy*np.sin(arg);k=(xx*np.sin(arg)+yy*np.cos(arg))*r['cos_inclination']
  east=r['orbit_amp_mas']*(q*np.cos(ori)-k*np.sin(ori));north=r['orbit_amp_mas']*(q*np.sin(ori)+k*np.cos(ori));ratio=np.ones_like(t);shift=east*s.s+north*s.c
 else:
  fr=r['blend_frac'];v=lambda t:r['variation']*(np.sin(ang(t))+r['harmonic_ratio']*np.sin(2*ang(t)+r['harmonic_phase']))
  ratio=1+fr*v(t);off=(fr*(1+v(ta))/(1+fr*v(ta))-fr)*r['separation_mas'];shift=off*(np.cos(ori)*s.s+np.sin(ori)*s.c)
 return ratio,shift
def worker(job):
 DEV.V=V;DEV.select_path=lambda _:select_path(True);DEV.nuisance=nuisance;ORB.V=V;ORB.select_path=lambda _:select_path(True)
 rows=DEV.run(job);passing=[r for r in rows if r['old_final_flag'] or r['wide_final_flag']]
 orbit=ORB.worker((job[0],passing)) if passing else []
 return rows,orbit
if __name__=='__main__':
 d,n=make();assert len(d)==60 and len(n)==60
 for df,p in [(d,V/'draws.csv'),(n,V/'nuisance_draws.csv')]:
  if p.exists():pd.testing.assert_frame_equal(df,pd.read_csv(p,dtype={'source_id':str}),check_exact=False,rtol=1e-12,atol=1e-12)
  else:df.to_csv(p,index=False)
 (V/'draws_manifest.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [V/'draws.csv',V/'nuisance_draws.csv']},indent=2))
 path=V/'scores.csv';opath=V/'orbit_competitor.csv';out=[];orb=[]
 if path.exists():out=pd.read_csv(path,dtype={'source_id':str,'trial':str}).to_dict('records')
 if opath.exists():orb=pd.read_csv(opath,dtype={'source_id':str,'trial':str}).to_dict('records')
 done={r['source_id'] for r in out};assert all(sum(r['source_id']==sid for r in out)==6 for sid in done)
 with cf.ProcessPoolExecutor(max_workers=5) as ex:
  futs=[ex.submit(worker,(sid,g.to_dict('records'),n[n.source_id==sid].to_dict('records'))) for sid,g in d.groupby('source_id') if sid not in done]
  for fut in cf.as_completed(futs):
   a,b=fut.result();out.extend(a);orb.extend(b);pd.DataFrame(out).to_csv(path,index=False)
   if orb:pd.DataFrame(orb).to_csv(opath,index=False)
   print('TRANSFER',len(out),a[0]['source_id'],[(r['truth'],r['old_final_flag'],r['wide_final_flag']) for r in a],flush=True)
 assert len(out)==180
