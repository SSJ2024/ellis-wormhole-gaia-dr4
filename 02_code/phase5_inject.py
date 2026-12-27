"""Reproducible paired population-style benchmark; no new tuning."""
import argparse,concurrent.futures as cf, hashlib, json
import numpy as np,pandas as pd
import dev_fit as F
from holdout_fit import select_path,robust
from finite_source import disk
from dip_veto import Dips
from phase4_physics import theta_mas,physical,MAS,PC,RSUN
ROOT=F.ROOT;V=ROOT/'03_validation/phase5'
SEED=521261226;BINS=[3,4,5,6]
def draw_until(rng,fn,lo,hi):
 while True:
  x=fn()
  if lo<=x<=hi:return x
def make_draws():
 select_path(True)
 base=pd.read_csv(V/'prior_88.csv',dtype={'source_id':str});base=base[(base.field=='F1')&(base['class']=='stable')].sort_values('random_index')
 assert len(base)==30
 rows=[]
 for i,row in enumerate(base.itertuples(index=False)):
  sid=row.source_id;p,a=F.load(sid);rng=np.random.default_rng(SEED+i)
  for k in BINS:
   ra=10**rng.uniform(k,k+1)
   ds=draw_until(rng,lambda:rng.gamma(3,2),.5,12)
   x=draw_until(rng,lambda:rng.beta(2,2),.1,.9);dl=ds*x
   v=draw_until(rng,lambda:rng.rayleigh(100),10,400)
   giant=rng.random()<.25;rr=10**rng.uniform(*np.log10([3,30] if giant else [.6,2]))
   theta=theta_mas(ra,dl,ds);te=theta*MAS*dl*1000*PC/(v*1000*86400);pi=(1/dl-1/ds)/theta
   rho=rr*RSUN/(ds*1000*PC)/(theta*MAS)
   # all truth cases fit against unchanged detector bounds
   within=10<=te<=500 and pi<=1 and theta<=F.MAXTH
   f=rng.uniform(.5,1);t0=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max());sgn=int(rng.choice([-1,1]));u0=sgn*rng.uniform(.05,2);phi=rng.uniform(-np.pi,np.pi)
   # inverse scale sanity check
   aa,vv=physical(theta,te,dl,ds);assert np.isclose(aa,ra) and np.isclose(vv,v)
   rows.append(dict(source_id=sid,field=row.field,G=row.phot_g_mean_mag,log10_radius_lower=k,throat_radius_km=ra,source_distance_kpc=ds,lens_distance_kpc=dl,speed_kms=v,stellar_radius_rsun=rr,stellar_mixture='giant' if giant else 'dwarf',source_fraction=f,true_thetaE=theta,true_tE=te,true_piE=pi,rho=rho,true_t0=t0,true_u0=u0,true_phi=phi,inside_search_scale_bounds=within,n_transits=len(p)))
 d=pd.DataFrame(rows);assert len(d)==120
 return d
def simulate(args):
 sid,g=args;select_path(True);s=F.Search(sid,1.,1.);D=Dips(s);out=[]
 for row in g:
  x=np.array([row['true_t0'],np.log(row['true_tE']),np.log(abs(row['true_u0'])),row['true_phi'],row['true_piE']]); sign=np.sign(row['true_u0'])
  frac=row['source_fraction'];theta=row['true_thetaE'];rho=row['rho']
  _,_,up=F.track(s.tp,s.e,s.n,x,sign);ue,un,ua=F.track(s.ta,s.ae,s.an,x,sign)
  for truth,m in F.MODELS.items():
   mag,_=disk(up,rho,m);maga,coef=disk(ua,rho,m)
   ratio=1+frac*(mag-1);weight=frac*maga/(1-frac+frac*maga)
   shift=theta*coef*(ue*s.s+un*s.c)*weight
   assert np.isfinite(ratio).all() and np.isfinite(shift).all() and (ratio>0).all()
   f=s.ft+s.fbase*(ratio-1);w=s.wa+shift
   q=s.compare(f,w,'joint');r=robust(s,sid,f,w,q,'joint');vd=dict(final_flag=False,dip_minus_ellis=np.nan,best_dip_model='')
   if r['robust_flag']:
    name,best=D.fit(f,w);gap=best[name]-q['ellis_chi2'];vd=dict(final_flag=bool(gap>=15),dip_minus_ellis=gap,best_dip_model=name)
   # Store actual synthetic flux and shift on transit grid for exact audit.
   inj=V/'injections';inj.mkdir(exist_ok=True)
   stem=inj/f"{sid}_{row['log10_radius_lower']}_{truth}"
   pd.DataFrame(dict(transit_id=s.p.transit_id,t=s.tp,flux=f,flux_error=s.sf,flux_ratio=ratio)).to_csv(str(stem)+'_phot.csv',index=False)
   pd.DataFrame(dict(transit_id=s.a.transit_id,t=s.ta,along_scan=w,al_error=s.sw,al_shift=shift)).to_csv(str(stem)+'_ast.csv',index=False)
   out.append(dict(**row,truth=truth,min_sampled_flux_ratio=float(min(ratio)),max_sampled_flux_ratio=float(max(ratio)),max_sampled_al_shift=float(max(abs(shift))),n_both_dips_sampled=bool(np.any((ratio<.99)&(s.tp<x[0])) and np.any((ratio<.99)&(s.tp>x[0]))),**q,**r,**vd))
 return out
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=7);a=ap.parse_args()
 d=make_draws();p=V/'draws.csv'
 if p.exists():
  saved=pd.read_csv(p,dtype={'source_id':str});pd.testing.assert_frame_equal(d,saved,check_exact=False,rtol=1e-12,atol=1e-12)
 else:d.to_csv(p,index=False)
 (V/'draws_manifest.json').write_text(json.dumps({'seed':SEED,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'n_stars':30,'draws':120,'paired_truths':240},indent=2))
 out=[];res=V/'injection_scores.csv'
 if res.exists():out=pd.read_csv(res,dtype={'source_id':str,'drop_transit':str}).to_dict('records')
 done={r['source_id'] for r in out}
 assert all(sum(x['source_id']==sid for x in out)==8 for sid in done)
 with cf.ProcessPoolExecutor(max_workers=a.workers) as ex:
  futs=[ex.submit(simulate,(sid,g.to_dict('records'))) for sid,g in d.groupby('source_id') if sid not in done]
  for fut in cf.as_completed(futs):
   r=fut.result();out.extend(r);tmp=res.with_suffix('.tmp');pd.DataFrame(out).to_csv(tmp,index=False);tmp.replace(res)
   print('P5 INJECT',len(out),r[0]['source_id'],[(x['log10_radius_lower'],x['truth'],x['final_flag']) for x in r],flush=True)
 assert len(out)==240
if __name__=='__main__':main()
