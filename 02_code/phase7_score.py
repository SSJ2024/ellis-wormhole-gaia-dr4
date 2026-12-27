"""Prospective transfer of the unchanged original and expanded/orbital Phase 6 rules."""
import time,hashlib
import numpy as np,pandas as pd
import dev_fit as F,dev_prepare as P
from holdout_fit import robust,evidence
from dip_veto import Dips
from phase6_wide import Wide,wide_robust,wide_evidence
from phase6_orbit import Orbit
ROOT=F.ROOT;D=ROOT/'01_data/phase7';V=ROOT/'03_validation/phase7'
def score(sid,data_dir=D,out_dir=V):
 F.D=data_dir;P.D=data_dir;P.R=data_dir/'raw';P.O=data_dir/'derived'
 try:
  ing=P.process(sid)
  if ing['status']!='ok':return ing,None
  s=F.Search(sid,1.,1.);f=s.ft;w=s.wa
  start=time.monotonic();q=s.compare(f,w,'joint');r=robust(s,sid,f,w,q,'joint');oldtime=time.monotonic()-start
  start=time.monotonic();a=Wide(s).compare(f,w,q);b=wide_robust(s,sid,f,w,a);widetime=time.monotonic()-start
  dip=np.nan;name='';dips={}
  if r['robust_flag'] or b['robust_flag']:
   name,dips=Dips(s).fit(f,w);dip=dips[name]
  old=dict(**q,**r,final_flag=bool(r['robust_flag'] and dip-q['ellis_chi2']>=15),dip_minus_ellis=dip-q['ellis_chi2'])
  wide=dict(**a,**b,final_flag=bool(b['robust_flag'] and dip-a['ellis_chi2']>=15),dip_minus_ellis=dip-a['ellis_chi2'])
  orbit={};gapold=np.nan;gapwide=np.nan
  if old['final_flag'] or wide['final_flag']:
   orbit=Orbit(s).fit(f,w);gapold=orbit['orbit_chi2']-q['ellis_chi2'];gapwide=orbit['orbit_chi2']-a['ellis_chi2']
  old.update(orbit_gap=gapold,after_orbit=bool(old['final_flag'] and gapold>=15));wide.update(orbit_gap=gapwide,after_orbit=bool(wide['final_flag'] and gapwide>=15))
  for m in ['point','ellis']:assert a[m+'_chi2']<=q[m+'_chi2']+1e-7
  gc,ac=s.null(f,w);p=s.p;ast=s.a;bp=p.bp_mag-p.rp_mag
  res=dict(source_id=sid,matched_transits=len(p),baseline_g_chi2=gc,baseline_al_chi2=ac,median_g_frac_error=float(np.median(s.sf/s.ft)),median_al_error_mas=float(np.median(s.sw)),time_span_days=float(s.tp.max()-s.tp.min()),n_colour=int(bp.notna().sum()),median_bp_rp=float(bp.median()),dip_model=name,old_seconds=oldtime,wide_additional_seconds=widetime,**{k+'_dip_chi2':v for k,v in dips.items()},**orbit,**{'old_'+k:v for k,v in old.items()},**{'wide_'+k:v for k,v in wide.items()})
  # Retain exact per-transit discrimination for any initial flags, not just final survivors.
  if old['ellis_flag'] or wide['ellis_flag']:
   out_dir.mkdir(parents=True,exist_ok=True);stem=out_dir/sid
   t,pr=evidence(s,f,w,q,'joint');t.to_csv(str(stem)+'_old_evidence.csv',index=False);wide_evidence(s,f,w,a).to_csv(str(stem)+'_wide_evidence.csv',index=False)
   ph=p[['transit_id','g_obs_time','g_flux','g_flux_error','bp_mag','rp_mag']].copy();at=ast[['transit_id','t','w','sigma','scan_deg']].copy();ph['g_error_used']=s.sf;at['al_error_used']=s.sw;at['null_fit']=s.X@np.linalg.lstsq(s.Xw,w/s.sw,rcond=None)[0]
   for key in ['point','ellis']:
    ph['old_'+key+'_fit']=pr[key][0];at['old_'+key+'_fit']=pr[key][1]
    x=np.array([a[key+'_t0'],np.log(a[key+'_tE']),np.log(abs(a[key+'_u0'])),a[key+'_phi'],a[key+'_piE']]);sgn=np.sign(a[key+'_u0']);frac=a[key+'_frac'];model=F.MODELS[key]
    _,_,u=F.track(s.tp,s.e,s.n,x,sgn);mag,_=model(u);ph['wide_'+key+'_fit']=a[key+'_base_flux']*(1+frac*(mag-1))
    ue,un,u=F.track(s.ta,s.ae,s.an,x,sgn);ma,sc=model(u);weight=frac*ma/(1-frac+frac*ma);shift=a[key+'_thetaE']*sc*(ue*s.s+un*s.c)*weight
    at['wide_'+key+'_fit']=s.X@np.linalg.lstsq(s.Xw,(w-shift)/s.sw,rcond=None)[0]+shift
   ph.to_csv(str(stem)+'_phot.csv',index=False);at.to_csv(str(stem)+'_ast.csv',index=False)
  ing['fit_status']='ok';return ing,res
 except Exception as e:
  return dict(source_id=sid,status='failed',error=repr(e)),None
