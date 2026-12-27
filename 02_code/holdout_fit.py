"""Independent source-level evaluation; import Week 2 code unchanged."""
import sys,os,time,json,concurrent.futures as cf,traceback
from pathlib import Path
import numpy as np,pandas as pd
import dev_fit as F
import dev_prepare as P
ROOT=F.ROOT;D=ROOT/'01_data/holdout';V=ROOT/'03_validation/holdout'
# No recalibration on control data.
def select_path(holdout):
 if holdout:
  F.D=D; P.D=D;P.R=D/'raw';P.O=D/'derived'
 else:
  F.D=ROOT/'01_data/development';P.D=F.D;P.R=F.D/'raw';P.O=F.D/'derived'

def evidence(s,f,w,q,mode):
 parts={};preds={}
 for name,model in F.MODELS.items():
  pars=np.array([q[name+'_t0'],np.log(q[name+'_tE']),np.log(abs(q[name+'_u0'])),q[name+'_phi'],q[name+'_piE']])
  sign=np.sign(q[name+'_u0'])
  _,_,u=F.track(s.tp,s.e,s.n,pars,sign);mag,_=model(u);a=mag/s.sf;f0=(a@(f/s.sf))/(a@a);fhat=f0*mag
  part=pd.DataFrame({'transit_id':s.p.transit_id,'g':((f-fhat)/s.sf)**2})
  what=np.full(len(w),np.nan)
  if mode=='joint':
   ue,un,u=F.track(s.ta,s.ae,s.an,pars,sign);_,sc=model(u);shift=q[name+'_thetaE']*sc*(ue*s.s+un*s.c);coef=np.linalg.lstsq(s.Xw,(w-shift)/s.sw,rcond=None)[0];what=s.X@coef+shift
   part=part.merge(pd.DataFrame({'transit_id':s.a.transit_id,'al':((w-what)/s.sw)**2}),on='transit_id',validate='one_to_one')
  else:part['al']=0.
  parts[name]=part;preds[name]=(fhat,what,mag)
 t=parts['point'].merge(parts['ellis'],on='transit_id',suffixes=('_point','_ellis'),validate='one_to_one');t['gap']=t.g_point+t.al_point-t.g_ellis-t.al_ellis
 assert abs(t.gap.sum()-q['delta'])<max(1e-4,abs(q['delta'])*1e-8),(t.gap.sum(),q['delta'])
 return t,preds

def robust(s,sid,f,w,q,mode):
 result=dict(robust_flag=False,drop_transit='',max_transit_gap=np.nan,refit_delta=np.nan,refit_improvement=np.nan,n_dip_before=np.nan,n_dip_after=np.nan)
 if not q['ellis_flag']:return result
 t,preds=evidence(s,f,w,q,mode)
 row=t.loc[t.gap.idxmax()];drop=str(row.transit_id)
 ss=F.Search(sid,1.,1.,drop_transit=drop)
 f1=pd.Series(f,index=s.p.transit_id).loc[ss.p.transit_id].to_numpy();w1=pd.Series(w,index=s.a.transit_id).loc[ss.a.transit_id].to_numpy()
 refit=ss.compare(f1,w1,mode);mag=preds['ellis'][2];t0=q['ellis_t0']
 result.update(robust_flag=bool(refit['ellis_flag']),drop_transit=drop,max_transit_gap=float(row.gap),refit_delta=refit['delta'],refit_improvement=refit['ellis_improvement'],n_dip_before=int(((mag<.99)&(s.tp<t0)).sum()),n_dip_after=int(((mag<.99)&(s.tp>t0)).sum()))
 return result

def job(sid):
 select_path(True)
 try:ing=P.process(sid)
 except Exception as e:return dict(source_id=sid,status='ingest_failure',error=repr(e)),[]
 if ing['status']!='ok':return ing,[]
 try:
  s=F.Search(sid,1.,1.);out=[]
  for mode in ['joint','g']:
   q=s.compare(s.ft,s.wa,mode);r=robust(s,sid,s.ft,s.wa,q,mode)
   out.append(dict(source_id=sid,**q,**r))
   if q['ellis_flag']:
    t,pred=evidence(s,s.ft,s.wa,q,mode);p=s.p[['transit_id','g_obs_time','g_flux','g_flux_error']].copy();p['ordinary_fit']=pred['point'][0];p['ellis_fit']=pred['ellis'][0];p['model_mag']=pred['ellis'][2];p.to_csv(V/f'flag_{sid}_{mode}_phot.csv',index=False);t.to_csv(V/f'flag_{sid}_{mode}_transits.csv',index=False)
  ing['fit_status']='ok';return ing,out
 except Exception as e:
  ing.update(fit_status='failed',error=repr(e));return ing,[]

def main():
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=7);ap.add_argument('--watch',type=int,default=480);a=ap.parse_args()
 deadline=time.monotonic()+a.watch
 log=[];scores=[];done=set();submitted=set();futs={}
 if (V/'ingest.csv').exists():
  log=pd.read_csv(V/'ingest.csv',dtype={'source_id':str}).to_dict('records');done=set(r['source_id'] for r in log)
 if (V/'scores.csv').exists():scores=pd.read_csv(V/'scores.csv',dtype={'source_id':str,'drop_transit':str}).to_dict('records')
 with cf.ProcessPoolExecutor(max_workers=a.workers) as ex:
  while True:
   sample=D/'sample.csv'
   if sample.exists():
    s=pd.read_csv(sample,dtype={'source_id':str});ids=s.source_id.tolist()
    for sid in ids:
     if sid not in done and sid not in submitted and all((D/'raw'/sid/(p+'.csv')).exists() for p in ['epoch_photometry','epoch_astrometry']):
      # Both files must be fully materialized; batch acquisition writes directly, wait for stable size by checking file hasn't changed for 2s.
      paths=[D/'raw'/sid/(p+'.csv') for p in ['epoch_photometry','epoch_astrometry']]
      if any(time.time()-p.stat().st_mtime<2 for p in paths):continue
      futs[ex.submit(job,sid)]=sid;submitted.add(sid)
   for fut in list(futs):
    if fut.done():
     sid=futs.pop(fut)
     try:ing,score=fut.result()
     except Exception as e:ing,score=dict(source_id=sid,status='worker_failure',error=repr(e)),[]
     log.append(ing);scores.extend(score);done.add(sid);pd.DataFrame(log).to_csv(V/'ingest.csv',index=False)
     if scores:pd.DataFrame(scores).to_csv(V/'scores.csv',index=False)
     print('FIT',len(done),sid,ing.get('fit_status',ing['status']),[(r['mode'],round(r['delta'],1),r['ellis_flag'],r['robust_flag']) for r in score],flush=True)
   if sample.exists() and (len(done)==len(ids) or (D/'acquisition_finished').exists() and not futs and all(sid in submitted or sid in done or not all((D/'raw'/sid/(p+'.csv')).exists() for p in ['epoch_photometry','epoch_astrometry']) for sid in ids)):break
   if time.monotonic()>deadline and not futs:break
   time.sleep(2)
 print('TOTAL',len(done),'sources',len(scores),'fits',flush=True)
if __name__=='__main__':main()
