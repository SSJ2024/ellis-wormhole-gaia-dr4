"""Restricted, predeclared exploratory search. Use the original detector only."""
import concurrent.futures as cf,hashlib,io,json,urllib.parse,csv,time
import pandas as pd
from holdout_retrieve import ROOT,get,TAP,DL
from holdout_fit import job,select_path
from pathlib import Path
import dev_fit as F,dev_prepare as P
from dip_veto import Dips
D=ROOT/'01_data/pilot';V=ROOT/'03_validation/phase6';C=D/'catalogue';R=D/'raw';B=D/'batches'
MIRROR='https://gaia.aip.de/tap/sync?'
PRODUCTS=['epoch_photometry','epoch_astrometry'];CLASSES={'uncategorised_variable':"gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL",'stable_control':"gs.phot_variable_flag='NON_VARIABLE'"}
def savej(p,obj):
 t=p.with_suffix('.tmp');t.write_text(json.dumps(obj,indent=2));t.replace(p)
def query(kind,clause):
 p=C/f'{kind}.csv';log=dict(group=kind,target=24,attempts=[])
 q=f"""SELECT TOP 24 gs.source_id,gs.ra,gs.dec,gs.phot_g_mean_mag,gs.ruwe,gs.astrometric_matched_transits,gs.phot_variable_flag,gs.phot_variable_best_class,gs.random_index FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id WHERE 1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',266.4,-29.0,1.0)) AND gs.phot_g_mean_mag BETWEEN 15 AND 18.5 AND gs.astrometric_matched_transits>=45 AND gs.ruwe<1.8 AND {clause} AND sf.has_epoch_photometry='true' AND sf.has_epoch_astrometry='true' ORDER BY gs.random_index"""
 for tap in [TAP,MIRROR]:
  u=tap+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q));rec=dict(url=u,query=q)
  try:
   raw=get(u,tries=1,timeout=45);df=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str});assert 'source_id' in df and df.source_id.is_unique and len(df)<=24
   assert df.random_index.is_monotonic_increasing
   p.write_bytes(raw);rec.update(status='ok',n=len(df),sha256=hashlib.sha256(raw).hexdigest());log['attempts'].append(rec);log['status']='ok'
   return log
  except Exception as e:rec.update(status='failed',error=repr(e));log['attempts'].append(rec)
 log['status']='failed';return log
def batch(j):
 ids,product=j;tag=hashlib.sha256(','.join(ids).encode()).hexdigest()[:14];p=B/f'{tag}_{product}.csv';url=DL+urllib.parse.urlencode(dict(ID=','.join(ids),RELEASE='Gaia DR4',FORMAT='CSV',DATA_STRUCTURE='DATAMODEL_GAIA',RETRIEVAL_TYPE=product.upper()));log=dict(requested=ids,product=product,url=url)
 try:
  raw=p.read_bytes() if p.exists() else get(url,tries=1,timeout=75);r=csv.reader(io.StringIO(raw.decode('utf-8-sig')));head=next(r);ix=head.index('source_id');out={}
  for row in r:
   assert len(row)==len(head) and row[ix] in ids;out.setdefault(row[ix],[]).append(row)
  p.write_bytes(raw);rec=[]
  for sid,rows in out.items():
   path=R/sid/f'{product}.csv';path.parent.mkdir(parents=True,exist_ok=True)
   with path.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(head);w.writerows(rows)
   rec.append(dict(source_id=sid,file=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),rows=len(rows)))
  log.update(status='ok',file=str(p.relative_to(ROOT)),sha256=hashlib.sha256(raw).hexdigest(),received=rec,missing=sorted(set(ids)-set(out)))
 except Exception as e:log.update(status='failed',error=repr(e),received=[],missing=ids)
 print('PILOT BATCH',product,log['status'],len(log['received']),flush=True);return log
def score(sid):
 F.D=D;P.D=D;P.R=R;P.O=D/'derived'
 import numpy as np
 from holdout_fit import robust,evidence
 try:
  ing=P.process(sid)
  if ing['status']!='ok':return ing,None
  s=F.Search(sid,1.,1.);q=s.compare(s.ft,s.wa,'joint');r=robust(s,sid,s.ft,s.wa,q,'joint');v=dict(final_flag=False,dip_minus_ellis=np.nan,best_dip_model='')
  if r['robust_flag']:
   name,best=Dips(s).fit(s.ft,s.wa);gap=best[name]-q['ellis_chi2'];v=dict(final_flag=bool(gap>=15),dip_minus_ellis=gap,best_dip_model=name)
  if v['final_flag']:
   t,p=evidence(s,s.ft,s.wa,q,'joint')
   t.to_csv(V/f'pilot_{sid}_transit_evidence.csv',index=False);ph=s.p[['transit_id','g_obs_time','g_flux','g_flux_error','bp_mag','rp_mag']].copy();ph['point_fit']=p['point'][0];ph['ellis_fit']=p['ellis'][0];ph.to_csv(V/f'pilot_{sid}_phot.csv',index=False)
   ast=s.a[['transit_id','t','w','sigma','scan_deg']].copy();ast['point_fit']=p['point'][1];ast['ellis_fit']=p['ellis'][1];ast.to_csv(V/f'pilot_{sid}_ast.csv',index=False)
  ing['fit_status']='ok';return ing,dict(source_id=sid,**q,**r,**v)
 except Exception as e:return dict(source_id=sid,status='failed',error=repr(e)),None
def main():
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--resume-async',action='store_true');ap.add_argument('--resume-prefix',action='store_true');args=ap.parse_args()
 logs=[];frames=[]
 if args.resume_async or args.resume_prefix:
  logs=json.loads((V/'pilot_catalogue_manifest.json').read_text());asy=json.loads((V/('pilot_prefix_manifest.json' if args.resume_prefix else 'pilot_async_manifest.json')).read_text())
  for l in logs:
   kind=l['group'];retrieved=l['status']=='ok' or any(x['group']==kind and x['status']=='ok' for x in asy)
   if retrieved:
    p=C/f'{kind}.csv';assert p.exists()
    d=pd.read_csv(p,dtype={'source_id':str});d['group']=kind;frames.append(d)
  savej(V/'pilot_final_catalogue_manifest.json',dict(sync=logs,**{'ranked_prefix_async' if args.resume_prefix else 'async_retry':asy}))
 else:
  with cf.ThreadPoolExecutor(max_workers=2) as ex:
   for fut in cf.as_completed([ex.submit(query,k,c) for k,c in CLASSES.items()]):
    l=fut.result();logs.append(l);savej(V/'pilot_catalogue_manifest.json',logs);print('PILOT CAT',l['group'],l['status'],flush=True)
    if l['status']=='ok':
     d=pd.read_csv(C/f"{l['group']}.csv",dtype={'source_id':str});d['group']=l['group'];frames.append(d)
 if frames:
  d=pd.concat(frames,ignore_index=True)
 else:d=pd.DataFrame(columns=['source_id','ra','dec','phot_g_mean_mag','ruwe','astrometric_matched_transits','phot_variable_flag','phot_variable_best_class','random_index','group'])
 assert d.source_id.is_unique
 prior=set()
 for f in [ROOT/'01_data/holdout/sample.csv',ROOT/'01_data/development/sample.csv']:prior|=set(pd.read_csv(f,dtype={'source_id':str}).source_id)
 d['previously_seen']=d.source_id.isin(prior);d.to_csv(D/'sample.csv',index=False);ids=d.loc[~d.previously_seen,'source_id'].tolist()
 jobs=[(ids[i:i+5],prod) for i in range(0,len(ids),5) for prod in PRODUCTS];logs=[]
 with cf.ThreadPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(batch,j) for j in jobs]):
   logs.append(fut.result());savej(V/'pilot_batch_manifest.json',logs)
 savej(V/'pilot_batch_manifest.json',logs)
 pair=[sid for sid in ids if all((R/sid/f'{p}.csv').exists() for p in PRODUCTS)];ins=[];res=[]
 with cf.ProcessPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(score,sid) for sid in pair]):
   ing,r=fut.result();ins.append(ing)
   if r is not None:res.append(r)
   pd.DataFrame(ins).to_csv(V/'pilot_ingest.csv',index=False);pd.DataFrame(res).to_csv(V/'pilot_scores.csv',index=False);print('PILOT FIT',ing['source_id'],ing['status'],r and r['final_flag'],flush=True)
 if not ins:pd.DataFrame(columns=['source_id','status']).to_csv(V/'pilot_ingest.csv',index=False)
 if not res:pd.DataFrame(columns=['source_id','ellis_flag','robust_flag','final_flag']).to_csv(V/'pilot_scores.csv',index=False)
 print('PILOT DONE',len(d),'selected',len(pair),'pairs',len(res),'scored',sum(r['final_flag'] for r in res),'surviving',flush=True)
if __name__=='__main__':main()
