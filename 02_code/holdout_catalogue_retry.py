"""Equivalent two-stage query for failed catalogue cells; preserve protocol ordering and eligibility."""
import concurrent.futures as cf,io,json,time,urllib.parse
import pandas as pd
from holdout_retrieve import ROOT,D,C,FIELDS,CLASSES,TAP,get,write_json,batch,PRODUCTS
def query(q):
 url=TAP+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
 return pd.read_csv(io.BytesIO(get(url,tries=1,timeout=45)),dtype={'source_id':str}),url
def task(job):
 field,ra,dec,kind,n,clause=job
 p=C/f'{field}_{kind}.csv'
 if p.exists():return dict(field=field,control_class=kind,status='already_available')
 # First rank the eligible Gaia sources regardless of product flags. Then check both flags for the complete leading block.
 # If at least n eligible entries remain, the selected n are exactly the original top-n joined result.
 out=[];log=dict(field=field,control_class=kind,target=n)
 try:
  q=f"""SELECT TOP {n*3} gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, gs.ruwe, gs.astrometric_matched_transits, gs.phot_variable_flag, gs.phot_variable_best_class, gs.random_index FROM gaiadr4.gaia_source AS gs WHERE 1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',{ra},{dec},2.0)) AND gs.phot_g_mean_mag BETWEEN 15 AND 19 AND gs.astrometric_matched_transits>=45 AND gs.ruwe<1.4 AND {clause} ORDER BY gs.random_index"""
  d,u=query(q);log['preselection_url']=u;d.to_csv(C/f'{field}_{kind}_retry_preselection.csv',index=False)
  if len(d)==0:raise ValueError('Empty preselection')
  # Preserve exact decimal int64 Gaia IDs and archive order.
  ids=d.source_id.tolist();q2=f"SELECT source_id,has_epoch_photometry,has_epoch_astrometry FROM gaiadr4.all_source_flags WHERE source_id IN ({','.join(ids)})"
  fl,u2=query(q2);log['flags_url']=u2;fl.to_csv(C/f'{field}_{kind}_retry_flags.csv',index=False)
  assert fl.source_id.is_unique and set(fl.source_id)==set(ids)
  yes=lambda x:x.astype(str).str.lower().isin(['true','1','t'])
  valid=set(fl.loc[yes(fl.has_epoch_photometry)&yes(fl.has_epoch_astrometry),'source_id'])
  d=d[d.source_id.isin(valid)]
  # If the preselection filled its TOP limit but too few eligible sources, do not silently change selection.
  raw_n=len(ids)
  if len(d)<n and raw_n==n*3:raise ValueError('Insufficient eligible sources in first ranked block')
  d=d.head(n);d.to_csv(p,index=False);log.update(status='ok',n=len(d));print('RETRY CAT',field,kind,len(d),flush=True)
  return log
 except Exception as e:
  log.update(status='failed',error=repr(e));print('RETRY CAT FAILED',field,kind,repr(e),flush=True);return log
if __name__=='__main__':
 qs=[(*f,*k) for f in FIELDS for k in CLASSES if not (C/f'{f[0]}_{k[0]}.csv').exists()]
 logs=[]
 with cf.ThreadPoolExecutor(max_workers=3) as ex:
  for fut in cf.as_completed([ex.submit(task,q) for q in qs]):
   logs.append(fut.result());write_json(D/'catalogue_retry_manifest.json',logs)
 # Separate manifest and batch names to avoid conflict with first acquisition.
 sample=pd.read_csv(D/'sample.csv',dtype={'source_id':str});dfs=[sample]
 for f in FIELDS:
  for k in CLASSES:
   p=C/f'{f[0]}_{k[0]}.csv'
   if p.exists() and not ((sample.field==f[0])&(sample['class']==k[0])).any():
    h=pd.read_csv(p,dtype={'source_id':str});h['field']=f[0];h['class']=k[0];dfs.append(h)
 new=pd.concat(dfs,ignore_index=True).sort_values(['field','class','random_index']);assert new.source_id.is_unique
 temp=D/'sample.retry.tmp';new.to_csv(temp,index=False);temp.replace(D/'sample.csv')
 ids=[sid for sid in new.source_id.tolist() if sid not in set(sample.source_id)]
 print('RETRY ADDED',len(ids),flush=True)
 batches=[(ids[i:i+10],p,f'add{i//10:03d}') for i in range(0,len(ids),10) for p in PRODUCTS]
 logs=[]
 with cf.ThreadPoolExecutor(max_workers=3) as ex:
  for fut in cf.as_completed([ex.submit(batch,j) for j in batches]):
   logs.append(fut.result());write_json(D/'additional_batch_manifest.json',logs)
 print('RETRY DONE',flush=True)
