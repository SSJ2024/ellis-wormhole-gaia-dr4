"""Frozen new-field control acquisition with auditable public Gaia DR4 batch replies."""
import concurrent.futures as cf,csv,io,json,hashlib,urllib.parse,urllib.request,time
from pathlib import Path
import pandas as pd
from dev_retrieve import TAP,DL
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'01_data/holdout';C=D/'catalogue';B=D/'batches';R=D/'raw'
# Six distinct fields not used for development. Target 360 controls; retain all returned.
FIELDS=[('F1',15.,5.),('F2',105.,-25.),('F3',160.,25.),('F4',230.,-45.),('F5',270.,-15.),('F6',325.,45.)]
CLASSES=[('stable',30,"gs.phot_variable_flag='NON_VARIABLE'"),('eclipsing',15,"gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class='ECL'"),('other_variable',15,"gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('ECL','MICROLENSING')")]
PRODUCTS=['epoch_photometry','epoch_astrometry']
def get(url,tries=2,timeout=60):
 for k in range(tries):
  try:
   with urllib.request.urlopen(url,timeout=timeout) as f:return f.read()
  except Exception as e:
   if k+1==tries:raise
   time.sleep(1.5)
def cat(job):
 field,ra,dec,kind,n,clause=job
 q=f"""SELECT TOP {n} gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, gs.ruwe, gs.astrometric_matched_transits, gs.phot_variable_flag, gs.phot_variable_best_class, gs.random_index FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id WHERE 1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',{ra},{dec},2.0)) AND gs.phot_g_mean_mag BETWEEN 15 AND 19 AND gs.astrometric_matched_transits>=45 AND gs.ruwe<1.4 AND {clause} AND sf.has_epoch_photometry='true' AND sf.has_epoch_astrometry='true' ORDER BY gs.random_index"""
 url=TAP+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
 p=C/f'{field}_{kind}.csv';info=dict(field=field,control_class=kind,target=n,url=url)
 try:
  if not p.exists():
   b=get(url,timeout=65); df=pd.read_csv(io.BytesIO(b),dtype={'source_id':str});assert 'source_id' in df.columns; p.write_bytes(b)
  else:df=pd.read_csv(p,dtype={'source_id':str})
  assert df.source_id.is_unique
  df['field']=field;df['class']=kind
  print('CAT',field,kind,len(df),flush=True)
  return df,dict(info,status='ok',n=len(df),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
 except Exception as e:
  print('CAT FAIL',field,kind,repr(e),flush=True);return pd.DataFrame(),dict(info,status='failed',error=repr(e))
def batch(job):
 ids,product,tag=job;p=B/f'{tag}_{product}.csv'
 url=DL+urllib.parse.urlencode(dict(ID=','.join(ids),RELEASE='Gaia DR4',FORMAT='CSV',DATA_STRUCTURE='DATAMODEL_GAIA',RETRIEVAL_TYPE=product.upper()))
 info=dict(batch=tag,product=product,requested=ids,url=url)
 try:
  if not p.exists():
   b=get(url,timeout=95);r=csv.reader(io.StringIO(b.decode('utf-8-sig')));header=next(r);assert 'source_id' in header; p.write_bytes(b)
  else:b=p.read_bytes()
  r=csv.reader(io.StringIO(b.decode('utf-8-sig')));header=next(r);i=header.index('source_id');data={}
  for row in r:
   assert len(row)==len(header),(len(row),len(header));sid=row[i];assert sid in ids,sid;data.setdefault(sid,[]).append(row)
  out=[]
  for sid,rows in data.items():
   path=R/sid/(product+'.csv');path.parent.mkdir(exist_ok=True,parents=True)
   with path.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(header);w.writerows(rows)
   out.append(dict(source_id=sid,rows=len(rows),file=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
  missing=sorted(set(ids)-set(data));print('BATCH',tag,product,len(data),'/',len(ids),flush=True)
  return dict(info,status='ok',file=str(p.relative_to(ROOT)),sha256=hashlib.sha256(b).hexdigest(),received=out,missing=missing)
 except Exception as e:
  print('BATCH FAIL',tag,product,repr(e),flush=True);return dict(info,status='failed',error=repr(e),received=[],missing=ids)
def write_json(path,x):path.write_text(json.dumps(x,indent=2))
def main():
 for x in [C,B,R]:x.mkdir(exist_ok=True,parents=True)
 qs=[(*f,*k) for f in FIELDS for k in CLASSES];catlog=[];frames=[]
 with cf.ThreadPoolExecutor(max_workers=6) as ex:
  jobs={ex.submit(cat,q):q for q in qs}
  for fut in cf.as_completed(jobs):
   df,log=fut.result();catlog.append(log);write_json(D/'catalogue_manifest.json',catlog)
   if not df.empty:frames.append(df)
 if not frames:raise RuntimeError('No catalogue sample')
 df=pd.concat(frames,ignore_index=True).sort_values(['field','class','random_index']);prev=pd.read_csv(ROOT/'01_data/development/sample.csv',dtype={'source_id':str})
 assert df.source_id.is_unique and not set(df.source_id)&set(prev.source_id);df.to_csv(D/'sample.csv',index=False);print('SELECTED',len(df),flush=True)
 # Moderate-size batches, stable deterministic order across both products.
 ids=df.source_id.to_list();jobs=[(ids[i:i+10],p,f'b{i//10:03d}') for i in range(0,len(ids),10) for p in PRODUCTS]
 logs=[]
 with cf.ThreadPoolExecutor(max_workers=6) as ex:
  futs=[ex.submit(batch,j) for j in jobs]
  for fut in cf.as_completed(futs):
   logs.append(fut.result());write_json(D/'batch_manifest.json',logs)
 # One independent smaller-batch retry for missing sources/products; never replace source selection.
 jobs=[]
 for p in PRODUCTS:
  remain=[sid for sid in ids if not (R/sid/(p+'.csv')).exists()]
  for i in range(0,len(remain),4):jobs.append((remain[i:i+4],p,f'retry{i//4:03d}'))
 with cf.ThreadPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(batch,j) for j in jobs]):
   logs.append(fut.result());write_json(D/'batch_manifest.json',logs)
 print('FINAL PAIRS',sum(all((R/sid/(p+'.csv')).exists() for p in PRODUCTS) for sid in ids),flush=True)
if __name__=='__main__':main()
