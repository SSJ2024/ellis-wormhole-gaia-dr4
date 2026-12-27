"""Continue missing frozen catalogue cells, preserving Phase 1–4 selections."""
import concurrent.futures as cf, hashlib, csv, json, io, urllib.parse, time
import pandas as pd
from holdout_retrieve import ROOT,D,C,R,FIELDS,CLASSES,PRODUCTS,TAP,batch,get
V=ROOT/'03_validation/phase5'
def query(q):
 u=TAP+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
 raw=get(u,tries=1,timeout=50)
 d=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str})
 assert 'source_id' in d and d.source_id.is_unique
 return d,raw,u
def task(j):
 field,ra,dec,kind,n,clause=j
 stem=f'{field}_{kind}'; p=C/f'{stem}.csv'; log=dict(field=field,control_class=kind,target=n,attempts=[])
 assert not p.exists()
 cols='gs.source_id,gs.ra,gs.dec,gs.phot_g_mean_mag,gs.ruwe,gs.astrometric_matched_transits,gs.phot_variable_flag,gs.phot_variable_best_class,gs.random_index'
 cond=f"1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',{ra},{dec},2.0)) AND gs.phot_g_mean_mag BETWEEN 15 AND 19 AND gs.astrometric_matched_transits>=45 AND gs.ruwe<1.4 AND {clause}"
 q=f"SELECT TOP {n} {cols} FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id WHERE {cond} AND sf.has_epoch_photometry='true' AND sf.has_epoch_astrometry='true' ORDER BY gs.random_index"
 try:
  d,raw,url=query(q);log['attempts'].append(dict(method='join',query=q,status='ok',url=url));p.write_bytes(raw)
 except Exception as e:
  log['attempts'].append(dict(method='join',query=q,status='failed',error=repr(e)))
  # Equivalent, ranked prefix with flags. Accept only if we have the complete top-n valid selection.
  q=f"SELECT TOP {n*4} {cols} FROM gaiadr4.gaia_source AS gs WHERE {cond} ORDER BY gs.random_index"
  try:
   d,raw,url=query(q); (C/f'{stem}_p5_preselection.csv').write_bytes(raw);log['attempts'].append(dict(method='ranked_prefix',query=q,status='ok',url=url,n=len(d)))
   if len(d):
    q2=f"SELECT source_id,has_epoch_photometry,has_epoch_astrometry FROM gaiadr4.all_source_flags WHERE source_id IN ({','.join(d.source_id.tolist())})"
    fl,raw,u=query(q2);(C/f'{stem}_p5_flags.csv').write_bytes(raw);assert set(fl.source_id)==set(d.source_id)
    yes=lambda x:x.astype(str).str.lower().isin(['true','1','t'])
    valid=set(fl.loc[yes(fl.has_epoch_photometry)&yes(fl.has_epoch_astrometry),'source_id'])
    orig=len(d);d=d[d.source_id.isin(valid)]
    if len(d)<n and orig==n*4:raise ValueError('Cannot establish complete leading eligible sample')
    d=d.head(n);log['attempts'].append(dict(method='flags',query=q2,status='ok',url=u,n=len(d)))
   d.to_csv(p,index=False)
  except Exception as f:
   log['attempts'].append(dict(method='equivalent_fallback',status='failed',error=repr(f)));log['status']='failed';print('P5 CAT FAILED',stem,repr(f),flush=True);return log
 log.update(status='ok',n=len(d),sha256=hashlib.sha256(p.read_bytes()).hexdigest());print('P5 CAT OK',stem,len(d),flush=True);return log
def save(path,x):
 t=path.with_suffix('.tmp');t.write_text(json.dumps(x,indent=2));t.replace(path)
def update_sample():
 base=pd.read_csv(V/'prior_88.csv',dtype={'source_id':str});dfs=[]
 for f,*_ in FIELDS:
  for k,*_ in CLASSES:
   if not ((base.field==f)&(base['class']==k)).any():
    p=C/f'{f}_{k}.csv'
    if p.exists():
     h=pd.read_csv(p,dtype={'source_id':str});h['field']=f;h['class']=k;dfs.append(h)
 new=pd.concat(dfs,ignore_index=True) if dfs else base.iloc[:0].copy()
 new=new.sort_values(['field','class','random_index'])
 assert new.source_id.is_unique and not set(new.source_id)&set(base.source_id)
 t=V/'cohort.tmp';new.to_csv(t,index=False);t.replace(V/'cohort.csv')
 # cohort recorded before scoring; rows from all completed cell selections.
 t=D/'sample.p5tmp';pd.concat([base,new],ignore_index=True).sort_values(['field','class','random_index']).to_csv(t,index=False);t.replace(D/'sample.csv')
 return new
def retrieval_jobs(ids,tag):
 for i in range(0,len(ids),5):
  k=ids[i:i+5]
  for p in PRODUCTS:
   todo=[sid for sid in k if not (R/sid/(p+'.csv')).exists()]
   if todo:yield (todo,p,tag+hashlib.sha256(','.join(todo).encode()).hexdigest()[:14])
if __name__=='__main__':
 logs=[];b_logs=[]
 if (V/'catalogue_manifest.json').exists():logs=json.loads((V/'catalogue_manifest.json').read_text())
 if (V/'batch_manifest.json').exists():b_logs=json.loads((V/'batch_manifest.json').read_text())
 qs=[(*f,*k) for f in FIELDS for k in CLASSES if not (C/f'{f[0]}_{k[0]}.csv').exists()]
 with cf.ThreadPoolExecutor(max_workers=4) as cats,cf.ThreadPoolExecutor(max_workers=5) as getdata:
  pending={cats.submit(task,q):q for q in qs};data={};submitted=set()
  while pending or data:
   for fut in list(pending):
    if not fut.done():continue
    j=pending.pop(fut);logs.append(fut.result());save(V/'catalogue_manifest.json',logs)
    new=update_sample()
    for job in retrieval_jobs(new.source_id.tolist(),'p5_'):
     key=(tuple(job[0]),job[1])
     # Submit product exactly once, not even if new cell changes sorted grouping.
     todo=[sid for sid in job[0] if (sid,job[1]) not in submitted]
     if todo:
      k=(todo,job[1],'p5_'+hashlib.sha256(','.join(todo).encode()).hexdigest()[:14])
      data[getdata.submit(batch,k)]=k
      submitted.update((sid,job[1]) for sid in todo)
   for fut in list(data):
    if fut.done():
     data.pop(fut);b_logs.append(fut.result());save(V/'batch_manifest.json',b_logs)
   if pending or data:time.sleep(1)
 new=update_sample()
 print('P5 SELECTED',len(new),'complete pairs',sum(all((R/sid/(p+'.csv')).exists() for p in PRODUCTS) for sid in new.source_id),flush=True)
