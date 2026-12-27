"""Prioritise missing partner products and new-field pairs, without selecting on fit outcomes."""
import hashlib,json,concurrent.futures as cf
import pandas as pd
from holdout_retrieve import ROOT,D,R,PRODUCTS,batch,write_json
if __name__=='__main__':
 s=pd.read_csv(ROOT/'03_validation/phase4/cohort.csv',dtype={'source_id':str});jobs=[];logs=[]
 log=D/'phase4_resume_manifest.json'
 if log.exists():logs=json.loads(log.read_text())
 def add(ids,p):
  for i in range(0,len(ids),5):
   k=ids[i:i+5];jobs.append((k,p,'p4_'+hashlib.sha256(','.join(k).encode()).hexdigest()[:14]))
 # Prioritize complete pairs from sources already having a product, then alternate both products in distinct field.
 for p in PRODUCTS:
  other=[x for x in PRODUCTS if x!=p][0]
  ids=[i for i in s.source_id if not (R/i/(p+'.csv')).exists() and (R/i/(other+'.csv')).exists()]
  add(ids,p)
 neither=[i for i in s.source_id if not any((R/i/(p+'.csv')).exists() for p in PRODUCTS)]
 for i in range(0,len(neither),5):
  for p in PRODUCTS:add(neither[i:i+5],p)
 print('JOBS',len(jobs),flush=True)
 with cf.ThreadPoolExecutor(max_workers=6) as ex:
  for fut in cf.as_completed([ex.submit(batch,j) for j in jobs]):
   logs.append(fut.result());write_json(log,logs)
 print('PHASE4 COMPLETE PAIRS',sum(all((R/sid/(p+'.csv')).exists() for p in PRODUCTS) for sid in s.source_id),flush=True)
