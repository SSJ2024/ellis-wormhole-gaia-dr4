"""Resume the stored source selection without reranking or re-requesting completed products."""
import hashlib,json,concurrent.futures as cf
import pandas as pd
from holdout_retrieve import D,R,PRODUCTS,batch,write_json
if __name__=='__main__':
 sample=pd.read_csv(D/'sample.csv',dtype={'source_id':str});jobs=[];logs=[]
 log=D/'resume_manifest.json'
 if log.exists():logs=json.loads(log.read_text())
 for p in PRODUCTS:
  need=[i for i in sample.source_id if not (R/i/(p+'.csv')).exists()]
  for start in range(0,len(need),5):
   ids=need[start:start+5];tag='resume_'+hashlib.sha256(','.join(ids).encode()).hexdigest()[:14];jobs.append((ids,p,tag))
 with cf.ThreadPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(batch,j) for j in jobs]):
   logs.append(fut.result());write_json(log,logs)
 print('COMPLETE PRODUCT PAIRS',sum(all((R/sid/(p+'.csv')).exists() for p in PRODUCTS) for sid in sample.source_id),flush=True)
