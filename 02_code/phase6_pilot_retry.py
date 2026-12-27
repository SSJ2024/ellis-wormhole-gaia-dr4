"""One missing-product retry, preserving original ranked sample and frozen fitted results."""
import argparse,concurrent.futures as cf,json
import pandas as pd
from phase6_pilot import D,V,R,PRODUCTS,batch,score,savej
def read(p):return pd.read_csv(p,dtype={'source_id':str,'drop_transit':str})
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--score-only',action='store_true');ap.add_argument('--preliminary',action='store_true');ap.add_argument('--completed-failures-only',action='store_true');ap.add_argument('--download-only',action='store_true');args=ap.parse_args()
 ids=read(D/'sample.csv').source_id.tolist()
 if not (args.score_only or args.preliminary):
  jobs=[]
  failed=set()
  if args.completed_failures_only:
   for entry in json.loads((V/'pilot_batch_manifest.json').read_text()):
    failed.update((sid,entry['product']) for sid in entry['missing'])
  for prod in PRODUCTS:
   left=[sid for sid in ids if not (R/sid/f'{prod}.csv').exists() and (not args.completed_failures_only or (sid,prod) in failed)]
   jobs.extend((left[i:i+3],prod) for i in range(0,len(left),3))
  path=V/'pilot_retry_manifest.json';logs=json.loads(path.read_text()) if path.exists() else []
  with cf.ThreadPoolExecutor(max_workers=3) as ex:
   for fut in cf.as_completed([ex.submit(batch,j) for j in jobs]):
    logs.append(fut.result());savej(path,logs)
  savej(path,logs)
 if args.download_only:return
 pair=[sid for sid in ids if all((R/sid/f'{p}.csv').exists() for p in PRODUCTS)]
 ingpath=V/('pilot_preliminary_ingest.csv' if args.preliminary else 'pilot_ingest.csv')
 scorepath=V/('pilot_preliminary_scores.csv' if args.preliminary else 'pilot_scores.csv')
 ing=read(ingpath).to_dict('records') if ingpath.exists() else [];rows=read(scorepath).to_dict('records') if scorepath.exists() else []
 done={r['source_id'] for r in ing}
 with cf.ProcessPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(score,sid) for sid in pair if sid not in done]):
   a,r=fut.result();ing.append(a)
   if r is not None:rows.append(r)
   pd.DataFrame(ing).to_csv(ingpath,index=False)
   pd.DataFrame(rows,columns=list(rows[0]) if rows else ['source_id','ellis_flag','robust_flag','final_flag']).to_csv(scorepath,index=False)
   print('RETRY FIT',a['source_id'],a['status'],r and r['final_flag'],flush=True)
 print('RETRY DONE',len(pair),len(rows),sum(r['final_flag'] for r in rows),flush=True)
if __name__=='__main__':main()
