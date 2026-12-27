"""Concurrent catalogue-driven acquisition and scoring, with immutable sample and bounded retry."""
import concurrent.futures as cf, hashlib,json,time, argparse
import pandas as pd
from phase7_catalogue import D,V,ROOT,CELLS,save,update
import phase6_pilot as B
from phase7_score import score
B.D=D;B.V=V;B.R=D/'raw';B.B=D/'batches';B.C=D/'catalogue'
PRODUCTS=['epoch_photometry','epoch_astrometry']
def read(path):
 return pd.read_csv(path,dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str}).to_dict('records') if path.exists() else []
def write(path,rows,columns):
 t=path.with_suffix('.tmp');pd.DataFrame(rows,columns=list(rows[0]) if rows and all(set(r)<=set(rows[0]) for r in rows) else None).to_csv(t,index=False) if rows else pd.DataFrame(columns=columns).to_csv(t,index=False);t.replace(path)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--watch',type=int,default=480);ap.add_argument('--no-retry',action='store_true');args=ap.parse_args()
 manifest=V/'batch_manifest.json';log=json.loads(manifest.read_text()) if manifest.exists() else []
 ingr=read(V/'ingest.csv');scores=read(V/'scores.csv');done={r['source_id'] for r in ingr};attempts={};received=set()
 for l in log:
  for sid in l['requested']:attempts[(sid,l['product'])]=attempts.get((sid,l['product']),0)+1
  for z in l['received']:received.add((z['source_id'],l['product']))
 pending={};fits={};submitted=set();deadline=time.monotonic()+args.watch
 # All first attempts are fixed to cells and rank order, with balanced product submission.
 with cf.ThreadPoolExecutor(max_workers=6) as net,cf.ProcessPoolExecutor(max_workers=5) as cpu:
  while True:
   cat=pd.read_csv(D/'sample.csv',dtype={'source_id':str}) if (D/'sample.csv').exists() else pd.DataFrame(columns=['source_id','field','group','previously_seen']);ids=cat.loc[cat.previously_seen.eq(False),'source_id'].tolist()
   for (field,kind),g in cat.loc[cat.previously_seen.eq(False)].groupby(['field','group'],sort=False):
    ss=g.source_id.tolist()
    for i in range(0,len(ss),5):
     for prod in PRODUCTS:
      todo=[sid for sid in ss[i:i+5] if (sid,prod) not in received and (sid,prod) not in submitted and attempts.get((sid,prod),0)==0]
      if todo:
       for sid in todo:submitted.add((sid,prod))
       pending[net.submit(B.batch,(todo,prod))]=(todo,prod)
   for fut in list(pending):
    if not fut.done():continue
    todo,prod=pending.pop(fut);l=fut.result();log.append(l);save(manifest,log)
    for sid in todo:attempts[(sid,prod)]=attempts.get((sid,prod),0)+1;submitted.discard((sid,prod))
    for rec in l['received']:received.add((rec['source_id'],prod))
   for sid in ids:
    if sid not in done and sid not in fits.values() and all((sid,p) in received for p in PRODUCTS):
     fits[cpu.submit(score,sid,D,V/'evidence')]=sid
   for fut in list(fits):
    if not fut.done():continue
    sid=fits.pop(fut)
    try:i,r=fut.result()
    except Exception as e:i,r=dict(source_id=sid,status='worker_failure',error=repr(e)),None
    ingr.append(i);done.add(sid)
    if r is not None:scores.append(r)
    write(V/'ingest.csv',ingr,['source_id','status']);write(V/'scores.csv',scores,['source_id','old_final_flag','wide_after_orbit'])
    print('SCORE',len(scores),sid,i['status'],r and (r['old_final_flag'],r['wide_after_orbit']),flush=True)
   catlogs=V/'catalogue_manifest.json';finished=catlogs.exists() and len({(x['field'],x['group']) for x in json.loads(catlogs.read_text())})==len(CELLS)
   expired=time.monotonic()>deadline
   if (expired or finished) and not pending:
    if not args.no_retry:
     for prod in PRODUCTS:
      todo=[sid for sid in ids if (sid,prod) not in received and (sid,prod) not in submitted and attempts.get((sid,prod),0)==1]
      for k in range(0,len(todo),3):
       chunk=todo[k:k+3]
       for sid in chunk:submitted.add((sid,prod))
       pending[net.submit(B.batch,(chunk,prod))]=(chunk,prod)
    if not pending and not fits and all(sid in done or not all((sid,p) in received for p in PRODUCTS) for sid in ids):break
   time.sleep(1.2)
 print('FINAL',len(ids),'eligible selected',len(scores),'scored',sum(x['old_final_flag'] for x in scores),'original surviving',sum(x['wide_after_orbit'] for x in scores),'expanded+orbit surviving',flush=True)
 if not (V/'scores.csv').exists():write(V/'scores.csv',[],['source_id','old_final_flag','wide_after_orbit'])
 if not (V/'ingest.csv').exists():write(V/'ingest.csv',[],['source_id','status'])
 if not manifest.exists():save(manifest,[])
if __name__=='__main__':main()
