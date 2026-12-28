"""Acquire the other 75 preselected IDs, separate logs from R06 concurrent retrieval."""
from pathlib import Path
import argparse,time,concurrent.futures as cf,json,hashlib,shutil
import pandas as pd
import phase6_pilot as B
import dev_prepare as P
import phase7_catalogue as Q
from phase16_acquire import ROOT,D,V
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--budget',type=int,default=720);a=ap.parse_args();end=time.time()+a.budget
 for f in sorted((V/'minimal_all/catalogue').glob('*.csv')):
  if f.name.endswith('_stable.csv') or f.name.endswith('_unclassified.csv'):shutil.copy2(f,D/'catalogue'/f.name)
 fs=[]
 for f in sorted((D/'catalogue').glob('*.csv')):
  stem=f.stem
  if not stem.endswith(('_stable','_unclassified')):continue
  t=pd.read_csv(f,dtype={'source_id':str});field,group=stem.split('_',1);t['field']=field;t['group']=group;fs.append(t)
 s=pd.concat(fs,ignore_index=True);assert len(s)==90 and s.source_id.is_unique
 prior=set()
 for p in (ROOT/'01_data').glob('*/sample.csv'):
  if p.parent!=D:prior.update(pd.read_csv(p,dtype={'source_id':str}).source_id)
 s['previously_seen']=s.source_id.isin(prior)
 s.to_csv(V/'selected_full_sample.csv',index=False);ids=s.loc[s.field.ne('R06')&~s.previously_seen,'source_id'].tolist()
 print('selected all',len(s),'remaining nonoverlap',len(ids),'overlap',s.previously_seen.sum(),flush=True)
 B.ROOT=ROOT;B.D=D;B.R=D/'raw';B.B=D/'batches';B.C=D/'catalogue';B.V=V
 p=V/'remaining_batch_manifest.json';logs=json.loads(p.read_text()) if p.exists() else []
 for size in (5,3,2):
  received={(x['source_id'],r['product']) for r in logs for x in r.get('received',[])}
  jobs=[]
  for prod in ('epoch_photometry','epoch_astrometry'):
   rem=[i for i in ids if (i,prod) not in received];jobs += [(rem[j:j+size],prod) for j in range(0,len(rem),size)]
  if time.time()>end or not jobs:break
  def run(j):
   if time.time()>end:return None
   time.sleep(.3);return B.batch(j)
  with cf.ThreadPoolExecutor(max_workers=2) as ex:
   for f in cf.as_completed([ex.submit(run,j) for j in jobs]):
    r=f.result()
    if r:logs.append(r);Q.save(p,logs)
  print('REMAINING BATCH PASS',size,flush=True)
 products={(x['source_id'],r['product']):x for r in logs for x in r.get('received',[])}
 acq=s[s.field.ne('R06')][['source_id','field','group','previously_seen']].copy()
 for name,prod in [('has_phot','epoch_photometry'),('has_ast','epoch_astrometry')]:acq[name]=acq.source_id.map(lambda sid:(sid,prod) in products)
 acq.to_csv(V/'remaining_acquisition_audit.csv',index=False)
 ing=V/'remaining_ingest.csv';rows=pd.read_csv(ing,dtype={'source_id':str}).to_dict('records') if ing.exists() else [];done={r['source_id'] for r in rows if r['status']=='ok'}
 P.D=D;P.R=D/'raw';P.O=D/'derived'
 for sid in ids:
  if sid in done or not all((sid,prod) in products for prod in ('epoch_photometry','epoch_astrometry')):continue
  for prod in ('epoch_photometry','epoch_astrometry'):
   rec=products[sid,prod];assert hashlib.sha256((ROOT/rec['file']).read_bytes()).hexdigest()==rec['sha256']
  try:r=P.process(sid)
  except Exception as exc:r=dict(source_id=sid,status='error',error=repr(exc))
  rows=[q for q in rows if q['source_id']!=sid]+[r];pd.DataFrame(rows).to_csv(ing,index=False)
 print('REMAINING ACQ',len(ids),'paired',int((acq.has_ast&acq.has_phot).sum()),'ingest',sum(r['status']=='ok' for r in rows),flush=True)
if __name__=='__main__':main()
