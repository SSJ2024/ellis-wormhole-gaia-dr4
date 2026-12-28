"""Phase 16 prospectively frozen stable and variable fields; never replace missing sources."""
from pathlib import Path
import argparse,hashlib,json,time,concurrent.futures as cf
import pandas as pd
import phase7_catalogue as Q
import phase6_pilot as B
import phase13b_acquire as A
import dev_prepare as P
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'01_data/phase16_fresh';V=ROOT/'03_validation/phase16/acquisition'
FIELDS=[('R01',105,-75),('R02',300,75),('R03',0,30),('R04',300,-75),('R05',150,0),('R06',255,15)]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--budget',type=int,default=900);ap.add_argument('--skip-catalogue',action='store_true');a=ap.parse_args();end=time.time()+a.budget
 for p in [D/'catalogue',D/'raw',D/'batches',D/'derived',V/'jobs']:p.mkdir(parents=True,exist_ok=True)
 Q.ROOT=ROOT;Q.V=V;Q.D=D;Q.C=D/'catalogue';Q.query=A.build_query
 B.ROOT=ROOT;B.D=D;B.R=D/'raw';B.B=D/'batches';B.C=D/'catalogue';B.V=V
 cells=[(f,g,r,d,n,clause,50_000_000) for f,r,d in FIELDS for g,n,clause in [('stable',10,"gs.phot_variable_flag='NON_VARIABLE'"),('unclassified',5,"gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL")]]
 logs=json.loads((V/'catalogue_manifest.json').read_text()) if (V/'catalogue_manifest.json').exists() else []
 def fetch(x):
  for prefix in (50_000_000,500_000_000,None):
   if time.time()>end:return []
   y=Q.one(x,prefix)
   if y['status']=='terminal_error':
    # Same query, one explicit redo without replacing target selection.
    label=str(prefix) if prefix else 'full';p=V/'jobs'/f'{x[0]}_{x[1]}_{label}.json'
    if p.exists():
     old=p.with_name(p.stem+'_first_attempt.json')
     if not old.exists():p.rename(old);y=Q.one(x,prefix)
   if y['status']=='short_prefix':continue
   return [y]
  return [y]
 if not a.skip_catalogue:
  with cf.ThreadPoolExecutor(max_workers=3) as ex:
   for x in cf.as_completed([ex.submit(fetch,z) for z in cells if not (D/'catalogue'/f'{z[0]}_{z[1]}.csv').exists()]):
    logs+=x.result();Q.save(V/'catalogue_manifest.json',logs)
 prior=set()
 for p in (ROOT/'01_data').glob('*/sample.csv'):
  if p.parent!=D:prior.update(pd.read_csv(p,dtype={'source_id':str}).source_id)
 fs=[]
 for f,_,_ in FIELDS:
  for g in ('stable','unclassified'):
   p=D/'catalogue'/f'{f}_{g}.csv'
   if not p.exists():continue
   t=pd.read_csv(p,dtype={'source_id':str});t['field']=f;t['group']=g;t['previously_seen']=t.source_id.isin(prior);fs.append(t)
 if not fs:print('NO SELECTED',flush=True);return
 t=pd.concat(fs,ignore_index=True);assert t.source_id.is_unique
 if (D/'sample.csv').exists():
  old=pd.read_csv(D/'sample.csv',dtype={'source_id':str});assert set(old.source_id)<=set(t.source_id);assert all(set(old[old.field==f].source_id)==set(t[t.field==f].source_id) for f in old.field.unique())
 t.to_csv(D/'sample.csv',index=False);ids=t.loc[~t.previously_seen,'source_id'].tolist();print('SELECTED',len(t),'overlap',int(t.previously_seen.sum()),flush=True)
 p=V/'batch_manifest.json';logs=json.loads(p.read_text()) if p.exists() else []
 prods=['epoch_photometry','epoch_astrometry']
 for size in (5,3,2):
  received={(x['source_id'],r['product']) for r in logs for x in r.get('received',[])}
  jobs=[]
  for prod in prods:
   rem=[i for i in ids if (i,prod) not in received];jobs += [(rem[j:j+size],prod) for j in range(0,len(rem),size)]
  if time.time()>end or not jobs:break
  def run(j):
   if time.time()>end:return None
   time.sleep(.3);return B.batch(j)
  with cf.ThreadPoolExecutor(max_workers=2) as ex:
   for x in cf.as_completed([ex.submit(run,j) for j in jobs]):
    r=x.result()
    if r:logs.append(r);Q.save(p,logs)
  print('BATCH PASS',size,flush=True)
 products={(x['source_id'],r['product']):x for r in logs for x in r.get('received',[])}
 acq=t[['source_id','field','group','previously_seen']].copy()
 for name,prod in [('has_phot','epoch_photometry'),('has_ast','epoch_astrometry')]:
  acq[name]=acq.source_id.map(lambda sid:(sid,prod) in products)
 acq.to_csv(V/'acquisition_audit.csv',index=False)
 ing=V/'ingest.csv';rows=pd.read_csv(ing,dtype={'source_id':str}).to_dict('records') if ing.exists() else [];done={r['source_id'] for r in rows if r['status']=='ok'}
 P.D=D;P.R=D/'raw';P.O=D/'derived'
 for sid in ids:
  if sid in done or not all((sid,prod) in products for prod in prods):continue
  for prod in prods:
   rec=products[sid,prod];assert hashlib.sha256((ROOT/rec['file']).read_bytes()).hexdigest()==rec['sha256']
  try:r=P.process(sid)
  except Exception as exc:r=dict(source_id=sid,status='error',error=repr(exc))
  rows=[q for q in rows if q['source_id']!=sid]+[r];pd.DataFrame(rows).to_csv(ing,index=False)
 print('ACQ',len(ids),'paired',int((acq.has_ast&acq.has_phot).sum()),'ingest',sum(r['status']=='ok' for r in rows),flush=True)
if __name__=='__main__':main()
