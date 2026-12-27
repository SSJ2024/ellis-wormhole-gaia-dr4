"""Phase 10 frozen fresh-source catalogue query and DataLink acquisition."""
import concurrent.futures as cf, json, pathlib
import pandas as pd
import phase7_catalogue as Q
import phase6_pilot as B
from holdout_retrieve import ROOT
V=ROOT/'03_validation/phase10'; D=ROOT/'01_data/phase10'; C=D/'catalogue'
Q.V=V;Q.D=D;Q.C=C
B.D=D;B.R=D/'raw';B.B=D/'batches';B.C=C;B.V=V
ST="gs.phot_variable_flag='NON_VARIABLE'"
ECL="gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class='ECL'"
VAR="gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('ECL','MICROLENSING')"
CELLS=[(f,k,ra,dec,12,ST,50_000_000) for f,ra,dec in [('F7',80.,-20.),('F8',285.,25.)] for k in ['stable_standard','stable_challenge']]+[('F7','eclipsing',80.,-20.,15,ECL,50_000_000),('F8','other_variable',285.,25.,15,VAR,50_000_000)]
query0=Q.query
def query(cell,limit):
 q=query0(cell,limit)
 if cell[1]=='stable_challenge':
  q=q.replace('gs.astrometric_matched_transits>=45 AND gs.ruwe<1.4','gs.astrometric_matched_transits>=30 AND gs.ruwe>=1.4 AND gs.ruwe<2.0')
 return q
Q.query=query
def denied(r):
 text=str(r.get('error','')).lower()
 return any(x in text for x in ['network is unreachable','name or service not known','temporary failure in name resolution','network policy','blocked by','http 403','http 407','proxy error','connection refused','permission denied'])
def acquire_cell(cell):
 seq=[]
 for limit in [50_000_000,500_000_000,None]:
  r=Q.one(cell,limit);seq.append(dict(r))
  if r['status']=='submit_failed' and not denied(r):
   r=Q.one(cell,limit);seq.append(dict(r))
  if r['status']!='short_prefix':break
 return seq
def main():
 prior={'4511290951726598656'}
 for p in (ROOT/'01_data').glob('*/sample.csv'):
  if p.parent!=D:prior.update(pd.read_csv(p,dtype={'source_id':str}).source_id)
 with cf.ThreadPoolExecutor(max_workers=4) as pool:
  fs=[pool.submit(acquire_cell,z) for z in CELLS];logs=[]
  for fut in cf.as_completed(fs):
   l=fut.result();logs.extend(l);Q.save(V/'catalogue_manifest.json',logs)
   print('CATALOGUE',l[-1]['field'],l[-1]['group'],l[-1]['status'],l[-1].get('n'),l[-1].get('error',''),flush=True)
 frames=[]
 for f,k,*_ in CELLS:
  p=C/f'{f}_{k}.csv'
  if p.exists():
   t=pd.read_csv(p,dtype={'source_id':str});t['field']=f;t['group']=k;t['previously_seen']=t.source_id.isin(prior);frames.append(t)
 t=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame(columns=['source_id','field','group','previously_seen'])
 assert t.source_id.is_unique
 t.to_csv(D/'sample.csv',index=False)
 ids=t.loc[t.previously_seen==False,'source_id'].tolist()
 products=['epoch_photometry','epoch_astrometry']; logs=[]
 jobs=[(ids[i:i+5],p) for i in range(0,len(ids),5) for p in products]
 def run_jobs(jobs):
  with cf.ThreadPoolExecutor(max_workers=6) as pool:
   for fut in cf.as_completed([pool.submit(B.batch,j) for j in jobs]):
    logs.append(fut.result());Q.save(V/'real'/'batch_manifest.json',logs)
 run_jobs(jobs)
 received={(x['source_id'],r['product']) for r in logs for x in r['received']}
 if not logs or not all(denied(r) for r in logs):
  jobs=[]
  for p in products:
   rem=[i for i in ids if (i,p) not in received]
   jobs.extend((rem[i:i+3],p) for i in range(0,len(rem),3))
  run_jobs(jobs)
 Q.save(V/'real'/'batch_manifest.json',logs)
 received={(x['source_id'],r['product']) for r in logs for x in r['received']}
 audit=[dict(source_id=r.source_id,field=r.field,group=r.group,previously_seen=r.previously_seen,has_phot=(r.source_id,'epoch_photometry') in received,has_ast=(r.source_id,'epoch_astrometry') in received) for r in t.itertuples(index=False)]
 pd.DataFrame(audit,columns=['source_id','field','group','previously_seen','has_phot','has_ast']).to_csv(V/'real'/'acquisition_audit.csv',index=False)
 print('SELECTED',len(ids),'COMPLETE',sum(a['has_phot'] and a['has_ast'] and not a['previously_seen'] for a in audit),flush=True)
if __name__=='__main__':main()
