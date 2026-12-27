"""Retrospective Phase 6 re-evaluation and separate incomplete-source follow-up."""
import concurrent.futures as cf, argparse, shutil, json, hashlib
import pandas as pd,numpy as np
from phase7_score import ROOT,V,score
from phase7_acquire import write,read
from phase7_catalogue import save
import phase6_pilot as B
P=ROOT/'01_data/pilot';F=ROOT/'01_data/phase7_followup';R=V/'retrospective';S=V/'pilot_followup'
def run(ids,dat,out):
 ing=read(out/'ingest.csv');rows=read(out/'scores.csv');done={r['source_id'] for r in ing}
 with cf.ProcessPoolExecutor(max_workers=5) as ex:
  for fut in cf.as_completed([ex.submit(score,x,dat,out/'evidence') for x in ids if x not in done]):
   a,b=fut.result();ing.append(a)
   if b is not None:rows.append(b)
   write(out/'ingest.csv',ing,['source_id','status']);write(out/'scores.csv',rows,['source_id','old_final_flag','wide_after_orbit'])
   print('BRIDGE',out.name,len(rows),a['source_id'],a['status'],b and (b['old_final_flag'],b['wide_after_orbit']),flush=True)
 if not (out/'ingest.csv').exists():write(out/'ingest.csv',[],['source_id','status'])
 if not (out/'scores.csv').exists():write(out/'scores.csv',[],['source_id','old_final_flag','wide_after_orbit'])
 return rows
def retrospective():
 previous=pd.read_csv(ROOT/'03_validation/phase6/pilot_scores.csv',dtype={'source_id':str});assert len(previous)==45
 rows=run(previous.source_id.tolist(),P,R)
 d=pd.DataFrame(rows).merge(previous,on='source_id',validate='one_to_one')
 for k in ['delta','point_chi2','ellis_chi2','ellis_improvement']:
  assert np.allclose(d['old_'+k],d[k],rtol=1e-9,atol=1e-6)
 for k in ['ellis_flag','robust_flag','final_flag']:assert (d['old_'+k]==d[k]).all()
 print('BRIDGE VERIFIED',len(d),'original scores agree exactly within numerical tolerance',flush=True)
def followup():
 prior=pd.read_csv(P/'sample.csv',dtype={'source_id':str});old=pd.read_csv(ROOT/'03_validation/phase6/pilot_scores.csv',dtype={'source_id':str});missing=prior[~prior.source_id.isin(old.source_id)]
 assert len(missing)==3 and (missing.group=='stable_control').all()
 missing.to_csv(F/'sample.csv',index=False)
 for sid in missing.source_id:
  dst=F/'raw'/sid;dst.mkdir(parents=True,exist_ok=True);shutil.copy2(P/'raw'/sid/'epoch_photometry.csv',dst/'epoch_photometry.csv')
  assert hashlib.sha256((dst/'epoch_photometry.csv').read_bytes()).hexdigest()==hashlib.sha256((P/'raw'/sid/'epoch_photometry.csv').read_bytes()).hexdigest()
 B.D=F;B.V=S;B.R=F/'raw';B.B=F/'batches';B.C=F/'catalogue'
 log=B.batch((missing.source_id.tolist(),'epoch_astrometry'));save(S/'batch_manifest.json',[log])
 ids=[x['source_id'] for x in log['received']]
 print('FOLLOWUP PAIRED',len(ids),flush=True)
 run(ids,F,S)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--followup',action='store_true');args=ap.parse_args()
 if args.followup:followup()
 else:retrospective()
