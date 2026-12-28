"""One bounded final retrieval pass on the fixed fresh sample, pairing first.
No substitutions; existing receipts with matching bytes are not re-requested.
"""
import argparse,concurrent.futures as cf,hashlib,json,time
import pandas as pd
import phase6_pilot as B
import phase7_catalogue as Q
from phase16_acquire import ROOT,D,V
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--budget',type=int,default=720);a=ap.parse_args();end=time.monotonic()+a.budget
 B.ROOT=ROOT;B.D=D;B.R=D/'raw';B.B=D/'batches';B.C=D/'catalogue';B.V=V
 s=pd.read_csv(V/'selected_full_sample.csv',dtype={'source_id':str});ids=s.loc[s.field.ne('R06')&~s.previously_seen,'source_id'].tolist()
 names=('batch_manifest.json','remaining_batch_manifest.json','paired_priority_manifest.json','unpaired_retry_manifest.json')
 p=V/names[-1];logs=json.loads(p.read_text()) if p.exists() else []
 products=set()
 for n in names:
  f=V/n
  if not f.exists():continue
  for b in json.loads(f.read_text()):
   for r in b.get('received',[]):
    path=ROOT/r['file']
    if path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest()==r['sha256']:products.add((r['source_id'],b['product']))
 jobs=[]
 for tranche in (True,False):
  for prod,other in [('epoch_astrometry','epoch_photometry'),('epoch_photometry','epoch_astrometry')]:
   rem=[sid for sid in ids if (sid,prod) not in products and ((sid,other) in products)==tranche]
   jobs += [(rem[j:j+5],prod) for j in range(0,len(rem),5)]
 print('FINAL RETRY missing',sum(len(x[0]) for x in jobs),'batches',len(jobs),flush=True)
 def run(j):
  if time.monotonic()>end:return None
  time.sleep(.3);return B.batch(j)
 with cf.ThreadPoolExecutor(max_workers=3) as ex:
  for f in cf.as_completed([ex.submit(run,j) for j in jobs]):
   r=f.result()
   if r:logs.append(r);Q.save(p,logs)
 print('FINAL RETRY DONE',len(logs),'batches',sum(len(r.get('received',[])) for r in logs),'new products',flush=True)
if __name__=='__main__':main()
