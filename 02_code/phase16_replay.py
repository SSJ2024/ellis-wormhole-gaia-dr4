"""Retrospective development only. Never count this replay as blind."""
import argparse,concurrent.futures as cf,traceback
from pathlib import Path
import numpy as np,pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase16_identifiability as P16
ROOT=F.ROOT;V=ROOT/'03_validation/phase16/development';P=ROOT/'03_validation/phase15'
def run(r):
 sid=str(r['source_id']);dat=ROOT/'01_data/phase13_hunt';F.D=dat
 s=F.Search(sid,1.,1.);c=P8.ccd_data(s,dat,sid)
 with np.load(ROOT/r['injection_path']) as x:
  z=P16.veto(s,sid,c,x['G_flux'],x['ccd_shift'],dat,r,V/'evidence'/f"{sid}_{r['trial']}")
 return {**{k:r[k] for k in ['source_id','trial','truth','field','group','p15r_strict_screened']},**z}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--witnesses-only',action='store_true');ap.add_argument('--workers',type=int,default=7);a=ap.parse_args()
 t=pd.read_csv(P/'scores.csv',dtype={'source_id':str},low_memory=False);t=t[t.p15r_strict_screened.eq(True)]
 if a.witnesses_only:t=t[t.truth.ne('ellis')]
 rows=[]
 with cf.ProcessPoolExecutor(max_workers=a.workers) as ex:
  fs={ex.submit(run,r):r for r in t.to_dict('records')}
  for f in cf.as_completed(fs):
   r=fs[f]
   try:z=f.result()
   except Exception as exc:z=dict(source_id=r['source_id'],trial=r['trial'],truth=r['truth'],p16_screened=False,p16_status='error',p16_error=repr(exc),trace=traceback.format_exc())
   rows.append(z);pd.DataFrame(rows).to_csv(V/('witnesses.csv' if a.witnesses_only else 'replay.csv'),index=False);print(z['source_id'],z['trial'],z['p16_status'],z.get('p16_tied_visit_gap'),z.get('p16_tied_delete_best_gap'),flush=True)
if __name__=='__main__':main()
