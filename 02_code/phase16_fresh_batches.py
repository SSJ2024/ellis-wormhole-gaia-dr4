"""Run predeclared fresh pilot by acquisition batch, preserving immutable locks."""
import argparse,sys,json
from pathlib import Path
import pandas as pd
import phase16_blind as B
from phase16_fresh import TRIALS
from phase14_calibrate import atomic_csv,sha
ROOT=B.ROOT;BASE=ROOT/'03_validation/phase16/fresh';A=ROOT/'03_validation/phase16/acquisition';D=ROOT/'01_data/phase16_fresh'
def build(name):
 V=BASE/name;V.mkdir(parents=True,exist_ok=True)
 if (V/'draws.csv').exists():raise ValueError('batch already locked')
 s=pd.read_csv(A/'selected_full_sample.csv',dtype={'source_id':str})
 s=s[s.field.eq('R06') if name=='R06' else s.field.ne('R06')].copy()
 ip=A/('ingest.csv' if name=='R06' else 'remaining_ingest.csv')
 i=pd.read_csv(ip,dtype={'source_id':str}) if ip.exists() else pd.DataFrame(columns=['source_id','status'])
 prev=set()
 for p in (ROOT/'01_data').glob('*/sample.csv'):
  if p.parent!=D:prev.update(pd.read_csv(p,dtype={'source_id':str}).source_id)
 prev.update(pd.read_csv(ROOT/'03_validation/phase16/blind/cadences.csv',dtype={'source_id':str}).source_id)
 s['previous_source_overlap']=s.source_id.isin(prev)
 s['paired_ingested']=s.source_id.isin(i.loc[i.status.eq('ok'),'source_id'])
 atomic_csv(s,V/'coverage.csv');c=s[~s.previous_source_overlap&s.paired_ingested].copy()
 c['data_dir']='01_data/phase16_fresh';c['origin']='fresh_'+c.group
 if not len(c):print('NO COMPLETE SOURCES',name);return
 B.V=V;B.build(c)
 d=pd.read_csv(V/'draws.csv',dtype={'source_id':str,'trial':str},low_memory=False);d=d[d.trial.isin(TRIALS)].copy()
 assert len(d)==14*len(c) and (d.truth=='ellis').sum()==3*len(c)
 atomic_csv(d,V/'draws.csv');(V/'draws_manifest.json').write_text(json.dumps(dict(sources=len(c),draws=len(d),sha256=sha(V/'draws.csv'),cadences_sha256=sha(V/'cadences.csv')),indent=2)+'\n')
 ps=[ROOT/'03_validation/phase16/FRESH_PROTOCOL.md',V/'cadences.csv',V/'draws.csv',V/'coverage.csv',ROOT/'02_code/phase16_fresh.py',ROOT/'02_code/phase16_fresh_batches.py',A/'selected_full_sample.csv']
 orig=(ROOT/'03_validation/phase16/blind/LOCK.sha256').read_text()
 (V/'LOCK.sha256').write_text(orig+''.join(f'{sha(p)}  {p.relative_to(ROOT)}\n' for p in ps))
 print('FRESH LOCKED',name,len(c),'sources',len(d),'trials',flush=True)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--batch',choices=['R06','R01_R05'],required=True);ap.add_argument('--draw-only',action='store_true');ap.add_argument('--workers',type=int,default=2);ap.add_argument('--budget',type=int,default=3600);a=ap.parse_args()
 if a.draw_only:build(a.batch);return
 B.V=BASE/a.batch;sys.argv=[sys.argv[0],'--workers',str(a.workers),'--budget',str(a.budget)];B.main()
if __name__=='__main__':main()
