"""Freeze and score separate genuinely new-cadence focused pilot."""
import argparse,hashlib,json,sys
from pathlib import Path
import pandas as pd
import phase16_blind as B
from phase14_calibrate import atomic_csv,sha
ROOT=B.ROOT;V=ROOT/'03_validation/phase16/fresh';A=ROOT/'03_validation/phase16/acquisition';D=ROOT/'01_data/phase16_fresh'
TRIALS=['r4_ellis','r5_ellis','r6_ellis','r4_point','r5_point','r6_point','multivisit_confound','multivisit_replica','asym_multivisit','asym_multivisit_scan','multivisit_common_visit','photocentre_blend','point_r5_scan3','eclipse_blend']
def build():
 s=pd.read_csv(D/'sample.csv',dtype={'source_id':str});i=pd.read_csv(A/'ingest.csv',dtype={'source_id':str})
 assert s.source_id.is_unique
 prev=set()
 for p in (ROOT/'01_data').glob('*/sample.csv'):
  if p.parent!=D:prev.update(pd.read_csv(p,dtype={'source_id':str}).source_id)
 prior=set(pd.read_csv(ROOT/'03_validation/phase16/blind/cadences.csv',dtype={'source_id':str}).source_id)
 s['previous_source_overlap']=s.source_id.isin(prev|prior)
 s['paired_ingested']=s.source_id.isin(i.loc[i.status.eq('ok'),'source_id'])
 atomic_csv(s,V/'coverage.csv')
 c=s[~s.previous_source_overlap&s.paired_ingested].copy();c['data_dir']='01_data/phase16_fresh';c['origin']='fresh_'+c.group
 if not len(c):print('NO NEW COMPLETE SOURCES');return
 B.V=V;B.build(c)
 d=pd.read_csv(V/'draws.csv',dtype={'source_id':str,'trial':str},low_memory=False);d=d[d.trial.isin(TRIALS)].copy()
 assert len(d)==14*len(c) and (d.truth=='ellis').sum()==3*len(c)
 atomic_csv(d,V/'draws.csv');(V/'draws_manifest.json').write_text(json.dumps(dict(sources=len(c),draws=len(d),sha256=sha(V/'draws.csv'),cadences_sha256=sha(V/'cadences.csv')),indent=2)+'\n')
 paths=[ROOT/'03_validation/phase16/FRESH_PROTOCOL.md',V/'cadences.csv',V/'draws.csv',V/'coverage.csv',ROOT/'02_code/phase16_fresh.py']
 # Reuse every initial code checksum and add the fresh cohort lock. It is verified by B.main.
 lines=(ROOT/'03_validation/phase16/blind/LOCK.sha256').read_text()
 (V/'LOCK.sha256').write_text(lines+''.join(f'{sha(p)}  {p.relative_to(ROOT)}\n' for p in paths))
 print('FRESH LOCKED',len(c),'sources',len(d),'trials',flush=True)
def main():
 if '--draw-only' in sys.argv:
  if (V/'draws.csv').exists():raise ValueError('fresh cohort already locked; do not replace')
  build();return
 B.V=V;B.main()
if __name__=='__main__':main()
