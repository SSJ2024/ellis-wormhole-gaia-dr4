"""Recover the remaining originally prespecified R01-R05 catalogue cells."""
import json,time,concurrent.futures as cf
from pathlib import Path
import phase7_catalogue as Q
from phase16_minimal_acquisition import minimal
from phase16_acquire import FIELDS,ROOT
V=ROOT/'03_validation/phase16/acquisition/minimal_all';V.mkdir(exist_ok=True);(V/'jobs').mkdir(exist_ok=True);(V/'catalogue').mkdir(exist_ok=True)
Q.ROOT=ROOT;Q.V=V;Q.C=V/'catalogue';Q.query=minimal
def go(cell):
 for lim in [50_000_000,500_000_000,None]:
  r=Q.one(cell,lim)
  if r['status']=='short_prefix':continue
  return r
 return r
def main():
 cells=[(f,g,r,d,n,clause,50_000_000) for f,r,d in FIELDS if f!='R06' for g,n,clause in [('stable',10,"gs.phot_variable_flag='NON_VARIABLE'"),('unclassified',5,"gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL")]]
 rows=[]
 with cf.ThreadPoolExecutor(max_workers=2) as ex:
  for f in cf.as_completed([ex.submit(go,c) for c in cells]):
   r=f.result();rows.append(r);Q.save(V/'manifest.json',rows);print('MINIMAL',r['field'],r['group'],r['status'],r.get('n'),flush=True)
if __name__=='__main__':main()
