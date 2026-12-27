"""Bounded recovery of two failed predeclared catalogue cells; no substitution."""
import concurrent.futures as cf,json
from phase7_catalogue import CELLS,V,one,update,save
def recover(c,limit):
 results=[one(c,limit)]
 if results[0]['status']=='short_prefix':results.append(one(c,None))
 return results
if __name__=='__main__':
 results=[]
 with cf.ThreadPoolExecutor(max_workers=2) as ex:
  for fut in cf.as_completed([ex.submit(recover,CELLS[0],500_000_000),ex.submit(recover,CELLS[1],50_000_000)]):
   r=fut.result();results+=r;save(V/'catalogue_retry_manifest.json',results);d=update();print('RETRY CAT',r[-1]['field'],r[-1]['group'],r[-1]['status'],r[-1].get('n'),'cohort',len(d),flush=True)
