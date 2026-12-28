"""Retrieve counterpart for successful photometry batches while initial queue is still photometry-only.
Same selected IDs and batch keys; no substitution or outcome-based selection."""
import time,json
from pathlib import Path
import phase6_pilot as B
import phase7_catalogue as Q
from phase16_acquire import ROOT,D,V
def main():
 B.ROOT=ROOT;B.D=D;B.R=D/'raw';B.B=D/'batches';B.C=D/'catalogue';B.V=V
 p=V/'paired_priority_manifest.json';logs=json.loads(p.read_text()) if p.exists() else []
 end=time.time()+420
 while time.time()<end:
  q=V/'remaining_batch_manifest.json'
  if not q.exists():time.sleep(10);continue
  orig=json.loads(q.read_text())
  # Stop when original queue reaches astrometry, preventing redundant parallel fetch.
  if any(x['product']=='epoch_astrometry' for x in orig):break
  done={tuple(z['requested']) for z in logs}
  todo=[x['requested'] for x in orig if x['product']=='epoch_photometry' and x['status']=='ok' and tuple(x['requested']) not in done]
  if not todo:time.sleep(10);continue
  ids=todo[0];res=B.batch((ids,'epoch_astrometry'));logs.append(res);Q.save(p,logs)
 print('priority complete',len(logs),'batches',sum(len(x['received']) for x in logs),'astrometry products',flush=True)
if __name__=='__main__':main()
