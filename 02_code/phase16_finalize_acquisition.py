"""Reconcile selected catalogue and all raw-product receipts; verify pairing from bytes."""
from pathlib import Path
import json,hashlib
import pandas as pd
import dev_prepare as P
from phase16_acquire import ROOT,D,V
def main():
 s=pd.read_csv(V/'selected_full_sample.csv',dtype={'source_id':str});assert len(s)==90 and s.source_id.is_unique
 full=[]
 for name in ('batch_manifest.json','remaining_batch_manifest.json','paired_priority_manifest.json','unpaired_retry_manifest.json'):
  p=V/name
  if p.exists():full.extend(json.loads(p.read_text()))
 products={}
 for rec in full:
  for rr in rec.get('received',[]):
   key=(rr['source_id'],rec['product']);path=ROOT/rr['file']
   if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=rr['sha256']:continue
   products[key]=rr
 audit=s[['source_id','field','group','previously_seen']].copy()
 audit['has_phot']=audit.source_id.map(lambda sid:(sid,'epoch_photometry') in products)
 audit['has_ast']=audit.source_id.map(lambda sid:(sid,'epoch_astrometry') in products)
 audit.to_csv(V/'full_acquisition_audit.csv',index=False)
 P.D=D;P.R=D/'raw';P.O=D/'derived';rows=[]
 # R06 has already been frozen/scored; never mutate its derived cadence bytes.
 rp=V/'ingest.csv';r06=pd.read_csv(rp,dtype={'source_id':str}) if rp.exists() else pd.DataFrame(columns=['source_id','status'])
 rows+=r06.to_dict('records')
 for rec in audit[audit.field.ne('R06')&~audit.previously_seen&audit.has_phot&audit.has_ast].to_dict('records'):
  sid=rec['source_id']
  try:r=P.process(sid)
  except Exception as e:r=dict(source_id=sid,status='error',error=repr(e))
  rows.append(r)
 d=pd.DataFrame(rows);assert d.source_id.is_unique
 d[d.source_id.isin(s.loc[s.field.ne('R06'),'source_id'])].to_csv(V/'remaining_ingest.csv',index=False)
 d.to_csv(V/'full_ingest.csv',index=False)
 s.to_csv(D/'sample.csv',index=False)
 print('FULL COVERAGE',len(s),'phot',int(audit.has_phot.sum()),'ast',int(audit.has_ast.sum()),'pairs',int((audit.has_phot&audit.has_ast).sum()),'ingested',int(d.status.eq('ok').sum()),flush=True)
if __name__=='__main__':main()
