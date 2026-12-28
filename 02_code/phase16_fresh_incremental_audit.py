"""Reconstruct immutable fresh 14-trial shards while scoring continues."""
import json,time,traceback
import pandas as pd
import phase16_verify_and_report as A
from phase14_calibrate import sha
def main():
 A.D=A.V/'fresh/R01_R05';d=pd.read_csv(A.D/'draws.csv',dtype={'source_id':str,'trial':str},low_memory=False);out=A.D/'audit_shards';out.mkdir(exist_ok=True);n=d.source_id.nunique()
 while True:
  for p in sorted((A.D/'shards').glob('*.csv')):
   sid=p.stem;o=out/f'{sid}.json'
   if o.exists():continue
   s=pd.read_csv(p,dtype={'source_id':str,'trial':str},low_memory=False)
   if len(s)!=14:continue
   try:z=dict(source_id=sid,status='ok',score_sha256=sha(p),checks=A.verify(s,d[d.source_id.eq(sid)]))
   except Exception as e:z=dict(source_id=sid,status='error',score_sha256=sha(p),error=repr(e),trace=traceback.format_exc())
   t=o.with_suffix('.tmp');t.write_text(json.dumps(z,indent=2)+'\n');t.replace(o);print('AUDIT',sid,z['status'],flush=True)
  if len(list(out.glob('*.json')))==n:break
  time.sleep(10)
if __name__=='__main__':main()
