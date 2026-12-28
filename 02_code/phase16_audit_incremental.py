"""Audit only completed immutable trial shards. No detector modification."""
from pathlib import Path
import argparse,time,json,traceback
import pandas as pd
import phase16_verify_and_report as A
from phase14_calibrate import sha
V=A.V;D=A.D;OUT=V/'audit_shards';OUT.mkdir(exist_ok=True)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--watch',action='store_true');a=ap.parse_args()
 d=pd.read_csv(D/'draws.csv',dtype={'source_id':str,'trial':str},low_memory=False)
 while True:
  for p in sorted((D/'shards').glob('*.csv')):
   sid=p.stem;out=OUT/f'{sid}.json'
   if out.exists():continue
   s=pd.read_csv(p,dtype={'source_id':str,'trial':str},low_memory=False)
   if len(s)!=30:continue
   try:
    chk=A.verify(s,d[d.source_id.eq(sid)])
    z=dict(source_id=sid,sha256=sha(p),status='ok',checks=chk)
   except Exception as exc:z=dict(source_id=sid,sha256=sha(p),status='error',error=repr(exc),trace=traceback.format_exc())
   tmp=out.with_suffix('.tmp');tmp.write_text(json.dumps(z,indent=2)+'\n');tmp.replace(out)
   print('AUDIT',sid,z['status'],flush=True)
  if not a.watch or len(list(OUT.glob('*.json')))==120:break
  time.sleep(15)
if __name__=='__main__':main()
