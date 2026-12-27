"""Positional ASAS-SN catalogue checks, not independent epoch light curves."""
import urllib.request,urllib.parse,concurrent.futures as cf,json,hashlib,io
import pandas as pd
from phase7_catalogue import ROOT,V,D,save
SIDS=['4057409184527476096','2920640948841313024','4145945777814459264','4145257900196643072']
s=pd.concat([pd.read_csv(ROOT/'01_data/pilot/sample.csv',dtype={'source_id':str}),pd.read_csv(D/'sample.csv',dtype={'source_id':str})],ignore_index=True)
def query(sid):
 r=s[s.source_id==sid].iloc[0];dst=V/'vetting'/sid/'external';dst.mkdir(parents=True,exist_ok=True)
 url='https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':'II/366/catv2021','-c':f'{r.ra} {r.dec}','-c.rs':5,'-out.all':'1','-out.max':20})
 j=dict(source_id=sid,catalogue='ASAS-SN II/366/catv2021',radius_arcsec=5,url=url,ra=float(r.ra),dec=float(r.dec))
 try:
  with urllib.request.urlopen(url,timeout=22) as resp:raw=resp.read();j['http']=resp.status
  name=dst/'asassn_response.tsv';name.write_bytes(raw);txt=raw.decode('utf-8',errors='replace');body=[line for line in txt.splitlines() if line.strip() and not line.startswith('#')]
  j.update(file=str(name.relative_to(ROOT)),sha256=hashlib.sha256(raw).hexdigest())
  if any('ASASSN-V' in line or 'ASAS-SN' in line for line in body):
   j.update(status='response_with_table',data_preview=body[:10])
  elif 'No data found' in txt or 'No sources found' in txt:j.update(status='no_rows_reported')
  else:j.update(status='response_uninterpreted',data_preview=body[:4])
 except Exception as e:j.update(status='failed',error=repr(e))
 print(sid,j['status'],j.get('data_preview',j.get('error','')),flush=True);return j
if __name__=='__main__':
 logs=[]
 with cf.ThreadPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(query,x) for x in SIDS]):
   logs.append(fut.result());save(V/'vetting'/'asassn_manifest.json',logs)
