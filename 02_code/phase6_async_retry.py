"""Last bounded asynchronous retry of same pilot catalogue query, no selection change."""
import json,time,urllib.parse,hashlib,io,concurrent.futures as cf,gzip
import pandas as pd
import urllib.request,urllib.error,http.cookiejar
from phase6_pilot import ROOT,V,C,savej
URL='https://gea.esac.esa.int/tap-server/tap/async'
original=json.loads((V/'pilot_catalogue_manifest.json').read_text())
def run(x):
 kind=x['group'];q=x['attempts'][0]['query'];log=dict(group=kind,query=q,endpoint=URL,phases=[])
 if x['status']=='ok':return dict(log,status='not_needed')
 try:
  class NoRedirect(urllib.request.HTTPRedirectHandler):
   def redirect_request(self,*args,**kwargs):return None
  op=urllib.request.build_opener(NoRedirect(),urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
  data=urllib.parse.urlencode({'PHASE':'RUN','LANG':'ADQL','REQUEST':'doQuery','FORMAT':'csv','QUERY':q}).encode()
  try: res=op.open(urllib.request.Request(URL,data=data),timeout=40)
  except urllib.error.HTTPError as e:res=e
  with res:
   log['submission_http']=res.code
   if res.code not in (302,303):raise RuntimeError(f'No redirect to UWS job: HTTP {res.code}')
   job=urllib.parse.urljoin(URL+'/',res.headers['Location'])
  assert urllib.parse.urlparse(job).hostname=='gea.esac.esa.int' and '/tap-server/tap/async/' in job
  log['job_url']=job;deadline=time.monotonic()+120
  while time.monotonic()<deadline:
   with op.open(job+'/phase',timeout=30) as p:phase=p.read().decode().strip()
   log['phases'].append(phase);print('ASYNC',kind,phase,flush=True)
   if phase=='COMPLETED':
    with op.open(job+'/results/result',timeout=60) as res:raw=res.read()
    if raw.startswith(b'\x1f\x8b'):raw=gzip.decompress(raw)
    d=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str});assert 'source_id' in d and d.source_id.is_unique and len(d)<=24 and d.random_index.is_monotonic_increasing
    (C/f'{kind}.csv').write_bytes(raw);log.update(status='ok',n=len(d),sha256=hashlib.sha256(raw).hexdigest());return log
   if phase in ('ERROR','ABORTED'):raise RuntimeError('UWS '+phase)
   time.sleep(10)
  log.update(status='pending_beyond_bounded_wait');return log
 except Exception as e:log.update(status='failed',error=repr(e));return log
if __name__=='__main__':
 logs=[]
 with cf.ThreadPoolExecutor(max_workers=2) as ex:
  for f in cf.as_completed([ex.submit(run,r) for r in original]):
   l=f.result();logs.append(l);savej(V/'pilot_async_manifest.json',logs);print('PILOT ASYNC',l['group'],l['status'],l.get('error',''),flush=True)
