"""A resumable, mathematically equivalent ranked-prefix TAP request for the pilot.
Accept only 24 returned rows; never replace the originally specified sample with a shorter prefix.
"""
import json,time,urllib.parse,urllib.request,urllib.error,http.cookiejar,hashlib,io,gzip
import concurrent.futures as cf
import pandas as pd
from phase6_pilot import V,C,savej
URL='https://gea.esac.esa.int/tap-server/tap/async'
old=json.loads((V/'pilot_catalogue_manifest.json').read_text())
class NoRedirect(urllib.request.HTTPRedirectHandler):
 def redirect_request(self,*args,**kwargs):return None
def run(x):
 kind=x['group'];p=V/f'prefix_{kind}_job.json';q=x['attempts'][0]['query']
 assert ' ORDER BY gs.random_index' in q
 q=q.replace(' ORDER BY gs.random_index',' AND gs.random_index < 50000000 ORDER BY gs.random_index')
 log=json.loads(p.read_text()) if p.exists() else dict(group=kind,query=q,url=URL,phases=[],status='not_submitted')
 if log.get('status') in ('ok','short_prefix','submit_failed','terminal_error'):return log
 op=urllib.request.build_opener(NoRedirect(),urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
 try:
  if not log.get('job_url'):
   data=urllib.parse.urlencode({'PHASE':'RUN','LANG':'ADQL','REQUEST':'doQuery','FORMAT':'csv','QUERY':q}).encode()
   try: res=op.open(urllib.request.Request(URL,data=data),timeout=35)
   except urllib.error.HTTPError as e:res=e
   with res:
    log['submission_http']=res.code
    if res.code not in (302,303):raise RuntimeError(f'No UWS redirect: HTTP {res.code}')
    job=urllib.parse.urljoin(URL+'/',res.headers['Location'])
   assert urllib.parse.urlparse(job).hostname=='gea.esac.esa.int' and '/tap-server/tap/async/' in job
   log['job_url']=job;log['status']='submitted';savej(p,log)
   print('PREFIX JOB SUBMITTED',kind,flush=True)
  job=log['job_url'];deadline=time.monotonic()+180
  while time.monotonic()<deadline:
   try:
    with op.open(job+'/phase',timeout=25) as f:phase=f.read().decode().strip()
    log['phases'].append(phase);log['status']='polling';savej(p,log);print('PREFIX',kind,phase,flush=True)
    if phase=='COMPLETED':
     with op.open(job+'/results/result',timeout=60) as f:raw=f.read()
     if raw.startswith(b'\x1f\x8b'):raw=gzip.decompress(raw)
     d=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str});assert 'source_id' in d and d.source_id.is_unique and len(d)<=24 and d.random_index.is_monotonic_increasing and (d.random_index<50000000).all()
     out=C/f'{kind}_ranked_prefix.csv';out.write_bytes(raw)
     log.update(n=len(d),sha256=hashlib.sha256(raw).hexdigest(),status='ok' if len(d)==24 else 'short_prefix')
     if len(d)==24:(C/f'{kind}.csv').write_bytes(raw)
     savej(p,log);return log
    if phase in ('ERROR','ABORTED'):
     log['status']='terminal_error';savej(p,log);return log
   except Exception as e:
    log.setdefault('poll_errors',[]).append(repr(e));savej(p,log);print('PREFIX POLL ERROR',kind,repr(e),flush=True)
   time.sleep(12)
  log['status']='pending_beyond_bounded_wait';savej(p,log);return log
 except Exception as e:
  log.update(status='submit_failed' if not log.get('job_url') else 'retryable_error',error=repr(e));savej(p,log);return log
if __name__=='__main__':
 logs=[]
 with cf.ThreadPoolExecutor(max_workers=2) as ex:
  for f in cf.as_completed([ex.submit(run,r) for r in old if r['status']!='ok']):
   l=f.result();logs.append(l);savej(V/'pilot_prefix_manifest.json',logs);print('PREFIX FINAL',l['group'],l['status'],l.get('n'),flush=True)
