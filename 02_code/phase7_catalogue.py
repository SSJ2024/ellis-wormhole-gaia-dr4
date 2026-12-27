"""Prospectively fixed Phase 7 catalogue selection; resumable UWS submissions."""
import concurrent.futures as cf, hashlib, io, json, time, os, urllib.request, urllib.error, urllib.parse, http.cookiejar, gzip
from pathlib import Path
import pandas as pd
from holdout_retrieve import ROOT
V=ROOT/'03_validation/phase7';D=ROOT/'01_data/phase7';C=D/'catalogue';URL='https://gea.esac.esa.int/tap-server/tap/async'
CELLS=[
 ('F2','eclipsing',105.,-25.,15,"gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class='ECL'",500_000_000),
 ('F5','other_variable',270.,-15.,15,"gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('ECL','MICROLENSING')",500_000_000),
 ('F5','stable',270.,-15.,30,"gs.phot_variable_flag='NON_VARIABLE'",50_000_000),
 ('F2','unclassified',105.,-25.,12,"gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL",50_000_000),
 ('F5','unclassified',270.,-15.,12,"gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL",50_000_000)]
class NoRedirect(urllib.request.HTTPRedirectHandler):
 def redirect_request(self,*args,**kw):return None
def save(p,x):
 t=p.with_suffix('.tmp');t.write_text(json.dumps(x,indent=2));t.replace(p)
def query(cell,limit):
 f,k,ra,dec,n,clause,prefix=cell
 cond=f"1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',{ra},{dec},2.0)) AND gs.phot_g_mean_mag BETWEEN 15 AND 19 AND gs.astrometric_matched_transits>=45 AND gs.ruwe<1.4 AND {clause} AND sf.has_epoch_photometry='true' AND sf.has_epoch_astrometry='true'"
 if limit:cond+=f" AND gs.random_index < {limit}"
 return f"SELECT TOP {n} gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, gs.ruwe, gs.astrometric_matched_transits, gs.phot_variable_flag, gs.phot_variable_best_class, gs.random_index FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id WHERE {cond} ORDER BY gs.random_index"
def one(cell,limit):
 f,k,ra,dec,n,clause,prefix=cell;stem=f'{f}_{k}';label=str(limit) if limit else 'full';p=V/'jobs'/f'{stem}_{label}.json';q=query(cell,limit)
 r=json.loads(p.read_text()) if p.exists() else dict(field=f,group=k,target=n,prefix=limit,query=q,url=URL,phases=[],status='new')
 if r['status'] in ('ok','short_prefix','terminal_error'):return r
 o=urllib.request.build_opener(NoRedirect(),urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
 try:
  if not r.get('job_url'):
   data=urllib.parse.urlencode({'PHASE':'RUN','LANG':'ADQL','REQUEST':'doQuery','FORMAT':'csv','QUERY':q}).encode()
   try:resp=o.open(urllib.request.Request(URL,data=data),timeout=35)
   except urllib.error.HTTPError as e:resp=e
   with resp:
    r['submission_http']=resp.code
    if resp.code not in (302,303):raise RuntimeError(f'No UWS job redirect HTTP {resp.code}')
    u=urllib.parse.urljoin(URL+'/',resp.headers['Location'])
   assert urllib.parse.urlparse(u).hostname=='gea.esac.esa.int' and '/tap-server/tap/async/' in u
   r.update(job_url=u,status='submitted');save(p,r);print('SUBMITTED',stem,label,flush=True)
  u=r['job_url'];deadline=time.monotonic()+180
  while time.monotonic()<deadline:
   try:
    with o.open(u+'/phase',timeout=25) as z:phase=z.read().decode().strip()
    r['phases'].append(phase);r['status']='polling';save(p,r);print('CAT PHASE',stem,phase,flush=True)
    if phase=='COMPLETED':
     with o.open(u+'/results/result',timeout=65) as z:raw=z.read()
     if raw.startswith(b'\x1f\x8b'):raw=gzip.decompress(raw)
     d=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str});assert 'source_id' in d and d.source_id.is_unique and len(d)<=n and d.random_index.is_monotonic_increasing
     if limit:assert (d.random_index<limit).all()
     file=C/f'{stem}_{label}.csv';file.write_bytes(raw)
     r.update(n=len(d),file=str(file.relative_to(ROOT)),sha256=hashlib.sha256(raw).hexdigest(),status='ok' if len(d)==n or not limit else 'short_prefix')
     if r['status']=='ok':(C/f'{stem}.csv').write_bytes(raw)
     save(p,r);return r
    if phase in ('ERROR','ABORTED'):
     r['status']='terminal_error';save(p,r);return r
   except Exception as e:r.setdefault('poll_errors',[]).append(repr(e));save(p,r);print('POLL ERROR',stem,repr(e),flush=True)
   time.sleep(12)
  r['status']='pending';save(p,r);return r
 except Exception as e:r.update(status='submit_failed' if not r.get('job_url') else 'retryable',error=repr(e));save(p,r);return r
def run(cell):
 res=[one(cell,cell[-1])]
 if res[0]['status']=='short_prefix':res.append(one(cell,None))
 return res
def update():
 prior=set()
 for file in ['01_data/development/sample.csv','01_data/holdout/sample.csv','01_data/pilot/sample.csv']:
  prior|=set(pd.read_csv(ROOT/file,dtype={'source_id':str}).source_id)
 prior.add('4511290951726598656')
 frames=[]
 for f,k,*_ in CELLS:
  p=C/f'{f}_{k}.csv'
  if not p.exists():continue
  d=pd.read_csv(p,dtype={'source_id':str});d['field']=f;d['group']=k;d['previously_seen']=d.source_id.isin(prior);frames.append(d)
 d=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame(columns=['source_id','field','group','previously_seen'])
 assert d.source_id.is_unique
 tmp=D/f'sample_{os.getpid()}.tmp';d.to_csv(tmp,index=False);tmp.replace(D/'sample.csv');return d
if __name__=='__main__':
 logs=[]
 with cf.ThreadPoolExecutor(max_workers=3) as ex:
  for fut in cf.as_completed([ex.submit(run,c) for c in CELLS]):
   r=fut.result();logs+=r;save(V/'catalogue_manifest.json',logs);d=update()
   print('CAT DONE',r[-1]['field'],r[-1]['group'],r[-1]['status'],r[-1].get('n'), 'cohort',len(d),flush=True)
 print('CATALOGUE FINAL',len(update()),flush=True)
