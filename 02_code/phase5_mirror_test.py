import json,urllib.parse,io,hashlib,concurrent.futures as cf
import pandas as pd
from holdout_retrieve import ROOT,get
V=ROOT/'03_validation/phase5'
tap='https://gaia.aip.de/tap/sync?'
orig=json.loads((V/'stellar_manifest.json').read_text());q=orig['query']
qs=[('stellar',q),('F3_stable',"SELECT TOP 30 gs.source_id,gs.ra,gs.dec,gs.phot_g_mean_mag,gs.ruwe,gs.astrometric_matched_transits,gs.phot_variable_flag,gs.phot_variable_best_class,gs.random_index FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id WHERE 1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',160,25,2.0)) AND gs.phot_g_mean_mag BETWEEN 15 AND 19 AND gs.astrometric_matched_transits>=45 AND gs.ruwe<1.4 AND gs.phot_variable_flag='NON_VARIABLE' AND sf.has_epoch_photometry='true' AND sf.has_epoch_astrometry='true' ORDER BY gs.random_index")]
def job(k,q):
 url=tap+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q));log=dict(kind=k,url=url,query=q)
 try:
  b=get(url,tries=1,timeout=45);d=pd.read_csv(io.BytesIO(b),dtype={'source_id':str});assert 'source_id' in d and d.source_id.is_unique
  p=V/f'mirror_{k}.csv';p.write_bytes(b);log.update(status='ok',n=len(d),sha256=hashlib.sha256(b).hexdigest())
 except Exception as e:log.update(status='failed',error=repr(e))
 print(k,log.get('n',log.get('error')),flush=True);return log
with cf.ThreadPoolExecutor(max_workers=2) as ex:
 logs=list(ex.map(lambda x:job(*x),qs))
(V/'mirror_manifest.json').write_text(json.dumps(logs,indent=2))
