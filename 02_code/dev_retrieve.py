"""Development samples from published microlenses and pre-specified catalogue queries."""
import csv,hashlib,io,json,urllib.parse,urllib.request,time,concurrent.futures,traceback,zipfile
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'01_data/development'; C=D/'catalogue'; R=D/'raw'
TAP='https://gea.esac.esa.int/tap-server/tap/sync?';DL='https://gea.esac.esa.int/data-server/data?'
# A mix of published high-quality candidates and lower-mass or low theta E controls (not ground-truth black holes).
LENSES=[('Izanamisia','4511290951726598656',107.6,4.68,.106),('Acherysia','5968055622725412736',105.4,1.62,.0144),('Velysia','4055680099471023616',116.96,1.57,.0153),('Anubysia','5254312773454650880',86.39,3.,.043),('Nyxia','5958235373313851904',126.5,.91,.023),('Arawnisia','1863548552693642496',78.3,1.09,.03),('Asphodelysia','4056592213195572736',162.4,3.23,.152),('Erebysia','5864390372320262144',135.1,2.89,.191),('Balorysia','4090441747947769856',66.,6.05,.405)]
# Small, predefined cone fields. No selection on subsequently fitted scores.
FIELDS=[('near_Izanamisia',281.488,16.967),('bulge',267.5,-30.0),('anticentre',90.,20.)]

def req(url):
 for k in range(2):
  try:
   with urllib.request.urlopen(url,timeout=80) as r: return r.read()
  except Exception as e:
   print('request retry',type(e).__name__,str(e)[:100],flush=True)
   if k: raise
   time.sleep(2)

def tap(query,path):
 url=TAP+urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':query})
 if not path.exists():
  b=req(url); rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')))); assert rows and 'source_id' in rows[0], b[:300];path.write_bytes(b)
 return pd.read_csv(path,dtype={'source_id':str}),url

def control_task(f,kind,lo,hi):
 name,ra,dec=f; path=C/f'{name}_{kind}_{lo}_{hi}.csv'; flag='NON_VARIABLE' if kind=='stable' else 'VARIABLE'; n=2 if kind=='stable' else 1
 q=f"SELECT TOP {n} gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, gs.ruwe, gs.astrometric_matched_transits, gs.phot_variable_flag, gs.phot_variable_best_class, gs.random_index FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.all_source_flags AS sf ON gs.source_id=sf.source_id WHERE 1=CONTAINS(POINT('ICRS',gs.ra,gs.dec),CIRCLE('ICRS',{ra},{dec},0.6)) AND gs.phot_g_mean_mag BETWEEN {lo} AND {hi} AND gs.astrometric_matched_transits>=45 AND gs.ruwe<1.4 AND gs.phot_variable_flag='{flag}' AND sf.has_epoch_photometry='true' AND sf.has_epoch_astrometry='true' ORDER BY gs.random_index"
 try:
  df,url=tap(q,path);df['class']=kind;df['field']=name;df['query_url']=url;print('catalogue',name,kind,lo,hi,len(df),flush=True);return df
 except Exception as e: print('catalogue failed',name,kind,lo,hi,e,flush=True);return pd.DataFrame()

def fetch(sid,product):
 path=R/sid/(product+'.csv');path.parent.mkdir(exist_ok=True,parents=True)
 url=DL+urllib.parse.urlencode({'ID':sid,'RELEASE':'Gaia DR4','FORMAT':'CSV','DATA_STRUCTURE':'DATAMODEL_GAIA','RETRIEVAL_TYPE':product.upper()})
 try:
  if not path.exists():
   b=req(url); rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')))); assert rows and set(r.get('source_id') for r in rows)=={sid},b[:300];path.write_bytes(b)
  df=pd.read_csv(path,dtype={'source_id':str}); assert set(df.source_id)=={sid};print('download',sid,product,len(df),flush=True);return dict(source_id=sid,product=product,status='ok',file=str(path.relative_to(ROOT)),rows=len(df),bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),request_url=url)
 except Exception as e: print('FAILED',sid,product,str(e)[:200],flush=True); return dict(source_id=sid,product=product,status='failed',error=str(e),request_url=url)

def main():
 C.mkdir(exist_ok=True,parents=True);R.mkdir(exist_ok=True,parents=True)
 refs=pd.DataFrame(LENSES,columns=['name','source_id','reference_tE_days','reference_thetaE_mas','reference_piE']); refs['class']='published_lens';refs['field']='literature';refs.to_csv(C/'published_lenses.csv',index=False)
 qs=[(f,'stable',lo,hi) for f in FIELDS for lo,hi in [(15,17),(17,19)]]+[(f,'variable',15,19) for f in FIELDS]
 # Run a bounded number of public read-only catalogue queries concurrently.
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
  controls=list(ex.map(lambda x:control_task(*x),qs))
 candidates=pd.concat([refs]+[d for d in controls if not d.empty],ignore_index=True).drop_duplicates('source_id');candidates.to_csv(D/'sample.csv',index=False)
 print('SAMPLE',candidates.groupby('class').size().to_dict(),flush=True)
 sid0=LENSES[0][1]; path=R/sid0;path.mkdir(exist_ok=True)
 # Reuse checksummed original benchmark raw data.
 import shutil
 for x in ['epoch_photometry','epoch_astrometry']:
  if not (path/(x+'.csv')).exists():shutil.copyfile(ROOT/'01_data/raw'/(x+'.csv'),path/(x+'.csv'))
 jobs=[(sid,x) for sid in candidates.source_id for x in ['epoch_photometry','epoch_astrometry']]
 # Write manifest incrementally so every successful download is retained.
 out=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
  fut={ex.submit(fetch,*x):x for x in jobs}
  for f in concurrent.futures.as_completed(fut):
   out.append(f.result());(D/'download_manifest.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
