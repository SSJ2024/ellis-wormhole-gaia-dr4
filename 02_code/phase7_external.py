"""Bounded catalogue cross-checks for retrospective anomaly; failure is not non-match."""
import concurrent.futures as cf,sys,urllib.parse,urllib.request,json,hashlib,io
import pandas as pd
from pathlib import Path
from phase7_catalogue import V,ROOT,save
SID='4057409184527476096';O=V/'vetting'/SID/'external';O.mkdir(parents=True,exist_ok=True)
sample=pd.read_csv(ROOT/'01_data/pilot/sample.csv',dtype={'source_id':str});r=sample[sample.source_id==SID].iloc[0];ra,dec=float(r.ra),float(r.dec)
def tap_job(label,base,q):
 u=base+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q));log=dict(label=label,query=q,url=u)
 try:
  with urllib.request.urlopen(u,timeout=45) as f:raw=f.read();log['http']=f.status
  d=pd.read_csv(io.BytesIO(raw),dtype=str);assert len(d.columns)>1
  fn=O/(label+'.csv');fn.write_bytes(raw)
  log.update(status='ok',n=len(d),file=str(fn.relative_to(ROOT)),sha256=hashlib.sha256(raw).hexdigest())
 except Exception as e:log.update(status='failed',error=repr(e))
 print(label,log['status'],log.get('n'),log.get('error',''),flush=True);return log
esa='https://gea.esac.esa.int/tap-server/tap/sync?';simbad='https://simbad.cds.unistra.fr/simbad/sim-tap/sync?';viz='https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?'
radius=10/3600
JOBS=[('gaia_source',esa,f'SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,astrometric_excess_noise,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ipd_frac_multi_peak,ipd_frac_odd_win,matched_obs_with_multi_peak,matched_obs_with_blended_peaks,phot_variable_flag,phot_variable_best_class FROM gaiadr4.gaia_source WHERE source_id={SID}'),('gaia_neighbours',esa,f"SELECT TOP 40 source_id,ra,dec,phot_g_mean_mag,ruwe,phot_variable_flag, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS separation_arcsec FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{radius})) ORDER BY separation_arcsec"),('simbad',simbad,f"SELECT TOP 30 main_id,otype,ra,dec,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS separation_arcsec FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{radius})) ORDER BY separation_arcsec"),('ogle_eclipsing',viz,f"""SELECT TOP 30 * FROM "J/ApJS/255/1/table1" WHERE 1=CONTAINS(POINT('ICRS',RAJ2000,DEJ2000),CIRCLE('ICRS',{ra},{dec},{radius}))"""),('ogle_microlensing',viz,f"""SELECT TOP 30 * FROM "J/ApJS/244/29/table3" WHERE 1=CONTAINS(POINT('ICRS',RAJ2000,DEJ2000),CIRCLE('ICRS',{ra},{dec},{radius}))""")]
if __name__=='__main__':
 logs=[]
 with cf.ThreadPoolExecutor(max_workers=3) as ex:
  for fut in cf.as_completed([ex.submit(tap_job,*j) for j in JOBS]):
   logs.append(fut.result());save(O/'manifest.json',logs)
