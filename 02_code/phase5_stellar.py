"""Query official ap_xp catalogue estimates for fixed injection sources."""
import hashlib,json,urllib.parse,io
import pandas as pd
from holdout_retrieve import TAP,get,ROOT
V=ROOT/'03_validation/phase5'
base=pd.read_csv(V/'prior_88.csv',dtype={'source_id':str});ids=base[(base.field=='F1')&(base['class']=='stable')].source_id.tolist()
q=f"SELECT source_id, distance_gspphot, distance_gspphot_lower, distance_gspphot_upper, radius_gspphot, radius_gspphot_lower, radius_gspphot_upper, teff_gspphot, logg_gspphot, logpost_spread_gspphot FROM gaiadr4.ap_xp WHERE source_id IN ({','.join(ids)})"
url=TAP+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
log=dict(query=q,url=url,target=len(ids),table='gaiadr4.ap_xp',documentation='https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_xp.html')
try:
 b=get(url,tries=1,timeout=40);a=pd.read_csv(io.BytesIO(b),dtype={'source_id':str});assert a.source_id.is_unique and set(a.source_id)<=set(ids)
 (V/'stellar_properties.csv').write_bytes(b);log.update(status='ok',returned=len(a),sha256=hashlib.sha256(b).hexdigest())
except Exception as e: log.update(status='failed',error=repr(e))
(V/'stellar_manifest.json').write_text(json.dumps(log,indent=2));print(log,flush=True)
