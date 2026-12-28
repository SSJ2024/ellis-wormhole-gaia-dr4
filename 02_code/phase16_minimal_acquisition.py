"""Bounded minimal-column equivalent R06 catalogue retry after TAP job aborts."""
from pathlib import Path
import concurrent.futures as cf,json
import phase7_catalogue as Q
import phase13b_acquire as A
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase16/acquisition/minimal_retry';D=ROOT/'01_data/phase16_fresh'
# The original selection predicates/order are preserved; only optional AP metadata
# and its LEFT JOIN are dropped. This is a service recovery, not an alternate sky selection.
def minimal(cell,limit):
 q=A.build_query(cell,limit)
 start=q.index(', ap.distance_gspphot');end=q.index(' FROM gaiadr4.gaia_source')
 q=q[:start]+q[end:]
 return q.replace('LEFT JOIN gaiadr4.ap_xp AS ap ON gs.source_id=ap.source_id ','')
def main():
 V.mkdir(parents=True,exist_ok=True);(V/'jobs').mkdir(exist_ok=True);(V/'catalogue').mkdir(exist_ok=True)
 Q.ROOT=ROOT;Q.V=V;Q.C=V/'catalogue';Q.D=D;Q.query=minimal
 cells=[('R06','stable',255.,15.,10,"gs.phot_variable_flag='NON_VARIABLE'",50_000_000),
        ('R06','unclassified',255.,15.,5,"gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL",50_000_000)]
 with cf.ThreadPoolExecutor(max_workers=2) as ex:
  rows=list(ex.map(lambda x:Q.one(x,x[-1]),cells))
 (V/'result.json').write_text(json.dumps(rows,indent=2)+'\n')
 print([(z['field'],z['group'],z['status'],z.get('n')) for z in rows],flush=True)
if __name__=='__main__':main()
