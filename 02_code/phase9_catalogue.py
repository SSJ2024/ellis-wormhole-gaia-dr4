"""Predeclared prospective catalogue retrieval for Phase 9."""
import concurrent.futures as cf,pandas as pd
import phase7_catalogue as Q
ROOT=Q.ROOT;D=ROOT/'01_data/phase9';V=ROOT/'03_validation/phase9';C=D/'catalogue'
Q.V=V;Q.D=D;Q.C=C
VAR="gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('ECL','MICROLENSING')"
ECL="gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class='ECL'"
UNK="gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL"
CELLS=[('F4','other_variable',230.,-45.,15,VAR,50_000_000),('F6','eclipsing',325.,45.,15,ECL,50_000_000),('F4','unclassified',230.,-45.,12,UNK,50_000_000),('F6','unclassified',325.,45.,12,UNK,50_000_000)]
def run(cell):
    logs=[];prefixes=[50_000_000,None] if cell[1]=='unclassified' else [50_000_000,500_000_000,None]
    for lim in prefixes:
        r=Q.one(cell,lim);logs.append(dict(r))
        if r['status']=='submit_failed':r=Q.one(cell,lim);logs.append(dict(r))
        if r['status']!='short_prefix':break
    return logs
def main():
    prior={'4511290951726598656'}
    for name in ['development','holdout','pilot','phase7','phase8']:
        prior.update(pd.read_csv(ROOT/f'01_data/{name}/sample.csv',dtype={'source_id':str}).source_id)
    logs=[]
    with cf.ThreadPoolExecutor(max_workers=4) as pool:
        for f in cf.as_completed([pool.submit(run,z) for z in CELLS]):
            l=f.result();logs.extend(l);Q.save(V/'catalogue_manifest.json',logs);print('CATALOGUE',l[-1]['field'],l[-1]['group'],l[-1]['status'],l[-1].get('n'),flush=True)
    frames=[]
    for f,k,*_ in CELLS:
        p=C/f'{f}_{k}.csv'
        if p.exists():
            d=pd.read_csv(p,dtype={'source_id':str});d['field']=f;d['group']=k;d['previously_seen']=d.source_id.isin(prior);frames.append(d)
    d=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame(columns=['source_id','field','group','previously_seen'])
    assert d.source_id.is_unique;d.to_csv(D/'sample.csv',index=False);print('SELECTED',len(d),flush=True)
if __name__=='__main__':main()
