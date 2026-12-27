"""Fixed prospective catalogue expansion, using unchanged Phase7 helper."""
import pandas as pd,concurrent.futures as cf,json
import phase7_catalogue as Q
ROOT=Q.ROOT;D=ROOT/'01_data/phase8';V=ROOT/'03_validation/phase8';C=D/'catalogue'
Q.V=V;Q.D=D;Q.C=C
CELLS=[('F2','eclipsing',105.,-25.,15,"gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class='ECL'",500_000_000),('F3','stable',160.,25.,30,"gs.phot_variable_flag='NON_VARIABLE'",50_000_000)]
Q.CELLS=CELLS
def one(cell):
    res=Q.run(cell)
    if res[-1]['status']=='submit_failed':res+=Q.run(cell)
    return res
def main():
    prior={'4511290951726598656'}
    for name in ['development','holdout','pilot','phase7']:
        prior.update(pd.read_csv(ROOT/f'01_data/{name}/sample.csv',dtype={'source_id':str}).source_id)
    logs=[]
    with cf.ThreadPoolExecutor(max_workers=2) as ex:
        for fut in cf.as_completed([ex.submit(one,c) for c in CELLS]):
            logs+=fut.result();Q.save(V/'catalogue_manifest.json',logs)
            print('CATALOGUE',logs[-1]['field'],logs[-1]['status'],logs[-1].get('n'),flush=True)
    frames=[]
    for f,k,*_ in CELLS:
        p=C/f'{f}_{k}.csv'
        if p.exists():
            d=pd.read_csv(p,dtype={'source_id':str});d['field']=f;d['group']=k;d['previously_seen']=d.source_id.isin(prior);frames.append(d)
    d=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame(columns=['source_id','field','group','previously_seen'])
    assert d.source_id.is_unique
    d.to_csv(D/'sample.csv',index=False);print('SELECTED',len(d),flush=True)
if __name__=='__main__':main()
