"""Phase 11 locked catalogue cells, public TAP and DataLink. Resume pending official jobs."""
import concurrent.futures as cf, json,argparse
import pandas as pd
import phase7_catalogue as Q
import phase6_pilot as B
from phase10_catalogue import denied
from holdout_retrieve import ROOT
V=ROOT/'03_validation/phase11';D=ROOT/'01_data/phase11';C=D/'catalogue'
Q.V=V;Q.D=D;Q.C=C
B.D=D;B.R=D/'raw';B.B=D/'batches';B.C=C;B.V=V
FIELDS=[('F9',15.,-35.),('F10',135.,-45.),('F11',190.,35.),('F12',330.,-10.)]
GROUPS=[('stable',16,"gs.phot_variable_flag='NON_VARIABLE'"),('unclassified',24,"gs.phot_variable_flag IN ('VARIABLE','POSSIBLE') AND gs.phot_variable_best_class IS NULL"),('classified',9,"gs.phot_variable_flag='VARIABLE' AND gs.phot_variable_best_class IS NOT NULL AND gs.phot_variable_best_class NOT IN ('MICROLENSING')")]
CELLS=[(f,k,ra,dec,n,where,50_000_000) for f,ra,dec in FIELDS for k,n,where in GROUPS]
# phase10_catalogue monkey-patches Q.query; its wrapper still uses the original
basequery=Q.query
def query(cell,limit):
    q=basequery(cell,limit)
    if cell[1]!='stable':q=q.replace('gs.astrometric_matched_transits>=45 AND gs.ruwe<1.4','gs.astrometric_matched_transits>=30 AND gs.ruwe<2.0')
    return q
Q.query=query
def one(cell):
    out=[]
    for lim in [50_000_000,500_000_000,None]:
        r=Q.one(cell,lim);out.append(dict(r))
        if r['status']=='submit_failed' and not denied(r):
            r=Q.one(cell,lim);out.append(dict(r))
        if r['status']!='short_prefix':break
    return out
def run():
    prior={'4511290951726598656'}
    for p in (ROOT/'01_data').glob('*/sample.csv'):
        if p.parent!=D:prior.update(pd.read_csv(p,dtype={'source_id':str}).source_id)
    logs=[]
    with cf.ThreadPoolExecutor(max_workers=4) as pool:
        for fut in cf.as_completed([pool.submit(one,z) for z in CELLS]):
            l=fut.result();logs+=l;Q.save(V/'catalogue_manifest.json',logs)
            print('CAT',l[-1]['field'],l[-1]['group'],l[-1]['status'],l[-1].get('n'),l[-1].get('error',''),flush=True)
    frames=[]
    for f,k,*_ in CELLS:
        p=C/f'{f}_{k}.csv'
        if p.exists():
            t=pd.read_csv(p,dtype={'source_id':str});t['field']=f;t['group']=k;t['previously_seen']=t.source_id.isin(prior);frames.append(t)
    t=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame(columns=['source_id','field','group','previously_seen'])
    assert t.source_id.is_unique
    t.to_csv(D/'sample.csv',index=False)
    ids=t.loc[t.previously_seen.eq(False),'source_id'].tolist()
    print('SELECTED',len(ids),'/',sum(z[4] for z in CELLS),flush=True)
    products=['epoch_photometry','epoch_astrometry'];logs=[]
    def batches(jobs):
        with cf.ThreadPoolExecutor(max_workers=6) as pool:
            for fut in cf.as_completed([pool.submit(B.batch,j) for j in jobs]):
                logs.append(fut.result());Q.save(V/'real/batch_manifest.json',logs)
    batches([(ids[i:i+5],p) for p in products for i in range(0,len(ids),5)])
    received={(x['source_id'],r['product']) for r in logs for x in r['received']}
    if logs and not all(denied(r) for r in logs):
        jobs=[]
        for p in products:
            rem=[i for i in ids if (i,p) not in received]
            jobs += [(rem[i:i+3],p) for i in range(0,len(rem),3)]
        batches(jobs)
    Q.save(V/'real/batch_manifest.json',logs)
    received={(x['source_id'],r['product']) for r in logs for x in r['received']}
    pd.DataFrame([dict(source_id=r.source_id,field=r.field,group=r.group,previously_seen=r.previously_seen,has_phot=(r.source_id,'epoch_photometry') in received,has_ast=(r.source_id,'epoch_astrometry') in received) for r in t.itertuples()],columns=['source_id','field','group','previously_seen','has_phot','has_ast']).to_csv(V/'real/acquisition_audit.csv',index=False)
    print('ACQUISITION_DONE',len(ids),'pairs',sum((i,products[0]) in received and (i,products[1]) in received for i in ids),flush=True)
if __name__=='__main__':run()
