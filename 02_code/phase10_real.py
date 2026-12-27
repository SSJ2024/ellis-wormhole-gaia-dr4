"""Independent real-star control scoring after the locked Phase10 acquisition."""
import argparse, concurrent.futures as cf,json,traceback
import numpy as np,pandas as pd
import dev_fit as F,dev_prepare as Prep
import phase8_detector as P8, phase9_detector as P9, phase10_influence as P10
ROOT=F.ROOT;D=ROOT/'01_data/phase10';V=ROOT/'03_validation/phase10/real'

def ingest(sid):
    Prep.D=D;Prep.R=D/'raw';Prep.O=D/'derived'
    try:return Prep.process(sid)
    except Exception as e:return dict(source_id=sid,status='failure',error=repr(e))

def score(sid):
    F.D=D
    try:
        s=F.Search(sid,1.,1.);c=P8.ccd_data(s,D,sid);_,aq=P8.quality_tables(s,c)
        ep=V/sid
        ref,q=P8.reference(s,sid,s.ft,s.wa,D)
        shift=np.zeros(len(c))
        z8=P8.screen(s,sid,s.ft,s.wa,c,shift,q,ref,D,ep)
        z9=P9.screen(s,sid,s.ft,s.wa,c,shift,q,ref,D,z8,ep)
        z10=P10.screen(s,sid,s.ft,c,shift,D,z9,ep)
        return dict(source_id=sid,n_transits=len(s.p),n_agis_transits=len(aq),agis_ccd_fraction=float(c.agis.mean()),**ref,**z8,**z9,**z10)
    except Exception as e:return dict(source_id=sid,fit_error=repr(e),traceback=traceback.format_exc())

def write(p,rows,cols):
    tmp=p.with_suffix('.tmp');(pd.DataFrame(rows) if rows else pd.DataFrame(columns=cols)).to_csv(tmp,index=False);tmp.replace(p)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=5);ap.add_argument('--ingest-only',action='store_true');args=ap.parse_args()
    audit=pd.read_csv(V/'acquisition_audit.csv',dtype={'source_id':str})
    ids=audit.loc[audit.has_phot.eq(True)&audit.has_ast.eq(True)&audit.previously_seen.eq(False),'source_id'].tolist()
    ip=V/'ingest.csv';sp=V/'scores.csv';fp=V/'fit_failures.csv'
    ig=pd.read_csv(ip,dtype={'source_id':str}).to_dict('records') if ip.exists() else []
    done={r['source_id'] for r in ig}
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for fut in cf.as_completed([pool.submit(ingest,i) for i in ids if i not in done]):
            r=fut.result();ig.append(r);write(ip,ig,['source_id','status']);print('INGEST',r['source_id'],r['status'],flush=True)
    write(ip,ig,['source_id','status'])
    if args.ingest_only:return
    valid=[r['source_id'] for r in ig if r['status']=='ok']
    rows=pd.read_csv(sp,dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str}).to_dict('records') if sp.exists() else []
    fail=[]
    already={r['source_id'] for r in rows}
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for fut in cf.as_completed([pool.submit(score,i) for i in valid if i not in already]):
            r=fut.result()
            if 'fit_error' in r:fail.append(r);write(fp,fail,['source_id','fit_error'])
            else:rows.append(r);write(sp,rows,['source_id','conditional_predictive','influence_screened'])
            print('REAL SCORE',len(rows),'/',len(valid),r['source_id'],r.get('wide_after_orbit'),r.get('conditional_predictive'),r.get('influence_screened'),flush=True)
    write(sp,rows,['source_id','conditional_predictive','influence_screened']);write(fp,fail,['source_id','fit_error'])
    audit['ingested']=audit.source_id.isin(valid);audit['scored']=audit.source_id.isin({r['source_id'] for r in rows})
    audit.to_csv(V/'audit.csv',index=False)
    print('REAL COMPLETE',len(audit),'selected',len(valid),'valid',len(rows),'scored',flush=True)
if __name__=='__main__':main()
