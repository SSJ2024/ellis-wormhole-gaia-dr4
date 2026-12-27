"""Verify all 1,694 frozen validation injections against draws and real cadences."""
import hashlib,json,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np,pandas as pd
import dev_fit as F,phase8_detector as P8,phase11_simulate as S11,phase12_galactic_sim as G12
ROOT=Path(__file__).resolve().parents[1]
V=ROOT/'03_validation/phase13b'
def verify_source(args):
    dat,sid,rows=args;dat=ROOT/dat;F.D=dat
    s=F.Search(sid,1.,1.);c=P8.ccd_data(s,dat,sid)
    out=[]
    for r in rows:
        p=ROOT/r['injection_path'];assert hashlib.sha256(p.read_bytes()).hexdigest()==r['injection_sha256']
        ratio,shift=G12.gen_signal(s,c,r,S11,P8)
        alshift=P8.convert_shift(c,shift,s.a.transit_id)
        products=dict(ratio=ratio,ccd_shift=shift,G_flux=s.ft+s.fbase*(ratio-1),AL=s.wa+alshift,al_shift=alshift)
        maxerr={}
        with np.load(p,allow_pickle=False) as ar:
            for k,v in products.items():
                np.testing.assert_allclose(ar[k],v,rtol=1e-9,atol=1e-8,err_msg=f'{sid} {r["trial"]} {k}')
                maxerr[k]=float(np.max(np.abs(ar[k]-v)))
        out.append(dict(source_id=sid,trial=r['trial'],truth=r['truth'],**{f'max_abs_{k}':v for k,v in maxerr.items()}))
    return out
def main():
    start=time.monotonic();jobs=[];bad=[]
    for cohort,dat in [('phase12_holdout','01_data/phase12'),('phase13_holdout','01_data/phase13_holdout')]:
        path=ROOT/'03_validation'/cohort/'sim'
        manifest=json.loads((path/'draws_manifest.json').read_text())
        assert hashlib.sha256((path/'draws.csv').read_bytes()).hexdigest()==manifest.get('draws_sha256',manifest.get('draws.csv'))
        d=pd.read_csv(path/'draws.csv',dtype={'source_id':str,'trial':str})
        s=pd.read_csv(path/'injection_scores.csv',dtype={'source_id':str,'trial':str},usecols=['source_id','trial','injection_path','injection_sha256'])
        d=d.merge(s,on=['source_id','trial'],validate='one_to_one')
        assert len(d)==len(s)
        for sid,g in d.groupby('source_id'):
            jobs.append((dat,sid,g.to_dict('records')))
    out=[]
    with ProcessPoolExecutor(max_workers=2) as ex:
        m={ex.submit(verify_source,j):j[1] for j in jobs}
        for f in as_completed(m):
            try:out+=f.result()
            except Exception as e:bad.append(dict(source_id=m[f],error=repr(e)))
    pd.DataFrame(out).to_csv(V/'injection_reconstruction.csv',index=False)
    result=dict(n_expected=1694,n_verified=len(out),n_source_failures=len(bad),failures=bad,seconds=time.monotonic()-start)
    (V/'injection_reconstruction.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)
    assert len(out)==1694 and not bad
if __name__=='__main__':main()
