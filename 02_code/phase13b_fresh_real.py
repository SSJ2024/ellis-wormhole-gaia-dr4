"""Score complete new F33-F36 real observations as unlabeled data, not negatives."""
from pathlib import Path
import argparse,json,traceback,hashlib
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np,pandas as pd
import dev_fit as F,phase8_detector as P8,phase13b_detector as B
from phase6_wide import Wide
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'01_data/phase13b_fresh';V=ROOT/'03_validation/phase13b_fresh/real'
def one(sid):
    F.D=D
    try:
        s=F.Search(sid,1.,1.);c=P8.ccd_data(s,D,sid);f=s.ft.copy();w=s.wa.copy();shift=np.zeros(len(c))
        old=s.compare(f,w,'joint');wide=Wide(s).compare(f,w,old)
        z=B.screen(s,sid,f,w,c,shift,D,prev_old=old,prev_wide=wide,evidence=V/'p13b_evidence'/sid)
        return dict(source_id=sid,truth='unlabeled_real',n_transits=len(s.a),**z)
    except Exception as exc:return dict(source_id=sid,truth='unlabeled_real',p13b_status='error',p13b_error=repr(exc),trace=traceback.format_exc())
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=3);args=ap.parse_args()
    d=pd.read_csv(V/'ingest.csv',dtype={'source_id':str});ids=sorted(d.loc[d.status.eq('ok'),'source_id'])
    path=V/'p13b_real_scores.csv'
    done=pd.read_csv(path,dtype={'source_id':str}).to_dict('records') if path.exists() else []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        jobs=[ex.submit(one,sid) for sid in ids if sid not in {r['source_id'] for r in done}]
        for t in as_completed(jobs):
            z=t.result();done.append(z);pd.DataFrame(done).to_csv(path,index=False);print(z['source_id'],z['p13b_status'],z.get('p13b_screened'),flush=True)
if __name__=='__main__':main()
