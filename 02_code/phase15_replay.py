"""Retrospective carryover only: apply already locked P15R veto to old P13b flags."""
from pathlib import Path
import pandas as pd,numpy as np
import dev_fit as F
import phase8_detector as P8
import phase15_detector as D
from phase14_calibrate import atomic_csv
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase15'
def main():
    old=pd.read_csv(ROOT/'03_validation/phase13b_fresh/sim/injection_scores.csv',dtype={'source_id':str},low_memory=False)
    old=old[old.p13b_screened.eq(True)].reset_index(drop=True)
    assert len(old)==37 and old.truth.eq('ellis').all()
    out=V/'retrospective_ellis.csv';rows=pd.read_csv(out,dtype={'source_id':str}).to_dict('records') if out.exists() else []
    done={(r['source_id'],r['trial']) for r in rows}
    for q in old.to_dict('records'):
        sid=q['source_id'];trial=q['trial']
        if (sid,trial) in done:continue
        F.D=ROOT/q['data_dir'];s=F.Search(sid,1.,1.);c=P8.ccd_data(s,F.D,sid)
        with np.load(ROOT/q['injection_path'],allow_pickle=False) as a:f=a['G_flux'];w=a['AL']
        z=D.veto(s,c,f,w,q,V/'retrospective_evidence'/f'{sid}_{trial}')
        rows.append(dict(source_id=sid,trial=trial,truth='ellis',p13b_screened=True,old_injection_path=q['injection_path'],**z))
        atomic_csv(pd.DataFrame(rows),out)
        print(len(rows),sid,trial,z['p15r_status'],flush=True)
if __name__=='__main__':main()
