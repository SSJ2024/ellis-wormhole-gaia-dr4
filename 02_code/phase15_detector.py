"""P15R is an additional conventional-model veto after the unchanged P13b detector.
No injected labels, truth parameters, or fold test values enter fitting. New vetoes
use full sample BIC as model comparison, never claim new held-out prediction.
"""
from pathlib import Path
import numpy as np,pandas as pd
import phase13b_detector as B
import phase15_competitor as C
BIC_MIN=0.
def veto(s,c,f,w,z,evidence=None):
    out=dict(p15r_screened=False,p15r_strict_screened=False,p15r_status=z.get('p13b_status','error'),p15r_joint_evaluated=False,p15r_smooth_evaluated=False)
    if not z.get('p13b_screened',False):return out
    ep=Path(evidence) if evidence is not None else None
    try:
        vals=[('joint'+str(k),C.joint_point_scan(s,c,f,w,z,k)) for k in C.HARMONICS]
        vals.append(('smooth_asym',C.smooth_asymmetric(s,f,w,z)))
        for label,r in vals:
            for name,v in r.items():
                if name not in ('pred_G','pred_AL'):out['p15r_'+label+'_'+name]=float(v)
            if ep is not None:
                ep.mkdir(parents=True,exist_ok=True)
                pd.DataFrame(dict(transit_id=s.p.transit_id,G_observed=f,G_pred=r['pred_G'])).to_csv(ep/(label+'_G.csv'),index=False)
                pd.DataFrame(dict(transit_id=s.a.transit_id,AL_observed=w,AL_pred=r['pred_AL'])).to_csv(ep/(label+'_AL.csv'),index=False)
        gap=min(r['bic_minus_ellis'] for _,r in vals);name=min(vals,key=lambda a:a[1]['bic_minus_ellis'])[0]
        out.update(p15r_joint_evaluated=True,p15r_smooth_evaluated=True,p15r_best_competitor=name,p15r_bic_gap=gap,p15r_status='passed' if gap>BIC_MIN else 'veto_'+name,p15r_screened=bool(gap>BIC_MIN),p15r_strict_screened=bool(gap>BIC_MIN and z.get('p13b_strict_screened',False)))
    except Exception as exc:out.update(p15r_status='error',p15r_error=repr(exc))
    return out
def screen(s,sid,f,w,c,shift,dat,prev_old=None,prev_wide=None,evidence=None,uw_obj=None):
    z=B.screen(s,sid,f,w,c,shift,dat,prev_old,prev_wide,evidence,uw_obj)
    return {**z,**veto(s,c,f,w,z,evidence)}
