"""Locked nested predictive gain concentration and full-visit refit check."""
import tempfile
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P
from phase9_detector import ROOT
V=ROOT/'03_validation/phase10'

def gain_metrics(t):
    assert t.transit_id.is_unique and len(t)>0
    assert np.isfinite(t[['null_sq_pull','ellis_sq_pull','point_sq_pull']].to_numpy()).all()
    t=t.copy(); t['gain']=t.null_sq_pull-t.ellis_sq_pull
    gains=t.groupby('visit',sort=True).gain.sum(); top=int(gains.idxmax()); positive=gains.clip(lower=0).sum()
    return dict(influence_top_visit=top,influence_total_gain=float(gains.sum()),
                influence_top_gain=float(gains.loc[top]),influence_gain_without_top=float(gains.sum()-gains.loc[top]),
                influence_positive_share=float(gains.loc[top]/positive) if positive>0 else np.nan,
                influence_fold0_gain=float(t.loc[t.fold==0,'gain'].sum()),influence_fold1_gain=float(t.loc[t.fold==1,'gain'].sum()))

def screen(s,sid,f,c,shift,dat,prev,evidence):
    z=dict(influence_screened=False,influence_status='not_conditional_flag',influence_ablation_pass=False,influence_refit_pass=False)
    if not prev.get('conditional_predictive',False):return z
    z['influence_status']='unevaluable'
    try:
        t=pd.read_csv(evidence/'conditional_predictions.csv',dtype={'transit_id':str})
        p,a=P.quality_tables(s,c); group=P.visits(a)
        assert set(t.transit_id)==set(a.transit_id)
        assert np.array_equal(t.visit.to_numpy(),P.match(group,a.transit_id,t.transit_id))
        m=gain_metrics(t);z.update(m)
        np.testing.assert_allclose(m['influence_total_gain'],prev['conditional_null_gap'],rtol=1e-8,atol=1e-6)
        z['influence_ablation_pass']=bool(m['influence_gain_without_top']>=9)
        top=m['influence_top_visit']; keep=group!=top;ids=set(a.transit_id[keep])
        z.update(influence_removed_n=int((~keep).sum()),influence_remaining_n=int(keep.sum()))
        fq=P.match(f,s.p.transit_id,p.transit_id);wq=a.w.to_numpy()+P.convert_shift(c,shift,a.transit_id,agis=True)
        with tempfile.TemporaryDirectory(prefix='phase10-influence-') as tmp:
            ss=P.create_subset(tmp,'max_gain_removed',sid,p[p.transit_id.isin(ids)],a[a.transit_id.isin(ids)],25)
            if ss is None:z['influence_status']='subset_unavailable';return z
            q=P.fit_subset(ss,P.match(fq,p.transit_id,ss.p.transit_id),P.match(wq,a.transit_id,ss.a.transit_id))
        if not np.isfinite([q['delta'],q['ellis_improvement']]).all():
            z['influence_status']='nonfinite_refit';return z
        z.update(influence_refit_delta=float(q['delta']),influence_refit_improvement=float(q['ellis_improvement']),
                 influence_refit_pass=bool(q['delta']>=15 and q['ellis_improvement']>=25),influence_status='evaluated')
        z['influence_screened']=bool(z['influence_ablation_pass'] and z['influence_refit_pass'])
    except Exception as exc:
        z.update(influence_status='error',influence_error=repr(exc))
    finally:F.D=dat
    return z
