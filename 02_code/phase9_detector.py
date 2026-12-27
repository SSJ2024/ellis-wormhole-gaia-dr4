"""Locked complementary screening with photometry-conditioned AL holdout."""
import tempfile,time
import numpy as np,pandas as pd
import dev_fit as F
import phase8_detector as P
from prepare import matrix
ROOT=F.ROOT;V=ROOT/'03_validation/phase9';D=ROOT/'01_data/phase9'
def supported(z,prefix=''):
    # Same two-channel null support; require only no large AL contradiction.
    return bool(z.get(prefix+'g_improvement',-np.inf)>=9 and z.get(prefix+'al_improvement',-np.inf)>=9 and z.get(prefix+'delta_al',-np.inf)>=-9)
def make_training(sid,qs,mask):
    # The only adapter: allow unequal channel sizes in the unchanged optimizer.
    # Build the AL input from training rows only, all quality G rows.
    a=qs.a.loc[mask].copy();p=qs.p.copy();load=F.load
    assert len(a)<len(qs.a) and set(a.transit_id).isdisjoint(qs.a.loc[~mask,'transit_id'])
    if len(a)<12 or np.linalg.matrix_rank(matrix(a))<5:return None
    try:
        F.load=lambda x:(p.copy(),a.copy()) if x==sid else load(x)
        tr=F.Search(sid,1.,1.)
    finally:F.load=load
    assert tr.p.transit_id.tolist()==qs.p.transit_id.tolist()
    assert tr.a.transit_id.tolist()==qs.a.loc[mask,'transit_id'].tolist()
    np.testing.assert_allclose(tr.sf,qs.sf)
    np.testing.assert_allclose(tr.sw,qs.sw[mask])
    return tr
def conditional_fold(sid,qs,f,w,group,train):
    mask=group%2==train
    if len(np.unique(group[mask]))<3:return None,None
    tr=make_training(sid,qs,mask)
    if tr is None:return None,None
    # No held-out AL values enter this fit. All photometry allowed by protocol.
    train_w=w[mask].copy();q=P.fit_subset(tr,f.copy(),train_w)
    out=dict(train_al_n=len(tr.a),train_g_n=len(tr.p),test_al_n=int((~mask).sum()))
    tab=pd.DataFrame(dict(transit_id=qs.a.transit_id[~mask].to_numpy(),time=qs.ta[~mask],visit=group[~mask],fold=train,observed_al=w[~mask],sigma=qs.sw[~mask]))
    for name in ['null','point','ellis']:
        trshift=np.zeros(len(tr.a)) if name=='null' else P.model_shift(tr,q,name)
        shift=np.zeros(len(qs.a)) if name=='null' else P.model_shift(qs,q,name)
        co=np.linalg.lstsq(tr.Xw,(train_w-trshift)/tr.sw,rcond=None)[0]
        pred=qs.X[~mask]@co+shift[~mask]
        test=(w[~mask]-pred)/qs.sw[~mask]
        out[name+'_test_chi2']=float(test@test)
        tab[name+'_prediction']=pred;tab[name+'_sq_pull']=test**2
        if name!='null':
            for k in ['t0','tE','u0','phi','piE','thetaE','frac']:out[name+'_'+k]=q[name+'_'+k]
    return out,tab
def screen(s,sid,f,w,c,ccd_shift,q,ref,dat,previous,evidence=None):
    now=time.monotonic();z=dict(joint_supported=False,conditional_predictive=False,conditional_status='not_reference_flag')
    if not ref['wide_after_orbit']:return z
    z.update(joint_full_channel=supported(previous),joint_quality_channel=supported(previous,'quality_'),conditional_status='not_joint_supported')
    keep=['absolute_pass','conventional_pass','quality_initial','quality_absolute_pass','visit_pass']
    z['joint_supported']=bool(z['joint_full_channel'] and z['joint_quality_channel'] and all(previous.get(k,False)==True for k in keep))
    if not z['joint_supported']:return z
    p,a=P.quality_tables(s,c)
    with tempfile.TemporaryDirectory(prefix='phase9-') as tmp:
        try:
            qs=P.create_subset(tmp,'agis',sid,p,a,25)
            if qs is None:z['conditional_status']='quality_unavailable';return z
            fq=P.match(f,s.p.transit_id,qs.p.transit_id);wq=qs.wa+P.convert_shift(c,ccd_shift,qs.a.transit_id,agis=True)
            group=P.visits(qs.a)
            rows=[conditional_fold(sid,qs,fq,wq,group,k) for k in [0,1]]
            if any(row is None for row,_ in rows):z['conditional_status']='fold_unavailable';return z
            t=pd.concat([x[1] for x in rows],ignore_index=True).sort_values('time')
            assert len(t)==len(qs.a) and t.transit_id.is_unique and set(t.transit_id)==set(qs.a.transit_id)
            totals={name:sum(row[name+'_test_chi2'] for row,_ in rows) for name in ['null','point','ellis']}
            for name in totals:np.testing.assert_allclose(t[name+'_sq_pull'].sum(),totals[name])
            z.update(**{'conditional_'+k+'_chi2':v for k,v in totals.items()},conditional_null_gap=totals['null']-totals['ellis'],conditional_point_gap=totals['point']-totals['ellis'],conditional_status='evaluated')
            z['conditional_predictive']=bool(z['conditional_null_gap']>=9 and z['conditional_point_gap']>=-9)
            for k,(row,_) in enumerate(rows):z.update({f'conditional_fold{k}_{key}':val for key,val in row.items()})
            if evidence:
                evidence.mkdir(parents=True,exist_ok=True);t.to_csv(evidence/'conditional_predictions.csv',index=False)
            z['conditional_seconds']=time.monotonic()-now
            return z
        finally:F.D=dat
