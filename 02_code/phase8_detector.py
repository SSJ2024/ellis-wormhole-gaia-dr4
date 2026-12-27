"""Locked Phase 8 post-reference screening and predictive validation."""
import json, tempfile, time
from pathlib import Path
import numpy as np,pandas as pd
from scipy.interpolate import BSpline
import dev_fit as F
from prepare import matrix
from holdout_fit import robust
from phase6_wide import Wide,wide_robust,wide_evidence
from dip_veto import Dips
from phase6_orbit import Orbit
ROOT=F.ROOT;V=ROOT/'03_validation/phase8';D=ROOT/'01_data/phase8'
def visits(a):
    assert a.t.is_monotonic_increasing
    return np.r_[0,np.cumsum(np.diff(a.t)>1)].astype(int)
def aggregate(c):
    rows=[]
    for tr,g in c.groupby('transit_id'):
        wt=1/g.sigma.to_numpy()**2;wt/=wt.sum()
        r={k:np.dot(wt,g[k]) for k in ['t','t_native','w','sin','cos','parallax_factor_al','parallax_factor_ac']}
        r.update(sigma=1/np.sqrt(np.sum(1/g.sigma**2)),n_ccd=len(g),transit_id=tr)
        r['scan_deg']=np.rad2deg(np.arctan2(r['sin'],r['cos']))
        r['p_e']=r['parallax_factor_al']*r['sin']-r['parallax_factor_ac']*r['cos']
        r['p_n']=r['parallax_factor_al']*r['cos']+r['parallax_factor_ac']*r['sin']
        rows.append(r)
    return pd.DataFrame(rows).sort_values('t') if rows else pd.DataFrame()
def quality_tables(s,c):
    aa=aggregate(c[c.agis])
    if aa.empty:return s.p.iloc[:0].copy(),s.a.iloc[:0].copy()
    p=s.p.drop(columns=['t','p_e','p_n','time_diff_s']).merge(aa[['transit_id','t','p_e','p_n']],on='transit_id',validate='one_to_one')
    p['time_diff_s']=(p.g_obs_time-p.t)*86400
    p=p[p.time_diff_s.abs()<90].sort_values('g_obs_time');aa=aa[aa.transit_id.isin(p.transit_id)].sort_values('t')
    return p,aa
def ccd_data(s,dat,sid):
    c=pd.read_csv(dat/'derived'/sid/'astrometry_ccd.csv',dtype={'transit_id':str})
    c=c[c.selected & c.transit_id.isin(s.a.transit_id)].copy()
    c['p_e']=c.parallax_factor_al*c.sin-c.parallax_factor_ac*c.cos
    c['p_n']=c.parallax_factor_al*c.cos+c.parallax_factor_ac*c.sin
    agg=aggregate(c).set_index('transit_id').loc[s.a.transit_id]
    np.testing.assert_allclose(agg.w,s.wa,rtol=1e-10,atol=1e-8)
    np.testing.assert_allclose(agg.sigma,s.a.sigma,rtol=1e-10,atol=1e-8)
    return c
def match(values,ids,target):
    return pd.Series(values,index=ids).loc[target].to_numpy()
def convert_shift(c,shift,ids,agis=False):
    z=c.copy();z['signal']=shift;z['weight']=1/z.sigma**2;z['weighted']=z.signal*z.weight
    if agis:z=z[z.agis]
    g=z.groupby('transit_id')[['weight','weighted']].sum();return (g.weighted/g.weight).loc[ids].to_numpy()
def persist_subset(tmp,label,sid,p,a):
    path=Path(tmp)/label;out=path/'derived'/sid;out.mkdir(parents=True,exist_ok=True)
    p.to_csv(out/'photometry_transit.csv',index=False);a.to_csv(out/'astrometry_transit.csv',index=False)
    return path
def create_subset(tmp,label,sid,p,a,min_n):
    if len(p)<min_n or len(a)<min_n or np.linalg.matrix_rank(matrix(a))<5:return None
    F.D=persist_subset(tmp,label,sid,p,a)
    return F.Search(sid,1.,1.)
def reference(s,sid,f,w,dat,wide=None):
    F.D=dat;start=time.monotonic()
    old=s.compare(f,w,'joint');r=robust(s,sid,f,w,old,'joint')
    q=(wide or Wide(s)).compare(f,w,old);z=wide_robust(s,sid,f,w,q)
    dip=np.nan;orbit=np.nan;name=''
    if r['robust_flag'] or z['robust_flag']:
        name,dd=Dips(s).fit(f,w);dip=dd[name]
    oldfinal=bool(r['robust_flag'] and dip-old['ellis_chi2']>=15)
    widefinal=bool(z['robust_flag'] and dip-q['ellis_chi2']>=15)
    if oldfinal or widefinal:orbit=Orbit(s).fit(f,w)['orbit_chi2']
    res={**{'old_'+k:v for k,v in {**old,**r}.items()},**{'wide_'+k:v for k,v in {**q,**z}.items()},'old_final_flag':oldfinal,'wide_final_flag':widefinal,'wide_after_orbit':bool(widefinal and orbit-q['ellis_chi2']>=15),'dip_model':name,'dip_chi2':dip,'orbit_chi2':orbit,'reference_seconds':time.monotonic()-start}
    return res,q
def fit_subset(s,f,w):
    old=s.compare(f,w,'joint');return Wide(s).compare(f,w,old)
def channel(s,f,w,q,prefix=''):
    ev=wide_evidence(s,f,w,q);g0,a0=s.null(f,w)
    n=len(s.p);ge=ev.g_e.sum();ae=ev.al_e.sum()
    o=dict(g_chi2=float(ge),al_chi2=float(ae),g_chi2_per_obs=float(ge/n),al_chi2_per_obs=float(ae/n),
        delta_g=float((ev.g_p-ev.g_e).sum()),delta_al=float((ev.al_p-ev.al_e).sum()),
        g_improvement=float(g0-ge),al_improvement=float(a0-ae),
        channel_pass=bool(g0-ge>=9 and a0-ae>=9 and (ev.al_p-ev.al_e).sum()>=5),
        absolute_pass=bool(ge/n<=2 and ae/n<=2))
    return {prefix+k:v for k,v in o.items()},ev
def conventional(s,f,w,q):
    t=s.tp-s.tp.min();N=2*len(t);g0,a0=s.null(f,w);rows=[('constant',g0+a0+6*np.log(N))]
    for spacing in [100,200,400]:
        knots=np.r_[[0.]*4,np.arange(spacing,t.max(),spacing),[t.max()]*4]
        M=BSpline.design_matrix(t,knots,3).toarray()/s.sf[:,None]
        y=f/s.sf;co,_,rank,_=np.linalg.lstsq(M,y,rcond=None);rr=y-M@co
        rows.append((f'spline_{spacing}d',float(rr@rr+a0+(rank+5)*np.log(N))))
    name,bic=min(rows,key=lambda x:x[1]);ebic=q['ellis_chi2']+13*np.log(N)
    return dict(conventional_best=name,conventional_criterion=bic,ellis_criterion=ebic,conventional_gap=bic-ebic,conventional_pass=bool(bic>=ebic),**{'conv_'+name:v for name,v in rows})
def model_shift(s,q,name):
    x=np.array([q[name+'_t0'],np.log(q[name+'_tE']),np.log(abs(q[name+'_u0'])),q[name+'_phi'],q[name+'_piE']])
    ue,un,u=F.track(s.ta,s.ae,s.an,x,np.sign(q[name+'_u0']));ma,sc=F.MODELS[name](u);frac=q[name+'_frac'];weight=frac*ma/(1-frac+frac*ma)
    return q[name+'_thetaE']*sc*(ue*s.s+un*s.c)*weight
def predict_fold(sid,qs,fq,wq,group,train,tmp):
    mask=(group%2)==train;ids=set(qs.a.transit_id[mask])
    p=qs.p[qs.p.transit_id.isin(ids)];a=qs.a[qs.a.transit_id.isin(ids)]
    if len(set(group[mask]))<3:return None
    tr=create_subset(tmp,'fold'+str(train),sid,p,a,12)
    if tr is None:return None
    ff=match(fq,qs.p.transit_id,tr.p.transit_id);ww=match(wq,qs.a.transit_id,tr.a.transit_id)
    q=fit_subset(tr,ff,ww)
    result={'train_n':len(tr.a),'test_n':int((~mask).sum())}
    for name in ['null','point','ellis']:
        trshift=np.zeros(len(tr.a)) if name=='null' else model_shift(tr,q,name)
        shift=np.zeros(len(qs.a)) if name=='null' else model_shift(qs,q,name)
        co=np.linalg.lstsq(tr.Xw,(ww-trshift)/tr.sw,rcond=None)[0]
        yhat=qs.X@co+shift
        res=(wq[~mask]-yhat[~mask])/qs.sw[~mask]
        result[name+'_test_chi2']=float(res@res)
    return result
def screen(s,sid,f,w,c,ccd_shift,q,ref,dat,evidence_path=None):
    result=dict(quality_screened=False,predictive_screened=False,screen_status='not_reference_flag')
    if not ref['wide_after_orbit']:return result
    start=time.monotonic();result['screen_status']='evaluated'
    x,ev=channel(s,f,w,q);result.update(x);result.update(conventional(s,f,w,q))
    if evidence_path is not None:
        evidence_path.mkdir(parents=True,exist_ok=True)
        ev.to_csv(evidence_path/'full_evidence.csv',index=False)
    p,a=quality_tables(s,c);result['quality_n']=len(a);result['quality_removed_transits']=len(s.a)-len(a)
    result['quality_ccd_fraction']=float(c.agis.mean())
    result['quality_initial']=False;result['quality_channel_pass']=False;result['quality_absolute_pass']=False;result['visit_pass']=False
    result['predictive_status']='not_quality_screened'
    with tempfile.TemporaryDirectory(prefix='phase8-') as tmp:
        try:
            qs=create_subset(tmp,'agis',sid,p,a,25)
            if qs is None:
                result['screen_status']='quality_unavailable';return result
            fq=match(f,s.p.transit_id,qs.p.transit_id)
            wq=qs.wa+convert_shift(c,ccd_shift,qs.a.transit_id,agis=True)
            z=fit_subset(qs,fq,wq)
            result.update(quality_delta=z['delta'],quality_improvement=z['ellis_improvement'],quality_initial=bool(z['ellis_flag']))
            x,qe=channel(qs,fq,wq,z,'quality_');result.update(x)
            group=visits(qs.a);qe['visit']=match(group,qs.a.transit_id,qe.transit_id)
            top=int(qe.groupby('visit').gap.sum().idxmax());keep=group!=top;ids=set(qs.a.transit_id[keep])
            result.update(quality_visits=len(np.unique(group)),removed_visit=top,removed_visit_n=int((~keep).sum()),removed_visit_gap=float(qe.loc[qe.visit==top,'gap'].sum()),visit_remaining=int(keep.sum()))
            if evidence_path is not None:qe.to_csv(evidence_path/'agis_evidence.csv',index=False)
            ds=create_subset(tmp,'visit_removed',sid,qs.p[qs.p.transit_id.isin(ids)],qs.a[qs.a.transit_id.isin(ids)],25)
            if ds is None:
                result['screen_status']='visit_unavailable';return result
            dq=fit_subset(ds,match(fq,qs.p.transit_id,ds.p.transit_id),match(wq,qs.a.transit_id,ds.a.transit_id))
            result.update(visit_delta=dq['delta'],visit_improvement=dq['ellis_improvement'],visit_pass=bool(dq['ellis_flag']))
            result['quality_screened']=bool(all(result[k] for k in ['channel_pass','absolute_pass','conventional_pass','quality_initial','quality_channel_pass','quality_absolute_pass','visit_pass']))
            if result['quality_screened']:
                rows=[predict_fold(sid,qs,fq,wq,group,k,tmp) for k in [0,1]]
                if any(r is None for r in rows):result['predictive_status']='fold_unavailable'
                else:
                    totals={name:sum(r[name+'_test_chi2'] for r in rows) for name in ['null','point','ellis']}
                    result.update(**{'predictive_'+k+'_chi2':v for k,v in totals.items()},predictive_null_gap=totals['null']-totals['ellis'],predictive_point_gap=totals['point']-totals['ellis'],predictive_status='evaluated')
                    result['predictive_screened']=bool(result['predictive_null_gap']>=9 and result['predictive_point_gap']>=0)
                    for k,row in enumerate(rows):result.update({f'fold{k}_{i}':v for i,v in row.items()})
            result['screen_seconds']=time.monotonic()-start
            return result
        finally:F.D=dat
