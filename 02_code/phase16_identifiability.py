"""Phase 16 conditional, visit-balanced conventional model comparison.

This is a *veto/abstention* on the locked P15R cascade, never a classifier
trained on labels. All G observations are conditioned on; each AL fold
accepts only its training AL values. All candidate AL predictions are
computed at actual selected CCD times then projected to transit means
for smooth conventional models. Ellis/point retain inherited transit model.
"""
from copy import copy
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, nnls, brentq
import phase8_detector as P8
import phase13b_detector as P13B
import dev_fit as F
import phase13_detector as P13
from phase13_fitter import UltraWide

WIDTHS=(15.,30.,60.,120.,240.,480.,600.)
LAGS=(-1.,0.,1.)
MIN_WIDTH=10.
MAX_WIDTH=600.
MAX_AL=100.  # mas, same scale as P13 ultra-wide
N_SEEDS=5
# A gap of exactly zero is ambiguity, not evidence for an exotic model.
EPS=1e-9

def visit_weights(group):
    _,inv,cnt=np.unique(group,return_inverse=True,return_counts=True)
    return np.sqrt(cnt[inv])

def _ccd_projection(qs,c):
    c=c[c.agis & c.transit_id.isin(qs.a.transit_id)].copy()
    idx=c.transit_id.map({v:i for i,v in enumerate(qs.a.transit_id)}).to_numpy(int)
    wt=1/c.sigma.to_numpy()**2
    den=np.bincount(idx,weights=wt,minlength=len(qs.a))
    if np.any(den<=0):raise ValueError('missing AGIS CCDs')
    t=c.t.to_numpy()
    wc=wt*c.cos.to_numpy();ws=wt*c.sin.to_numpy()
    def projection(t0,width):
        z=np.exp(-.5*((t-t0)/width)**2)
        return np.column_stack((np.bincount(idx,weights=ws*z,minlength=len(den))/den,
                                np.bincount(idx,weights=wc*z,minlength=len(den))/den))
    return projection

def bounded_vector(A,y):
    """Solve least squares on a 2-D ball exactly, by monotone ridge multiplier."""
    co=np.linalg.lstsq(A,y,rcond=1e-10)[0]
    if np.linalg.norm(co)<=MAX_AL:return co
    m=A.T@A;rhs=A.T@y
    eig,V=np.linalg.eigh(m);v=V.T@rhs
    eig=np.maximum(eig,0)
    def norm(l):return np.linalg.norm(v/np.maximum(eig+l,1e-30))-MAX_AL
    hi=max(np.linalg.norm(rhs)/MAX_AL,1e-12)
    while norm(hi)>0:hi*=2
    lo=max(1e-18,hi*1e-14)
    lam=lo if norm(lo)<=0 else brentq(norm,lo,hi,xtol=max(1e-20,hi*1e-12))
    return V@(v/np.maximum(eig+lam,1e-30))

def tied_fold(qs,c,fq,train_al,mask,projection=None):
    """Conditional joint fit: nonnegative bump/dips, shared width, bounded lag.
    Only training AL enters shape optimization and linear astrometric coefficients.
    """
    mask=np.asarray(mask,dtype=bool);y=np.asarray(train_al,dtype=float)
    if y.shape!=(int(mask.sum()),):raise ValueError('training AL length mismatch')
    tr=P13B.training_geometry(qs,mask)
    if tr is None:raise ValueError('rank-deficient fold')
    proj=_ccd_projection(qs,c) if projection is None else projection
    yf=np.asarray(fq)/qs.sf;yw=y/tr.sw;ay=tr.pro(yw)
    scale=max(np.linalg.norm(yf),1)
    tmin,tmax=float(qs.tp.min()),float(qs.tp.max())
    lo=np.array([tmin,np.log(MIN_WIDTH),-1.]);hi=np.array([tmax,np.log(MAX_WIDTH),1.])
    def gcalc(t,width):
        k=lambda center:np.exp(-.5*((qs.tp-center)/width)**2)
        # Positive flux everywhere, central bump nonnegative, symmetric dips
        # bounded by half baseline. Basis is equivalent to base+bump-dips.
        M=np.column_stack([np.ones(len(qs.tp)),k(t),1-.5*(k(t-2*width)+k(t+2*width))])/qs.sf[:,None]
        coef=nnls(M,yf/scale,maxiter=100)[0]*scale
        return yf-M@coef,coef
    def calc(p,detail=False):
        t,lw,lag=p;width=np.exp(lw);rg,gco=gcalc(t,width)
        H=proj(t+lag*width,width);Hw=H[mask]/tr.sw[:,None];A=Hw-tr.U@(tr.U.T@Hw)
        co=bounded_vector(A,ay);ra=ay-A@co
        if detail:
            Xcoef=np.linalg.lstsq(tr.Xw,(y-H[mask]@co)/tr.sw,rcond=None)[0]
            return np.r_[rg,ra],qs.X@Xcoef+H@co,gco,co,Xcoef
        return np.r_[rg,ra]
    # Rank deterministic G+training-AL grid, with all photometric epochs known.
    # Center grid spans full window, includes actual epochs for short events.
    best=None;grid=[]
    for width in WIDTHS:
        centers=np.unique(np.r_[np.linspace(tmin,tmax,max(9,int(np.ceil((tmax-tmin)/max(15,width)))+1)),qs.tp])
        for t in centers:
            for lag in LAGS:
                p=np.array([t,np.log(width),lag]);rr=calc(p);val=float(rr@rr)
                grid.append((val,p))
    grid.sort(key=lambda z:z[0]);seeds=[];best=grid[0];nconv=0
    for val,p in grid:
        if any(abs(p[0]-z[0])<max(12,np.exp(p[1])*.4) and abs(p[1]-z[1])<.5 and abs(p[2]-z[2])<.9 for z in seeds):continue
        seeds.append(p)
        fit=least_squares(calc,np.clip(p,lo+1e-8,hi-1e-8),bounds=(lo,hi),x_scale=[60,1,1],max_nfev=180,ftol=1e-7,xtol=1e-7,gtol=1e-7)
        nconv+=int(fit.success);val=float(fit.fun@fit.fun)
        if val<best[0]:best=(val,fit.x.copy())
        if len(seeds)>=N_SEEDS:break
    res,pred,gco,co,pos=calc(best[1],True)
    if not np.isfinite(pred).all():raise ValueError('nonfinite tied prediction')
    x=best[1]
    return pred,dict(t0=float(x[0]),width=float(np.exp(x[1])),lag=float(x[2]),chi2=float(res@res),
        baseline=float(gco[0]+gco[2]),bump=float(gco[1]),dip=float(.5*gco[2]),
        east=float(co[0]),north=float(co[1]),n_starts=len(seeds),n_converged=nconv,
        **{f'pos{i}':float(v) for i,v in enumerate(pos)})

def fold_predictions(qs,c,fq,train_al,mask,projection=None):
    """Shared API cannot access held-out AL. Both fits use same weights."""
    phy,q=P13B.fit_fold(qs,fq,train_al,mask)
    if phy is None:raise ValueError('missing physical fold')
    pred,info=tied_fold(qs,c,fq,train_al,mask,projection)
    return {**phy,'tied':pred[~mask]}, {**q,**{f'tied_{k}':v for k,v in info.items()}}

def score_tab(tab):
    """One unit of weight per visit. Delete largest support visit without refitting.
    This is an influence/identifiability criterion, NOT an independent p-value."""
    out={}
    for name in ('point','tied'):
        z=tab.assign(gap=tab[name+'_sq_pull']-tab['ellis_sq_pull']).groupby('visit').gap.mean()
        g=float(z.sum());worst=float(g-z.max())
        out.update({name+'_visit_gap':g,name+'_delete_best_gap':worst,
                    name+'_positive_visits':int((z>0).sum()),name+'_negative_visits':int((z<0).sum()),
                    name+'_transit_gap':float((tab[name+'_sq_pull']-tab['ellis_sq_pull']).sum())})
    passed=all(out[n+'_visit_gap']>EPS and out[n+'_delete_best_gap']>EPS for n in ('point','tied'))
    return {**out,'identified':bool(passed)}

def conditional_compare(qs,c,fq,wq):
    group=P8.visits(qs.a);gidx=np.searchsorted(np.unique(group),group);nf=min(P13.CV_FOLDS,len(np.unique(group)))
    if nf<3:raise ValueError('insufficient visits')
    # Conservative equal-visit proxy for correlated AL transits; not calibrated GLS.
    # Same weighting for physical and smooth fit. Raw sigma retained for test pulls.
    raw=qs.sw.copy();q=copy(qs);q.sw=raw*visit_weights(group)
    projection=_ccd_projection(q,c)
    tables=[];params=[]
    for k in range(nf):
        mask=gidx%nf!=k
        preds,info=fold_predictions(q,c,fq,np.asarray(wq)[mask].copy(),mask,projection)
        tab=pd.DataFrame(dict(transit_id=q.a.transit_id[~mask].to_numpy(),visit=group[~mask],fold=k,
                            observed_al=np.asarray(wq)[~mask],sigma_al=raw[~mask]))
        for name,p in preds.items():
            tab[name+'_pred_al']=p;tab[name+'_sq_pull']=((tab.observed_al-p)/raw[~mask])**2
        tables.append(tab);params.append(dict(fold=k,n_train=int(mask.sum()),n_test=int((~mask).sum()),**info))
    tab=pd.concat(tables,ignore_index=True)
    assert len(tab)==len(q.a) and tab.transit_id.is_unique and np.isfinite(tab.select_dtypes('number')).all().all()
    return score_tab(tab),tab,pd.DataFrame(params)

def veto(s,sid,c,f,ccd_shift,dat,baseline,evidence=None):
    """Strict P15R-only cascade; ambiguity is not a candidate or an error."""
    res=dict(p16_screened=False,p16_status='not_p15r_strict')
    if not baseline.get('p15r_strict_screened',False):
        if baseline.get('p15r_status') in ('error','unevaluable'):res['p16_status']=baseline['p15r_status']
        return res
    try:
        p,a=P8.quality_tables(s,c)
        with tempfile.TemporaryDirectory(prefix='phase16-') as tmp:
            qs=P8.create_subset(tmp,'agis',sid,p,a,25)
            if qs is None:return dict(p16_screened=False,p16_status='unevaluable')
            fq=P8.match(f,s.p.transit_id,qs.p.transit_id)
            wq=qs.wa+P8.convert_shift(c,ccd_shift,qs.a.transit_id,agis=True)
            z,tab,params=conditional_compare(qs,c,fq,wq)
            if evidence is not None:
                ep=Path(evidence);ep.mkdir(parents=True,exist_ok=True)
                tab.to_csv(ep/'p16_cv_predictions.csv',index=False)
                params.to_csv(ep/'p16_fold_parameters.csv',index=False)
                tab.assign(point_gap=tab.point_sq_pull-tab.ellis_sq_pull,tied_gap=tab.tied_sq_pull-tab.ellis_sq_pull).groupby('visit')[['point_gap','tied_gap']].mean().to_csv(ep/'p16_visit_gaps.csv')
            res.update({f'p16_{k}':v for k,v in z.items()},p16_screened=z['identified'],
                       p16_status='identified' if z['identified'] else 'ambiguous')
    except Exception as exc:res.update(p16_status='error',p16_error=repr(exc))
    finally:F.D=dat
    return res
