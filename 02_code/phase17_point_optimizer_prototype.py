"""Post-Phase16 DEVELOPMENT ONLY; not part of locked P16 or its blind results.
Broaden the ordinary point-lens nonlinear search without true parameters or held-out AL.
Select by joint all-G + training-AL objective only. Use identical UltraWide bounds.
"""
from pathlib import Path
import tempfile,json,numpy as np,pandas as pd
from scipy.stats import qmc
from scipy.optimize import least_squares
import dev_fit as F
import phase8_detector as P8
import phase13b_detector as P13B
import phase16_identifiability as C
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase16';D=V/'blind';OUT=V/'diagnostics'
def dense_point(tr, f, train_al, baseline):
    """Only training geometry and training AL accepted. No injected truth input."""
    lo=np.r_[tr.lo,0.2];hi=np.r_[tr.hi,1.0];lo[1]=np.log(5.);hi[1]=np.log(3000.);hi[4]=3.;lo[3]=-np.pi;hi[3]=np.pi
    xf=f/tr.sf;ya=tr.pro(train_al/tr.sw);model=F.MODELS['point']
    def calc(par,sgn,detail=False):
        _,_,u=F.track(tr.tp,tr.e,tr.n,par[:5],sgn);mag,_=model(u);m=(1+par[5]*(mag-1))/tr.sf;f0=(m@xf)/max(m@m,1e-20)
        ue,un,u=F.track(tr.ta,tr.ae,tr.an,par[:5],sgn);ma,sc=model(u);fra=par[5];weight=fra*ma/(1-fra+fra*ma)
        k=tr.pro(sc*(ue*tr.s+un*tr.c)*weight/tr.sw);theta=np.clip((k@ya)/max(k@k,1e-20),0,100)
        rr=np.r_[xf-m*f0,ya-theta*k];return (rr,f0,theta) if detail else rr
    # Fixed global Sobol samples including nonzero parallax and continuous impact/blend/orientation.
    z=qmc.Sobol(d=7,scramble=True,seed=20261228).random_base2(m=16);xs=lo+(hi-lo)*z[:,:6];sg=np.where(z[:,6]<.5,-1.,1.)
    # Vectorized variable projection; only training arrays in AL term.
    def rank(x,sign):
        t0,lt,lu,ang,pie,fra=x.T;te=np.exp(lt);bb=sign*np.exp(lu);co=np.cos(ang);si=np.sin(ang)
        def components(t,e,n):
            qq=(t[None,:]-t0[:,None])/te[:,None]
            return qq*co[:,None]-bb[:,None]*si[:,None]-pie[:,None]*e,qq*si[:,None]+bb[:,None]*co[:,None]-pie[:,None]*n
        ue,un=components(tr.tp,tr.e,tr.n);mag,_=model(np.maximum(np.hypot(ue,un),1e-8));m=(1+fra[:,None]*(mag-1))/tr.sf
        g=(xf@xf)-(m@xf)**2/np.maximum(np.sum(m*m,axis=1),1e-20)
        ue,un=components(tr.ta,tr.ae,tr.an);ma,sc=model(np.maximum(np.hypot(ue,un),1e-8));weight=fra[:,None]*ma/(1-fra[:,None]+fra[:,None]*ma)
        k=sc*(ue*tr.s+un*tr.c)*weight/tr.sw;k-=k@tr.U@tr.U.T
        ky=k@ya;kk=np.sum(k*k,axis=1);theta=np.clip(ky/np.maximum(kk,1e-20),0,100)
        return g+(ya@ya)-2*theta*ky+theta*theta*kk
    val=np.concatenate([rank(xs[j:j+2048],sg[j:j+2048]) for j in range(0,len(xs),2048)])
    # Retain distinct duration strata and signs so narrow, high-parallax basins aren't crowded out.
    seeds=[]
    for a,b in zip([5,30,150,700],[30,150,700,3000.01]):
        for sign in (-1,1):
            indices=np.where((sg==sign)&(np.exp(xs[:,1])>=a)&(np.exp(xs[:,1])<b))[0];chosen=[]
            for j in indices[np.argsort(val[indices])]:
                xx=xs[j]
                if any(abs(xx[0]-yy[0])<max(5,.18*np.exp(xx[1])) and abs(xx[1]-yy[1])<.35 and abs(xx[2]-yy[2])<.5 and abs(xx[4]-yy[4])<.5 for yy in chosen):continue
                chosen.append(xx);seeds.append((sign,xx))
                if len(chosen)==5:break
    old=np.array([baseline['point_t0'],np.log(baseline['point_tE']),np.log(abs(baseline['point_u0'])),(baseline['point_phi']+np.pi)%(2*np.pi)-np.pi,baseline['point_piE'],baseline['point_frac']]);os=float(np.sign(baseline['point_u0']));seeds.append((os,old))
    best=None
    for sign, x in seeds:
        x=np.clip(x,lo+1e-8,hi-1e-8);rr=calc(x,sign);v=float(rr@rr)
        if best is None or v<best[0]:best=(v,sign,x.copy(),True)
        res=least_squares(lambda p:calc(p,sign),x,bounds=(lo,hi),x_scale=[100,1,1,1,.3,.3],max_nfev=250,ftol=1e-7,xtol=1e-7,gtol=1e-7);v=float(res.fun@res.fun)
        if v<best[0]:best=(v,sign,res.x.copy(),bool(res.success))
    chi,sign,x,ok=best;_,f0,theta=calc(x,sign,True)
    return dict(point_chi2=chi,point_t0=float(x[0]),point_tE=float(np.exp(x[1])),point_u0=float(sign*np.exp(x[2])),point_phi=float(x[3]),point_piE=float(x[4]),point_frac=float(x[5]),point_thetaE=float(theta),point_base_flux=float(f0),point_success=ok,point_at_bound=bool(np.any(np.isclose(x[[0,1,2,4,5]],lo[[0,1,2,4,5]],atol=1e-5)|np.isclose(x[[0,1,2,4,5]],hi[[0,1,2,4,5]],atol=1e-5)) or theta>100-1e-5),n_global_samples=len(xs),n_refinements=len(seeds))
def main():
    OUT.mkdir(exist_ok=True);rows=[]
    for r in pd.read_csv(V/'false_flags.csv',dtype={'source_id':str}).to_dict('records'):
        sid=r['source_id'];trial=r['trial'];dr=pd.read_csv(D/'draws.csv',dtype={'source_id':str});d=dr[dr.source_id.eq(sid)&dr.trial.eq(trial)].iloc[0]
        F.D=ROOT/d.data_dir;s=F.Search(sid,1.,1.);c=P8.ccd_data(s,F.D,sid);p,a=P8.quality_tables(s,c)
        ep=D/'evidence'/f'{sid}_{trial}';tab=pd.read_csv(ep/'p16_cv_predictions.csv',dtype={'transit_id':str});pars=pd.read_csv(ep/'p16_fold_parameters.csv')
        with tempfile.TemporaryDirectory() as tmp,np.load(ROOT/r['injection_path'],allow_pickle=False) as inj:
            q=P8.create_subset(tmp,'agis',sid,p,a,25);g=P8.visits(q.a);raw=q.sw.copy();q.sw=raw*C.visit_weights(g);f=P8.match(inj['G_flux'],s.p.transit_id,q.p.transit_id);w=q.wa+P8.convert_shift(c,inj['ccd_shift'],q.a.transit_id,agis=True)
            order=q.a.transit_id;out=tab.set_index('transit_id').loc[order].copy();out['prototype_point_pred_al']=np.nan;pp=[]
            for k in sorted(out.fold.unique()):
                mask=g%5!=k;tr=P13B.training_geometry(q,mask);old=pars[pars.fold.eq(k)].iloc[0].to_dict()
                z=dense_point(tr,f,w[mask].copy(),old);assert z['point_chi2']<=old['point_chi2']+1e-4
                shift=P8.model_shift(q,z,'point');coef=np.linalg.lstsq(q.X[mask]/q.sw[mask,None],(w[mask]-shift[mask])/q.sw[mask],rcond=None)[0];out.loc[order[~mask],'prototype_point_pred_al']=q.X[~mask]@coef+shift[~mask]
                pp.append(dict(fold=int(k),prior_point_chi2=float(old['point_chi2']),**z));print('DEVELOPMENT FOLD',sid,k,old['point_chi2'],z['point_chi2'],flush=True)
            out['prototype_point_sq_pull']=((out.observed_al-out.prototype_point_pred_al)/out.sigma_al)**2
            gtab=out.groupby('visit')[['point_sq_pull','ellis_sq_pull','prototype_point_sq_pull']].mean();gap=gtab.prototype_point_sq_pull-gtab.ellis_sq_pull
            out.to_csv(OUT/f'{sid}_{trial}_prototype_predictions.csv');pd.DataFrame(pp).to_csv(OUT/f'{sid}_{trial}_prototype_parameters.csv',index=False)
            rows.append(dict(source_id=sid,trial=trial,development_only=True,point_gap=float(gap.sum()),point_delete_best_gap=float(gap.sum()-gap.max()),would_abstain=bool(gap.sum()<=0 or gap.sum()-gap.max()<=0),training_objective_improved_folds=sum(z['point_chi2']<z['prior_point_chi2']-1e-5 for z in pp),folds=len(pp)))
    (OUT/'prototype_diagnosis.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows,flush=True)
if __name__=='__main__':main()
