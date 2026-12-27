"""Exploratory posthoc smooth conventional fit; never changes Phase11 ranking.
Common Gaussian central G bump, symmetric side dips, delayed Gaussian sky photocentre.
Linear weighted least-squares coefficients; bounded timing refinement. Not a calibrated test.
"""
import numpy as np,pandas as pd
from scipy.optimize import minimize
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import phase11_simulate as S
from phase11_report import read
ROOT=S.ROOT;V=S.V;O=ROOT/'04_results'
def fit(s,f,w):
    phot_t=s.tp;ast_t=s.ta;xf=f/s.sf;yw=w/s.sw;ya=s.pro(yw);base=np.ones(len(phot_t))/s.sf
    t_min,t_max=phot_t.min(),phot_t.max()
    def solve(x,detail=False):
        t0,logwidth,relative_delay=x;width=np.exp(logwidth);delay=relative_delay*width
        k=lambda t,c:np.exp(-.5*((t-c)/width)**2)
        a=k(phot_t,t0)/s.sf;b=-(k(phot_t,t0-2*width)+k(phot_t,t0+2*width))/s.sf
        gbest=None
        # constrained positive central bump and nonnegative (negative-signed) side dip
        for include in [(True,True),(True,False),(False,True),(False,False)]:
            mat=np.column_stack([base]+([a] if include[0] else [])+([b] if include[1] else []))
            c=np.linalg.lstsq(mat,xf,rcond=None)[0]
            if c[0]<=0 or np.any(c[1:]<0):continue
            resid=xf-mat@c;chi=float(resid@resid)
            if gbest is None or chi<gbest[0]:gbest=(chi,mat@c*s.sf,c,include)
        if gbest is None:return np.inf if not detail else None
        kk=k(ast_t,t0+delay);M=np.column_stack([kk*s.s,kk*s.c]);Mw=M/s.sw[:,None];Q=Mw-s.U@(s.U.T@Mw)
        coef=np.linalg.lstsq(Q,ya,rcond=None)[0];res=ya-Q@coef;ach=float(res@res)
        if not detail:return gbest[0]+ach
        shift=M@coef;pos=np.linalg.lstsq(s.Xw,(w-shift)/s.sw,rcond=None)[0];pred=s.X@pos+shift
        return dict(chi2=gbest[0]+ach,g_chi2=gbest[0],al_chi2=ach,t0=t0,width=width,delay=delay,g_base=gbest[2][0],g_bump=gbest[2][1] if gbest[3][0] else 0.,g_dip=gbest[2][-1] if gbest[3][1] else 0.,al_E=coef[0],al_N=coef[1],pred_G=gbest[1],pred_AL=pred)
    bounds=[(t_min,t_max),(np.log(10),np.log(250)),(-1.5,1.5)]
    # broad blind timing grid, all alternatives use identical code.
    grid=[(solve([t,np.log(width),delay]),np.array([t,np.log(width),delay])) for width in [15,35,75,150,250] for t in np.linspace(t_min,t_max,max(8,int(np.ceil((t_max-t_min)/max(15,width/2))))) for delay in [-1.,0.,1.]]
    grid.sort(key=lambda z:z[0]);best=grid[0]
    for _,x in grid[:5]:
        r=minimize(solve,x,method='Powell',bounds=bounds,options={'maxiter':100,'ftol':1e-7,'xtol':1e-6})
        if r.fun<best[0]:best=(r.fun,r.x.copy())
    result=solve(best[1],True);assert result is not None and np.isfinite(result['chi2'])
    return result
def run_case(sid,tag,cohort,trial,dat,f,w,s,wide_ellis):
    out=fit(s,f,w);fig,ax=plt.subplots(2,1,figsize=(10.4,6.0),sharex=True);base=np.median(f);null=s.X@np.linalg.lstsq(s.Xw,w/s.sw,rcond=None)[0]
    ax[0].errorbar(s.tp,f/base,s.sf/base,fmt='.',ms=4,color='#67788f',alpha=.7,label='Input G flux');ax[0].scatter(s.tp,out['pred_G']/base,c='#178078',s=14,label='Smooth competitor')
    ax[1].errorbar(s.ta,w-null,s.sw,fmt='.',ms=4,color='#67788f',alpha=.7,label='Input AL minus null');ax[1].scatter(s.ta,out['pred_AL']-null,c='#178078',s=14,label='Smooth competitor')
    ax[0].set_ylabel('G flux / median');ax[1].set_ylabel('AL residual (mas)');ax[1].set_xlabel('Gaia epoch time (days)')
    for a in ax:a.spines[['top','right']].set_visible(False);a.grid(alpha=.18);a.legend(frameon=False)
    fig.suptitle(f'Phase 11 | Posthoc smooth competitor: {tag}',weight='bold')
    fig.text(.5,.016,f"Smooth chi² {out['chi2']:.2f}; expanded Ellis chi² {wide_ellis:.2f}; difference {out['chi2']-wide_ellis:+.2f}. Descriptive fit, not a new classification.",ha='center',fontsize=9)
    fig.tight_layout(rect=[0,.05,1,.95]);name=f'Phase11_Smooth_{tag.replace(" ","_")}.png';fig.savefig(O/name,dpi=155,bbox_inches='tight');plt.close(fig)
    data=V/'posthoc_smooth';data.mkdir(exist_ok=True)
    pd.DataFrame(dict(transit_id=s.p.transit_id,t=s.tp,observed=f,sigma=s.sf,pred=out.pop('pred_G'))).to_csv(data/f'{tag}_G.csv',index=False)
    pd.DataFrame(dict(transit_id=s.a.transit_id,t=s.ta,observed=w,sigma=s.sw,pred=out.pop('pred_AL'))).to_csv(data/f'{tag}_AL.csv',index=False)
    return dict(tag=tag,source_id=sid,cohort=cohort,trial=trial,wide_ellis_chi2=wide_ellis,smooth_minus_ellis=out['chi2']-wide_ellis,**out)
def main():
    rows=[];d=read(V/'non_ellis_conditional_flags.csv');d=d[d.influence_screened.eq(True)].sort_values(['influence_gain_without_top','source_id','trial'],ascending=[False,True,True]).head(3)
    for i,r in enumerate(d.itertuples(),1):
        sid=r.source_id;dat=ROOT/r.data_dir;S.F.D=dat;s=S.F.Search(sid,1.,1.)
        with np.load(ROOT/r.injection_path) as a:f=a['G_flux'];w=a['AL']
        rows.append(run_case(sid,f'injected_case_{i}',r.cohort,r.trial,dat,f,w,s,r.wide_ellis_chi2))
    if (V/'real/flagged_candidates.csv').exists():
        for r in read(V/'real/flagged_candidates.csv').itertuples():
            if r.tier<3:continue
            sid=r.source_id;dat=ROOT/'01_data/phase11';S.F.D=dat;s=S.F.Search(sid,1.,1.)
            rows.append(run_case(sid,f'real_{sid}','real',str(r.tier),dat,s.ft,s.wa,s,r.wide_ellis_chi2))
    pd.DataFrame(rows,columns=list(rows[0]) if rows else ['source_id','cohort','trial','smooth_minus_ellis']).to_csv(V/'posthoc_smooth_comparison.csv',index=False)
    print('SMOOTH',[(r['tag'],r['smooth_minus_ellis']) for r in rows],flush=True)
if __name__=='__main__':main()
