"""Exploratory scan-angle alternative on known synthetic scan survivors only.
Blind timing/width optimization, not an independent validation or new gate.
"""
import numpy as np,pandas as pd
from scipy.optimize import minimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import phase11_simulate as S
from phase11_report import read
ROOT=S.ROOT;V=S.V;O=ROOT/'04_results'
def fit(s,c,f,w,k):
    ap=S.P8.match(np.arctan2(s.s,s.c),s.a.transit_id,s.p.transit_id)
    ang=np.arctan2(c.sin.to_numpy(),c.cos.to_numpy());t=c.t.to_numpy();quality=np.where(c.agis,1,1.75)
    # Fixed CCD/transit weights, aggregated before AL regression.
    a=c.transit_id.map({v:i for i,v in enumerate(s.a.transit_id)}).to_numpy(dtype=int)
    wt=1/c.sigma.to_numpy()**2;den=np.bincount(a,weights=wt,minlength=len(s.ta))
    gc=np.cos(2*ap);gs=np.sin(2*ap);ac=np.cos(k*ang);as_=np.sin(k*ang)
    base=np.ones(len(f))/s.sf;fy=f/s.sf;wy=w/s.sw;pro=s.pro(wy)
    def solve(x,details=False):
        t0=x[0];width=np.exp(x[1]);gp=np.exp(-.5*((s.tp-t0)/width)**2);acp=np.exp(-.5*((t-t0)/width)**2)*quality
        G=np.column_stack([base,gp*gc/s.sf,gp*gs/s.sf]);b=np.linalg.lstsq(G,fy,rcond=None)[0];gpred=G@b;gchi=np.sum((fy-gpred)**2)
        al=np.column_stack([np.bincount(a,weights=wt*acp*ac,minlength=len(den))/den,np.bincount(a,weights=wt*acp*as_,minlength=len(den))/den]);M=al/s.sw[:,None];Q=M-s.U@(s.U.T@M);z=np.linalg.lstsq(Q,pro,rcond=None)[0];r=pro-Q@z;achi=r@r
        if not details:return gchi+achi
        shift=al@z;v=s.X@np.linalg.lstsq(s.Xw,(w-shift)/s.sw,rcond=None)[0]+shift
        return dict(chi2=gchi+achi,g_chi2=gchi,al_chi2=achi,t0=t0,width=width,phot_cos=b[1],phot_sin=b[2],al_cos=z[0],al_sin=z[1],pred_G=gpred*s.sf,pred_AL=v)
    lo,hi=s.tp.min(),s.tp.max();bounds=[(lo,hi),(np.log(15),np.log(400))]
    grid=[(solve([t,np.log(w)]),[t,np.log(w)]) for w in [30,60,120,240,400] for t in np.linspace(lo,hi,40)]
    grid.sort(key=lambda x:x[0]);best=grid[0]
    for _,x in grid[:6]:
        r=minimize(solve,x,method='Powell',bounds=bounds,options={'maxiter':100,'ftol':1e-8,'xtol':1e-7})
        if r.fun<best[0]:best=(r.fun,r.x)
    return solve(best[1],True)
def main():
    q=read(V/'non_ellis_conditional_flags.csv');q=q[(q.truth=='scan_correlated')&q.influence_screened.eq(True)];rows=[]
    for z in q.itertuples():
        sid=z.source_id;S.F.D=ROOT/z.data_dir;s=S.F.Search(sid,1.,1.);c=S.P8.ccd_data(s,S.F.D,sid)
        with np.load(ROOT/z.injection_path) as a:f=a['G_flux'];w=a['AL']
        models={k:fit(s,c,f,w,k) for k in [2,3]};null=s.X@np.linalg.lstsq(s.Xw,w/s.sw,rcond=None)[0];scale=np.median(f)
        fig,ax=plt.subplots(2,1,sharex=True,figsize=(10,6.3));ax[0].errorbar(s.tp,f/scale,s.sf/scale,fmt='.',c='#788b9d',alpha=.6,label='Injected-input G');ax[1].errorbar(s.ta,w-null,s.sw,fmt='.',c='#788b9d',alpha=.6,label='Injected-input AL minus null')
        for k,r in models.items():
            color={2:'#188575',3:'#c28d35'}[k];name=f'Scan harmonic {k} AL';ax[0].scatter(s.tp,r.pop('pred_G')/scale,c=color,s=16,label=name);ax[1].scatter(s.ta,r.pop('pred_AL')-null,c=color,s=16,label=name)
            rows.append(dict(source_id=sid,cohort=z.cohort,trial=z.trial,al_harmonic=k,wide_ellis_chi2=z.wide_ellis_chi2,scan_minus_ellis=r['chi2']-z.wide_ellis_chi2,**r))
        for a in ax:a.spines[['top','right']].set_visible(False);a.grid(alpha=.16);a.legend(frameon=False,ncol=2,fontsize=9)
        ax[0].set_ylabel('G flux / median');ax[1].set_ylabel('AL residual (mas)');ax[1].set_xlabel('Gaia epoch time (days)')
        fig.suptitle(f'{z.cohort.title()} scan-like false flag: exploratory competing fit',weight='bold');fig.text(.5,.02,f'Gaia cadence {sid} | Known synthetic perturbation, not a real candidate. Same G harmonic; 2nd and 3rd AL alternatives.',ha='center',fontsize=9);fig.tight_layout(rect=[0,.05,1,.95]);fig.savefig(O/f'Phase11_Scan_Diagnostic_{sid}.png',dpi=160,bbox_inches='tight');plt.close(fig)
    pd.DataFrame(rows,columns=list(rows[0]) if rows else ['source_id','cohort','trial','al_harmonic','scan_minus_ellis']).to_csv(V/'posthoc_scan_comparison.csv',index=False)
    print('SCAN_DIAGNOSTICS',[(r['source_id'],r['al_harmonic'],r['scan_minus_ellis']) for r in rows],flush=True)
if __name__=='__main__':main()
