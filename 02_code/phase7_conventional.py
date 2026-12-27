"""Exploratory flexible photometric variability alternatives for actual control flags.
Descriptive model checks only; never changes prospective classification or thresholds.
"""
import numpy as np,pandas as pd
from scipy.interpolate import BSpline
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import dev_fit as F
from phase7_catalogue import ROOT,V,D
O=ROOT/'04_results'
def run(sid):
 F.D=D;s=F.Search(sid,1.,1.);t=s.tp;f=s.ft;w=s.wa;g0,a0=s.null(f,w);N=len(t)+len(s.ta);xr=f/s.sf
 ev=pd.read_csv(V/'evidence'/f'{sid}_wide_evidence.csv')
 score=pd.read_csv(V/'scores.csv',dtype={'source_id':str});r=score[score.source_id==sid].iloc[0]
 rows=[];preds={}
 def record(name,chi_g,k,pred,period=np.nan):
  rows.append(dict(source_id=sid,model=name,n=N,chi2_g=chi_g,chi2_al=a0,chi2_joint=chi_g+a0,k=k,approx_bic=chi_g+a0+k*np.log(N),period_days=period));preds[name]=pred
 for name in ['point','ellis']:
  gg=float(ev['g_'+('p' if name=='point' else 'e')].sum());aa=float(ev['al_'+('p' if name=='point' else 'e')].sum());rows.append(dict(source_id=sid,model='wide_'+name,n=N,chi2_g=gg,chi2_al=aa,chi2_joint=gg+aa,k=13,approx_bic=gg+aa+13*np.log(N),period_days=np.nan))
 def fit(M):
  X=M/s.sf[:,None];co,_,rank,_=np.linalg.lstsq(X,xr,rcond=None);res=xr-X@co;return float(res@res),int(rank),M@co
 x=t-t.min();record('constant',g0,6,np.full(len(t),s.fbase))
 for spacing in [100,200,400]:
  knots=np.r_[[x.min()]*4,np.arange(spacing,x.max(),spacing),[x.max()]*4];M=BSpline.design_matrix(x,knots,3).toarray();v,rank,p=fit(M);record(f'nonperiodic_spline_{spacing}d',v,rank+5,p)
 freqs=np.linspace(1/2000,1/5,int(np.ceil((1/5-1/2000)*5*np.ptp(t)))+1)
 for harmonic in [1,2,3]:
  def evf(freq,details=False):
   M=np.column_stack([np.ones(len(t))]+[fun(2*np.pi*freq*j*x) for j in range(1,harmonic+1) for fun in [np.sin,np.cos]])
   res=fit(M);return res if details else res[0]
  chi=np.array([evf(y) for y in freqs]);i=int(chi.argmin());best=(float(chi[i]),float(freqs[i]))
  for j in np.argsort(chi)[:8]:
   v=minimize_scalar(evf,bounds=(freqs[max(0,j-1)],freqs[min(len(freqs)-1,j+1)]),method='bounded',options={'xatol':1e-10})
   if v.fun<best[0]:best=(float(v.fun),float(v.x))
  v,rank,p=evf(best[1],True);record(f'periodic_{harmonic}harmonic',v,rank+6,p,1/best[1])
 result=pd.DataFrame(rows);d=V/'vetting'/sid;d.mkdir(parents=True,exist_ok=True);result.to_csv(d/'conventional_models.csv',index=False)
 # Selection over frequency and knots is post hoc; BIC is descriptive, not search-calibrated significance.
 conv=result[~result.model.str.startswith('wide')].sort_values('approx_bic').iloc[0];ph=pd.read_csv(V/'evidence'/f'{sid}_phot.csv');ast=pd.read_csv(V/'evidence'/f'{sid}_ast.csv');scale=np.median(f)
 fig,ax=plt.subplots(2,1,figsize=(10.7,6.6),sharex=True)
 ax[0].errorbar(t,f/scale,s.sf/scale,fmt='.',label='Gaia G',color='#475569');ax[0].scatter(t,ph.wide_ellis_fit/scale,label='Expanded Ellis',color='#2563eb',marker='x',s=22);ax[0].scatter(t,preds[conv.model]/scale,label=conv.model.replace('_',' '),color='#0d9488',marker='+',s=28);ax[0].set_ylabel('G flux / median');ax[0].legend(frameon=False)
 ax[1].errorbar(ast.t,ast.w-ast.null_fit,ast.al_error_used,fmt='.',color='#475569',label='Gaia minus astrometric null');ax[1].scatter(ast.t,ast.wide_ellis_fit-ast.null_fit,color='#2563eb',marker='x',label='Expanded Ellis',s=22);ax[1].axhline(0,color='#0d9488',ls='--',label='Non-lensing variability + null AL');ax[1].set_ylabel('Along-scan residual (mas)');ax[1].set_xlabel('Gaia epoch time (days)');ax[1].legend(frameon=False)
 for a in ax:a.grid(alpha=.18);a.spines[['top','right']].set_visible(False)
 fig.suptitle(f'Conventional variability comparison | Gaia DR4 {sid}',fontweight='bold');fig.tight_layout();fig.savefig(O/f'Phase7_Conventional_{sid}.png',dpi=180,bbox_inches='tight');plt.close(fig)
 print(sid,result.sort_values('approx_bic').to_string(index=False),flush=True)
if __name__=='__main__':
 d=pd.read_csv(V/'scores.csv',dtype={'source_id':str});s=pd.read_csv(D/'sample.csv',dtype={'source_id':str});d=d.merge(s[['source_id','group']],on='source_id')
 for r in d[d.old_final_flag|d.wide_after_orbit].itertuples(index=False):run(r.source_id)
