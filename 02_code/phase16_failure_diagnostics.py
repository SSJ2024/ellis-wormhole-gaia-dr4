"""Post-lock witness analysis: oracle injection shift is diagnostic ONLY.
Never enters scoring, fit seeding, gate calibration, or an independent test.
"""
from pathlib import Path
import json,tempfile,numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import dev_fit as F
import phase8_detector as P8
import phase16_identifiability as C
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase16';D=V/'blind';OUT=V/'diagnostics'
def main():
 OUT.mkdir(exist_ok=True);rows=[]
 for r in pd.read_csv(V/'false_flags.csv',dtype={'source_id':str}).to_dict('records'):
  sid=r['source_id'];trial=r['trial'];dr=pd.read_csv(D/'draws.csv',dtype={'source_id':str});d=dr[dr.source_id.eq(sid)&dr.trial.eq(trial)].iloc[0]
  F.D=ROOT/d.data_dir;s=F.Search(sid,1.,1.);c=P8.ccd_data(s,F.D,sid);p,a=P8.quality_tables(s,c)
  ep=D/'evidence'/f'{sid}_{trial}';tab=pd.read_csv(ep/'p16_cv_predictions.csv',dtype={'transit_id':str});pars=pd.read_csv(ep/'p16_fold_parameters.csv')
  with tempfile.TemporaryDirectory() as tmp, np.load(ROOT/r['injection_path'],allow_pickle=False) as inj:
   q=P8.create_subset(tmp,'agis',sid,p,a,25);g=P8.visits(q.a);raw=q.sw.copy();q.sw=raw*C.visit_weights(g)
   order=q.a.transit_id;oracle=P8.convert_shift(c,inj['ccd_shift'],order,agis=True);w=q.wa+oracle
   t=tab.set_index('transit_id').loc[order].copy();t['t']=q.a.t.to_numpy();t['original_al']=q.wa;t['injected_al_shift']=oracle
   t['oracle_pred_al']=np.nan
   for k in sorted(t.fold.unique()):
    mask=g%5!=k
    beta=np.linalg.lstsq(q.X[mask]/q.sw[mask,None],(w[mask]-oracle[mask])/q.sw[mask],rcond=None)[0]
    t.loc[order[~mask],'oracle_pred_al']=q.X[~mask]@beta+oracle[~mask]
   t['oracle_sq_pull']=((t.observed_al-t.oracle_pred_al)/t.sigma_al)**2
   gtab=t.groupby('visit')[['point_sq_pull','ellis_sq_pull','tied_sq_pull','oracle_sq_pull']].mean()
   gtab['point_gap']=gtab.point_sq_pull-gtab.ellis_sq_pull;gtab['oracle_gap']=gtab.oracle_sq_pull-gtab.ellis_sq_pull
   t.to_csv(OUT/f'{sid}_{trial}_oracle_diagnostic.csv');gtab.to_csv(OUT/f'{sid}_{trial}_visit_diagnostic.csv')
   fbase=s.fbase;phot=pd.DataFrame(dict(t=s.p.t,baseline=s.ft/fbase,injected=inj['G_flux']/fbase))
   fig,ax=plt.subplots(2,2,figsize=(11,7.2),layout='constrained')
   a0=ax[0,0];a0.scatter(phot.t,phot.baseline,s=12,alpha=.7,label='Original variable background',color='#617589');a0.scatter(phot.t,phot.injected,s=14,alpha=.65,label='With point injection',color='#b35c38');a0.axvline(d.true_t0,ls=':',c='black',label='Injected centre');a0.legend(fontsize=7);a0.set(xlabel='Gaia time (days)',ylabel='Relative G flux',title='A. Original and injected photometry')
   a1=ax[0,1];a1.scatter(t.t,t.injected_al_shift,s=17,color='#b35c38');a1.axhline(0,ls=':',c='grey');a1.set(xlabel='Gaia time (days)',ylabel='Injected AL shift (mas)',title='B. Actual point-lens signal only')
   a2=ax[1,0];a2.bar(gtab.index-.17,gtab.point_gap,.34,color='#617589',label='Fitted point − Ellis');a2.bar(gtab.index+.17,gtab.oracle_gap,.34,color='#b35c38',label='Oracle point − Ellis');a2.axhline(0,c='black',lw=.6);a2.legend(fontsize=7);a2.set(xlabel='Held-out visit',ylabel='Mean squared-pull gap',title='C. Known-truth diagnosis (not detector)')
   a3=ax[1,1];a3.scatter(pars.fold,pars.point_tE,s=32,label='Fitted point',color='#617589');a3.scatter(pars.fold,pars.ellis_tE,s=32,label='Fitted Ellis',color='#17645b');a3.axhline(d.true_tE,c='#b35c38',ls=':',label='Injected point duration');a3.set_yscale('log');a3.set_xticks(pars.fold);a3.legend(fontsize=7);a3.set(xlabel='Fold',ylabel='Event timescale (days)',title='D. Fit instability across folds')
   fig.suptitle(f'Synthetic false flag {sid} / {trial} • post-lock analysis');fig.savefig(OUT/f'{sid}_{trial}_diagnostic.png',dpi=180);plt.close(fig)
  rows.append(dict(source_id=sid,trial=trial,truth=r['truth'],true_tE=float(d.true_tE),true_thetaE=float(d.true_thetaE),true_u0=float(d.true_u0),true_piE=float(d.true_piE),true_fraction=float(d.source_fraction),point_folds_at_bound=int(pars.point_at_bound.sum()),point_folds=len(pars),fitted_point_visit_gap=float(gtab.point_gap.sum()),oracle_point_visit_gap=float(gtab.oracle_gap.sum()),oracle_delete_best_gap=float(gtab.oracle_gap.sum()-gtab.oracle_gap.max()),oracle_better_than_fitted_point=bool(gtab.oracle_sq_pull.sum()<gtab.point_sq_pull.sum())))
 (OUT/'oracle_diagnosis.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
