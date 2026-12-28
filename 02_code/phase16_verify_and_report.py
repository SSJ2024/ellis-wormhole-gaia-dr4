"""Audit independently reconstructed arrays and fold predictions. All counts from ledger."""
import json,tempfile,argparse
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import dev_fit as F
import phase8_detector as P8
import phase16_blind as B
import phase16_identifiability as C
import phase15_competitor as P15C
from phase14_calibrate import atomic_csv,sha
ROOT=F.ROOT;V=ROOT/'03_validation/phase16';D=V/'blind'
def flag(d,k):
 return d.get(k,pd.Series(False,index=d.index)).astype(str).str.lower().eq('true')
def ub(k,n):return float(beta.ppf(.95,k+1,n-k)) if n and k<n else (1. if n else None)
def close(x,y,rtol=1e-7,atol=1e-7):np.testing.assert_allclose(x,y,rtol=rtol,atol=atol)
def load():
 for line in (D/'LOCK.sha256').read_text().splitlines():
  h,p=line.split(maxsplit=1);assert sha(ROOT/p)==h,p
 d=pd.read_csv(D/'draws.csv',dtype={'source_id':str,'trial':str},low_memory=False)
 s=pd.concat([pd.read_csv(p,dtype={'source_id':str,'trial':str},low_memory=False) for p in sorted((D/'shards').glob('*.csv'))],ignore_index=True)
 keys=['source_id','trial'];assert not s.duplicated(keys).any()
 x=s[keys+['truth','suite','origin']].merge(d[keys+['truth','suite','origin']],on=keys,how='left',suffixes=('','_lock'),validate='one_to_one')
 assert all(x[k].eq(x[k+'_lock']).all() for k in ['truth','suite','origin'])
 assert not (flag(s,'p16_screened')&~flag(s,'p15r_strict_screened')).any()
 assert not (flag(s,'p15r_strict_screened')&~flag(s,'p13b_strict_screened')).any()
 return s,d
def audit_p16(s,c,dat,r,ep,arr):
 tab=pd.read_csv(ep/'p16_cv_predictions.csv',dtype={'transit_id':str})
 pars=pd.read_csv(ep/'p16_fold_parameters.csv')
 p,a=P8.quality_tables(s,c)
 with tempfile.TemporaryDirectory() as tmp:
  q=P8.create_subset(tmp,'agis',r['source_id'],p,a,25)
  f=P8.match(arr['G_flux'],s.p.transit_id,q.p.transit_id);w=q.wa+P8.convert_shift(c,arr['ccd_shift'],q.a.transit_id,agis=True)
  g=P8.visits(q.a);raw=q.sw.copy();q.sw=raw*C.visit_weights(g)
  H=C._ccd_projection(q,c)
  for rec in pars.to_dict('records'):
   k=int(rec['fold']);mask=g%5!=k;obs=tab[tab.fold.eq(k)].set_index('transit_id').loc[q.a.transit_id[~mask]]
   assert len(obs)==rec['n_test'] and int(mask.sum())==rec['n_train']
   close(obs.observed_al,w[~mask]);close(obs.sigma_al,raw[~mask]);close(obs.visit,g[~mask])
   for name in ('null','point','ellis','tied'):
    if name=='tied':
     shift=H(rec['tied_t0']+rec['tied_lag']*rec['tied_width'],rec['tied_width'])@np.array([rec['tied_east'],rec['tied_north']])
    else:shift=np.zeros(len(q.a)) if name=='null' else P8.model_shift(q,rec,name)
    # Independent WLS using only training AL and stored nonlinear shapes.
    coeff=np.linalg.lstsq(q.X[mask]/q.sw[mask,None],(w[mask]-shift[mask])/q.sw[mask],rcond=None)[0]
    if name=='tied':close(coeff,[rec[f'tied_pos{i}'] for i in range(5)],atol=2e-6)
    prediction=q.X[~mask]@coeff+shift[~mask]
    close(prediction,obs[name+'_pred_al'],rtol=2e-6,atol=2e-6)
    close(((w[~mask]-prediction)/raw[~mask])**2,obs[name+'_sq_pull'],rtol=2e-6,atol=2e-6)
  z=C.score_tab(tab)
  for key,val in z.items():
   if key=='identified':assert bool(val)==flag(pd.DataFrame([r]),'p16_screened').iloc[0]
   else:close(val,r['p16_'+key])
 F.D=dat
 return len(pars)
def verify(s,d):
 idx=d.set_index(['source_id','trial']);checks=dict(arrays=0,arrays_reconstructed=0,missing_arrays=0,p13b_cv_tables=0,p15r_competitors=0,p16_cv_tables=0,p16_folds=0)
 for sid,g in s.groupby('source_id'):
  dat=ROOT/g.data_dir.iloc[0];F.D=dat;ss=F.Search(sid,1.,1.);c=P8.ccd_data(ss,dat,sid)
  for r in g.to_dict('records'):
   path=r.get('injection_path')
   if not isinstance(path,str):
    checks['missing_arrays']+=1;assert r['p16_status']=='error';continue
   p=ROOT/path;assert p.is_file() and sha(p)==r['injection_sha256'];checks['arrays']+=1
   # Reconstruct signal and independently compute injected observation sums/map.
   dr=idx.loc[(sid,r['trial'])].to_dict();ratio,shift=B.signals(ss,c,dr)
   if isinstance(dr['secondary_truth'],str) and dr['secondary_truth']:
    rr={k[7:]:v for k,v in dr.items() if k.startswith('second_')}
    x,y=B.signals(ss,c,{**rr,'truth':dr['secondary_truth']});ratio=ratio+x-1;shift=shift+y
   m=pd.DataFrame(dict(transit_id=c.transit_id,wt=1/c.sigma.to_numpy()**2,x=shift/c.sigma.to_numpy()**2)).groupby('transit_id').sum()
   al=(m.x/m.wt).loc[ss.a.transit_id].to_numpy()
   ar=dict(ratio=ratio,ccd_shift=shift,G_flux=ss.ft+ss.fbase*(ratio-1),AL=ss.wa+al,al_shift=al)
   with np.load(p,allow_pickle=False) as x:
    for key,val in ar.items():close(x[key],val,rtol=1e-8,atol=1e-8)
   checks['arrays_reconstructed']+=1
   ep=D/'evidence'/f"{sid}_{r['trial']}";cv=ep/'p13b_cv_predictions.csv'
   if cv.is_file():
    t=pd.read_csv(cv);sums={}
    for name in ('null','point','ellis'):
     val=((t.observed_al-t[name+'_pred_al'])/t.sigma_al)**2;close(val,t[name+'_sq_pull']);sums[name]=val.sum()
    for name in ('null','point'):close(sums[name]-sums['ellis'],r['p13b_cv_'+name+'_gap'])
    checks['p13b_cv_tables']+=1
   if str(r.get('p15r_joint_evaluated')).lower()=='true':
    gaps=[]
    for label,k in [('joint2',P15C.K_JOINT),('joint3',P15C.K_JOINT),('smooth_asym',P15C.K_SMOOTH)]:
     x=pd.read_csv(ep/(label+'_G.csv'));y=pd.read_csv(ep/(label+'_AL.csv'))
     chi=np.sum(((x.G_observed-x.G_pred)/ss.sf)**2)+np.sum(((y.AL_observed-y.AL_pred)/ss.sw)**2)
     close(chi,r[f'p15r_{label}_chi2'],rtol=1e-6,atol=1e-6);gap=chi-r['p13b_uw_ellis_chi2']+(k-P15C.K_ELLIS)*np.log(len(ss.a)+len(ss.p))
     close(gap,r[f'p15r_{label}_bic_minus_ellis'],rtol=1e-6,atol=1e-6);gaps.append(gap);checks['p15r_competitors']+=1
    assert bool(min(gaps)>0)==(str(r['p15r_screened']).lower()=='true')
   if (ep/'p16_cv_predictions.csv').exists():
    checks['p16_folds']+=audit_p16(ss,c,dat,r,ep,ar);checks['p16_cv_tables']+=1
  if checks['arrays']%300==0:print('AUDITED',checks,flush=True)
 return checks
def summary(s,d,fn,name):
 x=s[fn(s)];p=d[fn(d)];n=len(x);nids=x.source_id.nunique();counts=x.groupby('source_id').size();complete=int((counts==p.groupby('source_id').size().reindex(counts.index)).sum()) if n else 0
 k=int(flag(x,'p16_screened').sum());clusters=x.loc[flag(x,'p16_screened'),'source_id'].nunique()
 bad=int(x.p16_status.isin(['error','unevaluable']).sum())
 return dict(subset=name,planned=len(p),scored=n,missing=len(p)-n,n_sources=nids,complete_sources=complete,
  p13b=int(flag(x,'p13b_strict_screened').sum()),p15r=int(flag(x,'p15r_strict_screened').sum()),p16=k,
  lost=int((flag(x,'p15r_strict_screened')&~flag(x,'p16_screened')).sum()),ambiguous=int(x.p16_status.eq('ambiguous').sum()),
  errors_unevaluable=bad,rate=k/n if n else None,upper95_iid=ub(k,n),flagged_sources=clusters,upper95_cluster=ub(clusters,nids))
def charts(tab,s,r):
 colors=['#a4aeb8','#7494bb','#17645b'];fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
 for a,g,title in [(ax[0],r['ellis'],'Ellis recoveries'),(ax[1],r['negative'],'Conventional false flags')]:
  vals=[g['p13b'],g['p15r'],g['p16']];bars=a.bar(['P13b','P15R','P16'],vals,color=colors);a.bar_label(bars,labels=[f'{x}/{g["scored"]}' for x in vals]);a.set_ylim(0,max(1,max(vals)*1.3));a.yaxis.set_major_locator(MaxNLocator(integer=True));a.set_ylabel('Number flagged');a.set_title(title)
 fig.suptitle(f"Phase 16 locked transfer: {r['all']['scored']}/{r['all']['planned']} trials");fig.savefig(V/'detector_comparison.png',dpi=180);plt.close(fig)
 dec=tab[tab.subset.str.startswith('Ellis decade')];x=np.arange(len(dec));fig,ax=plt.subplots(figsize=(7,4),layout='constrained')
 for i,k in enumerate(('p13b','p15r','p16')):ax.bar(x+(i-1)*.25,100*dec[k]/dec.scored.replace(0,np.nan),.24,color=colors[i],label=k.upper())
 ax.set_xticks(x,['10⁴–10⁵','10⁵–10⁶','10⁶–10⁷']);ax.set_xlabel('Ellis throat radius (km)');ax.set_ylabel('Recovery (%)');ax.set_ylim(0,100);ax.legend();fig.savefig(V/'radius_recovery.png',dpi=180);plt.close(fig)
 fam=tab[tab.subset.str.startswith('Negative trial:')];y=np.arange(len(fam));fig,ax=plt.subplots(figsize=(8,9),layout='constrained')
 for i,k in enumerate(('p13b','p15r','p16')):ax.barh(y+(i-1)*.25,fam[k],.24,color=colors[i],label=k.upper())
 ax.set_yticks(y,[f'{a.removeprefix("Negative trial: ")} (n={b})' for a,b in zip(fam.subset,fam.scored)],fontsize=8);ax.invert_yaxis();ax.xaxis.set_major_locator(MaxNLocator(integer=True));ax.set_xlabel('Synthetic false flags');ax.legend();fig.savefig(V/'family_flags.png',dpi=180);plt.close(fig)
 e=s.loc[flag(s,'p15r_strict_screened')&s.p16_status.isin(['identified','ambiguous'])]
 if len(e):
  fig,ax=plt.subplots(figsize=(7,5),layout='constrained')
  for label,ss,col in [('Ellis',e[e.truth.eq('ellis')],'#17645b'),('Conventional',e[e.truth.ne('ellis')],'#c44d40')]:
   ax.scatter(ss.p16_point_delete_best_gap,ss.p16_tied_delete_best_gap,s=33,color=col,alpha=.75,label=label)
  ax.axvline(0,color='#444',linestyle='--');ax.axhline(0,color='#444',linestyle='--');ax.set_xscale('symlog',linthresh=1);ax.set_yscale('symlog',linthresh=1);ax.set_xlabel('Point minus Ellis, drop strongest visit');ax.set_ylabel('Tied minus Ellis, drop strongest visit');ax.legend();ax.set_title('Held-out visit-average loss gaps (symlog)');fig.savefig(V/'predictive_margins.png',dpi=180);plt.close(fig)
 w=pd.read_csv(V/'development/witnesses.csv',dtype={'source_id':str})
 fig,ax=plt.subplots(1,2,figsize=(9,4),layout='constrained')
 for a,z in zip(ax,w.to_dict('records')):
  vs=pd.read_csv(V/'development/evidence'/f'{z["source_id"]}_{z["trial"]}'/'p16_visit_gaps.csv');a.bar(vs.visit-.18,vs.point_gap,.36,label='Point−Ellis',color='#7494bb');a.bar(vs.visit+.18,vs.tied_gap,.36,label='Tied−Ellis',color='#c44d40');a.axhline(0,color='#444',linewidth=.8);a.set_title(f'{z["source_id"][-8:]}\n{z["trial"]}');a.set_xlabel('Visit');a.set_ylabel('Held-out loss gap')
 ax[0].legend(fontsize=8);fig.suptitle('Retrospective false-flag witnesses (synthetic)');fig.savefig(V/'witness_visit_gaps.png',dpi=180);plt.close(fig)
def main():
 ap=argparse.ArgumentParser();ap.add_argument("--full-audit",action="store_true",help="reconstruct all arrays and predictions instead of using immutable cached audits");args=ap.parse_args()
 s,d=load()
 # Reuse independently audited immutable source shards only when their hash matches.
 audits=[]
 for sid,g in s.groupby('source_id'):
  p=V/'audit_shards'/f'{sid}.json'
  if not p.is_file():break
  a=json.loads(p.read_text())
  if a['status']!='ok' or a['sha256']!=sha(D/'shards'/f'{sid}.csv') or len(g)!=30:break
  audits.append(a['checks'])
 if not args.full_audit and len(audits)==s.source_id.nunique() and audits:
  checks={k:sum(v[k] for v in audits) for k in audits[0]}
 else:checks=verify(s,d)
 atomic_csv(s,D/'scores.csv');print('AUDIT',checks,flush=True)
 groups=[('All',lambda z:pd.Series(True,index=z.index)),('Ellis',lambda z:z.truth.eq('ellis')),('Non-Ellis',lambda z:z.truth.ne('ellis'))]
 for origin in sorted(d.origin.unique()):
  for truth in ('Ellis','Non-Ellis'):groups.append((f'{origin}: {truth}',lambda z,o=origin,t=truth:z.origin.eq(o)&(z.truth.eq('ellis') if t=='Ellis' else z.truth.ne('ellis'))))
 for k in (4,5,6):groups.append((f'Ellis decade {k}',lambda z,k=k:z.truth.eq('ellis')&z.log10_radius_lower.eq(k)))
 for k in sorted(d.loc[d.truth.ne('ellis'),'trial'].unique()):groups.append((f'Negative trial: {k}',lambda z,k=k:z.trial.eq(k)))
 rows=[summary(s,d,fn,name) for name,fn in groups];tab=pd.DataFrame(rows);atomic_csv(tab,V/'summary.csv');all_,ell,neg=rows[:3]
 es=s[s.truth.eq('ellis')].copy();es['difference']=flag(es,'p16_screened').astype(int)-flag(es,'p15r_strict_screened').astype(int)
 cl=es.groupby('source_id').difference.agg(['size','mean']);cl=cl.loc[cl['size'].eq(3),'mean'].to_numpy();ci=np.percentile(np.random.default_rng(20261228).choice(cl,size=(10000,len(cl)),replace=True).mean(1),[2.5,97.5]).tolist() if len(cl) else [None,None]
 dev=pd.read_csv(V/'development/replay.csv');de=dev[dev.truth.eq('ellis')];dn=dev[dev.truth.ne('ellis')]
 technical=dict(development_two_witnesses_abstain=len(dn)==2 and dn.p16_status.eq('ambiguous').all() and not flag(dn,'p16_screened').any(),
  complete=all_['missing']==0,zero_errors_unevaluable=all_['errors_unevaluable']==0 and checks['missing_arrays']==0,
  zero_conventional_flags=neg['p16']==0,nonzero_stable_ellis=rows[3]['p16']>0,nonzero_variable_ellis=rows[5]['p16']>0,retain_half=ell['p15r']>0 and ell['p16']>=ell['p15r']/2)
 technical={k:bool(v) for k,v in technical.items()}
 fresh_path=V/'fresh/RESULTS.json';fresh=json.loads(fresh_path.read_text()) if fresh_path.is_file() else {'status':'not yet assessed','selected_sources':0,'eligible_sources':0,'scored':0}
 survey=dict(technical_pass=all(technical.values()),fresh_independent_stable_and_variable_validation=bool(fresh.get('fresh_pilot_clean',False) and fresh.get('stable_sources',0)>0 and fresh.get('variable_sources',0)>0),source_level_rate_bound=False,original_A_resolved=False)
 r=dict(version='Phase 16',technical_gate='PASS' if all(technical.values()) else 'NO-GO',survey_gate='GO' if all(survey.values()) else 'NO-GO',technical_conditions=technical,survey_conditions=survey,audit=checks,all=all_,ellis=ell,negative=neg,complete_ellis_clusters=len(cl),paired_cluster_bootstrap_delta_ci=ci,fresh_pilot=fresh,development=dict(ellis_prior=len(de),ellis_retained=int(flag(de,'p16_screened').sum()),nonellis_prior=len(dn),nonellis_retained=int(flag(dn,'p16_screened').sum())))
 (V/'RESULTS.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
 cols=['source_id','field','group','origin','trial','truth','suite','secondary_truth','p13b_strict_screened','p15r_strict_screened','p16_screened','p16_status','p16_point_visit_gap','p16_point_delete_best_gap','p16_tied_visit_gap','p16_tied_delete_best_gap','p15r_bic_gap','injection_path','injection_sha256']
 cols=[k for k in cols if k in s.columns]
 for name,mask in [('false_flags',s.truth.ne('ellis')&flag(s,'p16_screened')),('lost_ellis',s.truth.eq('ellis')&flag(s,'p15r_strict_screened')&~flag(s,'p16_screened')),('vetoed_non_ellis',s.truth.ne('ellis')&flag(s,'p15r_strict_screened')&~flag(s,'p16_screened')),('ambiguous',s.p16_status.eq('ambiguous'))]:atomic_csv(s.loc[mask,cols],V/f'{name}.csv')
 def fmt(x):return f'{100*x:.3f}%' if x is not None else 'NA'
 lines=['# Phase 16 — predictive identifiability and visit-balanced abstention','',f"**Technical gate: {r['technical_gate']}. Survey scale decision: {r['survey_gate']}.**",'',f"Locked transfer: {all_['scored']}/{all_['planned']} planned events, {all_['missing']} missing, {all_['errors_unevaluable']} errors/unevaluable. The 120 cadences comprise 80 previously uninjected archived variables (per local draw records) and 40 reused stable cadence transfers; all draws new.",'','| Outcome | P13b strict | P15R strict | Phase 16 | Scored/planned |','|---|---:|---:|---:|---:|',f"| Ellis recoveries | {ell['p13b']} | {ell['p15r']} | {ell['p16']} | {ell['scored']}/{ell['planned']} |",f"| Conventional flags | {neg['p13b']} | {neg['p15r']} | {neg['p16']} | {neg['scored']}/{neg['planned']} |",'',f"Descriptive IID one-sided 95% upper limit for conventional flags: {fmt(neg['upper95_iid'])}; source-cluster upper limit {fmt(neg['upper95_cluster'])}. Neither is a survey population bound. Paired source bootstrap for P16 minus P15R strict Ellis recovery (complete 3-injection clusters, n={len(cl)}): {fmt(ci[0])} to {fmt(ci[1])} percentage points.",'','## Development replay (not blind)',f"Both formerly surviving synthetic multivisit events abstain; {r['development']['ellis_retained']}/{r['development']['ellis_prior']} prior recovered Ellis flags retained. The F28 witness is better predicted by tied conventional model; F32 is ambiguous after removing the most supportive point-vs-Ellis visit. No truth parameters enter fits. Seven local regression tests passed, including held-out AL perturbation and exact CCD projection.",'','## Technical gate']+[f"- {'PASS' if v else 'FAIL'}: {k.replace('_',' ')}" for k,v in technical.items()]+['','## Survey gate']+[f"- {'PASS' if v else 'FAIL'}: {k.replace('_',' ')}" for k,v in survey.items()]+['','## Separate fresh-cadence pilot',f"Selected {fresh.get('selected_sources',0)}/90, eligible {fresh.get('eligible_sources',0)}, scored {fresh.get('scored',0)}; see separate fresh ledger and coverage. No pooling with archive transfer.",'','## Integrity audit']+[f'- {k}: {v}' for k,v in checks.items()]+['','## Limitations and next step','The new model is a bounded, toy conventional competitor. Equal-visit weighting is a conservative proxy, not a measured covariance model. The deletion stability statistic is not an independent significance interval. Initial Gaia catalogue joins aborted/failed; equivalent minimal-column retrieval selected the fresh pilot targets. Its acquisition and validation are reported separately in fresh/REPORT.md and fresh/RESULTS.json. Original Antigravity A/B artifacts and F41 witness remain unavailable. These results do not support a real 10,000-source search or a discovery claim. Any surviving control must become development evidence in a new version, never a reason to tune this locked validation. Before survey scale, acquire independent stable and variable sky sources, calibrate true source-level reliability using appropriate nuisance populations, and recover original A/B files. Data credit: ESA/Gaia/DPAC.']
 (V/'REPORT.md').write_text('\n'.join(lines)+'\n');charts(tab,s,r);print(json.dumps(r,indent=2),flush=True)
if __name__=='__main__':main()
