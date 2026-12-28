"""Audit locked cohort against stored NPZ, reconstruct arrays, and report coverage/gate."""
from pathlib import Path
import json,argparse
import numpy as np,pandas as pd
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import phase15_blind_cohort_b as B
import phase15_competitor as C
import dev_fit as F
import phase8_detector as P8
ROOT=B.ROOT;V=B.V;D=B.D
def flag(d,key):
    return d.get(key,pd.Series(False,index=d.index)).astype(str).str.lower().eq('true')
def upper(k,n):
    return float(beta.ppf(.95,k+1,n-k)) if n and k<n else (1. if n else None)
def summarize(s,draws,group,name):
    d=s[group(s)];p=draws[group(draws)];n=len(d);k=int(flag(d,'p15r_screened').sum());before=int(flag(d,'p13b_screened').sum())
    ids=d.source_id.nunique();cluster=int(d.loc[flag(d,'p15r_screened'),'source_id'].nunique())
    bad=d.p15r_status.isin(['error','unevaluable']).sum()
    return dict(subset=name,planned=len(p),scored=n,missing=len(p)-n,n_sources=ids,p13b_flags=before,p15r_flags=k,p15r_strict=int(flag(d,'p15r_strict_screened').sum()),lost=int((flag(d,'p13b_screened')&~flag(d,'p15r_screened')).sum()),error_or_unevaluable=int(bad),rate=k/n if n else None,upper95_iid=upper(k,n),flagged_sources=cluster,cluster_upper95=upper(cluster,ids))
def load():
    for line in (V/'LOCK.sha256').read_text().splitlines():
        h,p=line.split(maxsplit=1);assert B.sha(ROOT/p)==h,p
    draws=pd.read_csv(V/'draws.csv',dtype={'source_id':str,'trial':str,'secondary_truth':str},low_memory=False)
    files=sorted((V/'shards').glob('*.csv'))
    d=pd.concat([pd.read_csv(p,dtype={'source_id':str,'trial':str,'secondary_truth':str},low_memory=False) for p in files],ignore_index=True)
    keys=['source_id','trial'];assert not d.duplicated(keys).any()
    chk=d[keys+['truth','suite']].merge(draws[keys+['truth','suite']],on=keys,how='left',suffixes=('','_lock'),validate='one_to_one')
    assert chk.truth.eq(chk.truth_lock).all() and chk.suite.eq(chk.suite_lock).all()
    assert not (flag(d,'p15r_screened')&~flag(d,'p13b_screened')).any()
    return d,draws
def verify(d,draws,reconstruct=True):
    keys=['source_id','trial'];index=draws.set_index(keys);checks=dict(array_files=0,arrays_reconstructed=0,cv_tables=0,competitors=0,missing_arrays=0);F.D=D
    for sid,g in d.groupby('source_id'):
        s=F.Search(sid,1.,1.) if reconstruct or flag(g,'p13b_screened').any() else None
        c=P8.ccd_data(s,D,sid) if s is not None else None
        for r in g.to_dict('records'):
            path=r.get('injection_path')
            if not isinstance(path,str):
                checks['missing_arrays']+=1;assert r['p15r_status']=='error';continue
            p=ROOT/path;assert p.is_file() and B.sha(p)==r['injection_sha256'];checks['array_files']+=1
            if reconstruct:
                meta=index.loc[(sid,r['trial'])].to_dict();a=B.arrays(s,c,meta)
                with np.load(p,allow_pickle=False) as z:
                    for k,v in a.items():np.testing.assert_allclose(z[k],v,rtol=1e-8,atol=1e-8)
                checks['arrays_reconstructed']+=1
            ep=V/'evidence'/f"{sid}_{r['trial']}";cv=ep/'p13b_cv_predictions.csv'
            if cv.is_file():
                t=pd.read_csv(cv);assert len(t)>0
                sums={}
                for model in ['null','point','ellis']:
                    v=((t.observed_al-t[model+'_pred_al'])/t.sigma_al)**2
                    np.testing.assert_allclose(v,t[model+'_sq_pull'],rtol=1e-7,atol=1e-7);sums[model]=v.sum()
                for model in ['null','point']:
                    np.testing.assert_allclose(sums[model]-sums['ellis'],r['p13b_cv_'+model+'_gap'],rtol=1e-7,atol=1e-7)
                checks['cv_tables']+=1
            if str(r.get('p15r_joint_evaluated')).lower()=='true':
                n=len(s.p)+len(s.a);gaps=[]
                for label,k in [('joint2',C.K_JOINT),('joint3',C.K_JOINT),('smooth_asym',C.K_SMOOTH)]:
                    x=pd.read_csv(ep/(label+'_G.csv'));y=pd.read_csv(ep/(label+'_AL.csv'))
                    chi=np.sum(((x.G_observed-x.G_pred)/s.sf)**2)+np.sum(((y.AL_observed-y.AL_pred)/s.sw)**2)
                    np.testing.assert_allclose(chi,r[f'p15r_{label}_chi2'],rtol=1e-6,atol=1e-6)
                    gap=chi-r['p13b_uw_ellis_chi2']+(k-C.K_ELLIS)*np.log(n)
                    np.testing.assert_allclose(gap,r[f'p15r_{label}_bic_minus_ellis'],rtol=1e-6,atol=1e-6);gaps.append(gap)
                    checks['competitors']+=1
                assert bool(min(gaps)>0)==(str(r['p15r_screened']).lower()=='true')
    return checks
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--skip-reconstruction',action='store_true');args=ap.parse_args()
    d,draws=load();checks=verify(d,draws,not args.skip_reconstruction)
    B.atomic_csv(d,V/'scores.csv')
    groups=[('all',lambda z:pd.Series(True,index=z.index)),('Ellis',lambda z:z.truth.eq('ellis')),('non-Ellis',lambda z:z.truth.ne('ellis'))]
    groups.extend((f'suite: {k}',lambda z,k=k:z.suite.eq(k)) for k in sorted(draws.suite.unique()))
    groups.extend((f'negative: {k}',lambda z,k=k:z.truth.eq(k)&z.suite.ne('signal')) for k in sorted(draws.truth.unique()) if k!='ellis')
    groups.extend((f'Ellis decade {k}',lambda z,k=k:z.truth.eq('ellis')&z.log10_radius_lower.eq(k)) for k in [4,5,6])
    groups.extend((f'negative trial: {k}',lambda z,k=k:z.trial.eq(k)) for k in sorted(draws.loc[draws.truth.ne('ellis'),'trial'].unique()))
    rows=[summarize(d,draws,fn,name) for name,fn in groups];tab=pd.DataFrame(rows);B.atomic_csv(tab,V/'summary.csv');all_,ell,neg=rows[:3]
    es=d[d.truth.eq('ellis')].copy();es['difference']=flag(es,'p15r_screened').astype(int)-flag(es,'p13b_screened').astype(int)
    # Bootstrap whole sources, not events; restrict to complete three-Ellis clusters.
    cl=es.groupby('source_id').difference.agg(['size','mean']);cl=cl.loc[cl['size'].eq(3),'mean'].to_numpy()
    ctr=np.random.default_rng(20261228).choice(cl,size=(10000,len(cl)),replace=True).mean(axis=1) if len(cl) else np.array([np.nan])
    ci=np.percentile(ctr,[2.5,97.5]).tolist()
    gates=dict(complete=all_['missing']==0,zero_errors_unevaluable=all_['error_or_unevaluable']==0 and checks['missing_arrays']==0,zero_synthetic_flags=neg['p15r_flags']==0,no_ellis_losses=ell['lost']==0,fresh_independent_stable_validation=False,survey_rate_bound_established=False,original_A_resolved=False)
    result=dict(version='Phase 15R independent replacement',gate='GO' if all(gates.values()) else 'NO-GO',gates=gates,audit=checks,all=all_,ellis=ell,negative=neg,complete_ellis_clusters=len(cl),paired_cluster_bootstrap_delta_ci=ci)
    (V/'RESULTS.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    replay=V/'retrospective_ellis.csv'
    if replay.exists():
        rr=pd.read_csv(replay,dtype={'source_id':str});result['retrospective_ellis']={'p13b_flags':len(rr),'p15r_flags':int(flag(rr,'p15r_screened').sum()),'lost':int((~flag(rr,'p15r_screened')).sum())};(V/'RESULTS.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    flags=d[flag(d,'p15r_screened')|flag(d,'p13b_screened')|d.p15r_status.isin(['error','unevaluable'])]
    B.atomic_csv(flags,V/'flags_and_errors.csv')
    cols=['source_id','field','group','trial','truth','suite','secondary_truth','p13b_screened','p13b_strict_screened','p15r_screened','p15r_strict_screened','p15r_status','p13b_uw_ellis_chi2','p13b_smooth_bic_minus_ellis','p15r_best_competitor','p15r_bic_gap','p15r_joint2_bic_minus_ellis','p15r_joint3_bic_minus_ellis','p15r_smooth_asym_bic_minus_ellis','injection_path','injection_sha256']
    cols=[c for c in cols if c in d.columns]
    false_flags=d[d.truth.ne('ellis')&flag(d,'p15r_screened')][cols]
    lost_ellis=d[d.truth.eq('ellis')&flag(d,'p13b_screened')&~flag(d,'p15r_screened')][cols]
    B.atomic_csv(false_flags,V/'false_flags.csv');B.atomic_csv(lost_ellis,V/'lost_ellis.csv')
    B.atomic_csv(d[d.truth.ne('ellis')&flag(d,'p13b_screened')&~flag(d,'p15r_screened')][cols],V/'vetoed_non_ellis.csv')
    def fmt(x):return f'{100*x:.2f}%' if x is not None else 'NA'
    lines=['# Phase 15R — independently reconstructed composite-veto replication','',f"**Decision: {result['gate']} for the 10,000-source hunt.**",'',f"Coverage: {all_['scored']}/{all_['planned']} locked events; {all_['missing']} missing; {all_['error_or_unevaluable']} error/unevaluable.",'','| Outcome | P13b | P15R | Scored / planned |','|---|---:|---:|---:|',f"| Ellis recovery | {ell['p13b_flags']} | {ell['p15r_flags']} | {ell['scored']}/{ell['planned']} |",f"| Synthetic non-Ellis flags | {neg['p13b_flags']} | {neg['p15r_flags']} | {neg['scored']}/{neg['planned']} |",f"| Ellis recoveries lost | — | {ell['lost']} | — |",'',f"Ellis sensitivity among completed trials: {fmt(ell['rate'])}; one-sided 95% descriptive IID non-Ellis upper limit: {fmt(neg['upper95_iid'])}; any-flag source-level upper limit: {fmt(neg['cluster_upper95'])}. These are conditional stress-replication summaries, not sky population rates.",f"Within-source paired delta 95% percentile bootstrap (complete 3-Ellis clusters, n={len(cl)}): {100*ci[0]:.2f} to {100*ci[1]:.2f} percentage points.",'','## Locked gate','']
    lines += [f"- {'PASS' if v else 'FAIL'}: {k.replace('_',' ')}" for k,v in gates.items()]
    if replay.exists():lines += ['', '## Retrospective carryover (not blind)', '', f"{result['retrospective_ellis']['p15r_flags']}/{result['retrospective_ellis']['p13b_flags']} prior Phase 14 Ellis flags retained. {result['retrospective_ellis']['lost']} vetoed. No thresholds changed."]
    lines += ['', '## Conventional survivors (synthetic, not real candidates)', '', '| Source ID | Trial | Best conventional model | BIC margin |','|---|---|---|---:|']
    for x in false_flags.to_dict('records'):
        lines.append(f"| {x['source_id']} | {x['trial']} | {x.get('p15r_best_competitor','NA')} | {x.get('p15r_bic_gap',float('nan')):.3f} |")
    if len(false_flags)==0:lines.append('| None | - | - | - |')
    lines += ['','## Audit', '', *[f'- {k}: {v}' for k,v in checks.items()], '', '## Caveats and next step','', 'The original Antigravity A and B remain inaccessible; user-reported A: 57/180 P15 Ellis, 59/180 P13b, 42/180 P12b; 1/840 false flag (multivisit_confound source 4700349128558770560 F41), no flags in other 780 controls. B: 1936/3120 partial with zero reported false flags/errors. No statistics were combined with this run. The original A multivisit witness remains unverified. Fresh Gaia catalogue access failed (archived logs). Replication uses archival, prior-injection-disjoint variable backgrounds, not fresh independent sky. P15R full-data BIC vetoes are not external validation; P13b AL CV remains independently fit. No discovery claim. Before a new independent hunt, recover the original A false event and B shards, characterize any remaining conventional failures and Ellis losses on development data only, then lock a fresh source-disjoint stable/variable calibration with credible source-level false-flag bounds. Do not tune on replacement B results.','', '## Data rights and provenance','', 'Gaia epoch inputs are selected from the previously archived Phase 13 hunt (ESA Gaia archive; Gaia DPAC). Raw/derived selected cadence files, exact draw manifest, injection arrays, scores and prediction evidence are preserved with per-file and per-ZIP hashes. Synthetic injections are not real observed events.']
    (V/'REPORT.md').write_text('\n'.join(lines)+'\n')
    fig,ax=plt.subplots(1,2,figsize=(9,4),layout='constrained')
    for a,r,title,c in zip(ax,[ell,neg],['Ellis recovery among scored','Synthetic non-Ellis flags'],['#2663a5','#b34f45']):
        vals=[r['p13b_flags'],r['p15r_flags']];bars=a.bar(['P13b','P15R'],vals,color=['#9fa9b2',c]);a.bar_label(bars,labels=[f'{v}/{r["scored"]}' for v in vals]);a.set_ylim(0,max(1,max(vals)*1.35));a.set_title(title);a.set_ylabel('Number flagged');a.yaxis.set_major_locator(MaxNLocator(integer=True))
    fig.suptitle(f"Phase 15R: {all_['scored']}/{all_['planned']} trials • {result['gate']}")
    fig.savefig(V/'detector_comparison.png',dpi=180);plt.close(fig)
    dec=tab.loc[tab.subset.str.startswith('Ellis decade')];fig,ax=plt.subplots(figsize=(7,4),layout='constrained')
    x=np.arange(len(dec));n=dec.scored.replace(0,np.nan);ax.bar(x-.18,100*dec.p13b_flags/n,.36,label='P13b',color='#9fa9b2');ax.bar(x+.18,100*dec.p15r_flags/n,.36,label='P15R',color='#2663a5');ax.set_xticks(x,['10⁴–10⁵','10⁵–10⁶','10⁶–10⁷']);ax.set_xlabel('Throat radius (km)');ax.set_ylabel('Recovery among scored (%)');ax.set_ylim(0,100);ax.legend();ax.set_title('Recovery by simulated radius decade');fig.savefig(V/'radius_recovery.png',dpi=180);plt.close(fig)
    # Family-level counts and the BIC margins for evaluated baseline flags.
    fam=tab.loc[tab.subset.str.startswith('negative trial: ')].copy();fam['label']=fam.subset.str.replace('negative trial: ','',regex=False)
    fig,ax=plt.subplots(figsize=(8,8),layout='constrained');y=np.arange(len(fam));ax.barh(y-.18,fam.p13b_flags,.36,label='P13b',color='#9fa9b2');ax.barh(y+.18,fam.p15r_flags,.36,label='P15R',color='#b34f45')
    ax.set_yticks(y,[f"{label} (n={n})" for label,n in zip(fam.label,fam.scored)],fontsize=8);ax.invert_yaxis();ax.set_xlabel('False flags among scored events');ax.xaxis.set_major_locator(MaxNLocator(integer=True));ax.set_xlim(0,max(1.25,1.2*max(fam.p13b_flags.max(),fam.p15r_flags.max())));ax.legend(loc='lower right');ax.set_title('Negative control families');fig.savefig(V/'negative_family_flags.png',dpi=180);plt.close(fig)
    q=d.loc[flag(d,'p13b_screened')&d.get('p15r_bic_gap',pd.Series(np.nan,index=d.index)).notna()].copy()
    if len(q):
        fig,ax=plt.subplots(figsize=(7,4),layout='constrained')
        for i,(name,g,c) in enumerate([('Ellis',q[q.truth.eq('ellis')],'#2663a5'),('non-Ellis',q[q.truth.ne('ellis')],'#b34f45')]):
            y=np.random.default_rng(99+i).uniform(i-.15,i+.15,len(g));ax.scatter(g.p15r_bic_gap,y,alpha=.75,s=27,color=c,label=name)
        ax.axvline(0,color='#252525',linestyle='--',label='Locked veto boundary');ax.set_yticks([0,1],['Ellis','Non-Ellis']);ax.set_xlabel('Best conventional BIC minus Ellis BIC');ax.set_title('Additional veto margins (baseline flags only)');ax.legend(fontsize=8);fig.savefig(V/'bic_margins.png',dpi=180);plt.close(fig)
    print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':main()
