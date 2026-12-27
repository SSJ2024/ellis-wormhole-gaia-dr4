"""Scientific tables, figures and Markdown for the locked Phase11 experiment."""
import json, math
import numpy as np,pandas as pd
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from phase11_simulate import ROOT,V,FAM
O=ROOT/'04_results';DAT=ROOT/'01_data/phase11'
GATES=['old_final_flag','wide_after_orbit','predictive_screened','conditional_predictive','influence_screened']
LABELS=['Original','Expanded + orbit','P8 predictive','P9 conditional','P10 influence']
COLORS=['#768699','#9bb9c8','#426998','#d18b39','#178078']
ORDER=['ellis','point']+FAM
NAMES=dict(zip(ORDER,['Ellis lens','Point lens','Single-visit artefact','Aperiodic blend','Multi-visit confound','Double-visit artefact','Eclipsing blend','Scan-correlated residual','Eccentric binary','Variable blended point']))
def read(p):return pd.read_csv(p,dtype={'source_id':str,'trial':str,'old_drop_transit':str,'wide_drop_transit':str},low_memory=False)
def flag(d,g):return d.get(g,pd.Series(False,index=d.index)).eq(True)
def fmt(x):
    if pd.isna(x):return '—'
    if isinstance(x,(float,np.floating)):return f'{x:.4g}'
    return str(x)
def md(d):
    if d.empty:return '_No rows._'
    line=lambda row:'| '+' | '.join(str(x).replace('|','/').replace('\n',' ') for x in row)+' |'
    return '\n'.join([line(d.columns),line(['---']*len(d.columns))]+[line([fmt(x) for x in r]) for r in d.itertuples(index=False,name=None)])
def cp(k,n):
    if n==0:return (np.nan,np.nan,np.nan)
    return (0 if k==0 else beta.ppf(.025,k,n-k+1),1 if k==n else beta.ppf(.975,k+1,n-k),1 if k==n else beta.ppf(.95,k+1,n-k))
def upper(n):return -math.expm1(math.log(.05)/n)
def minimum(p):return math.ceil(math.log(.05)/math.log1p(-p))
def stats(d,planned,cohort):
    truth_rows=[];rate_rows=[];diffs=[];rng=np.random.default_rng(1127122026)
    for origin in ['all']+sorted(planned.origin.unique().tolist()):
        z=d if origin=='all' else d[d.origin.eq(origin)]
        p=planned if origin=='all' else planned[planned.origin.eq(origin)]
        for truth in ORDER:
            x=z[z.truth.eq(truth)];target=int(p.truth.eq(truth).sum())
            if not target:continue
            row=dict(cohort=cohort,origin=origin,truth=truth,planned=target,N=len(x),source_clusters=x.source_id.nunique())
            row.update({g:int(flag(x,g).sum()) for g in GATES})
            row['P10_given_P9']=row['influence_screened']/row['conditional_predictive'] if row['conditional_predictive'] else np.nan;truth_rows.append(row)
        for truth in ['Ellis','Non-Ellis']:
            q=z[z.truth.eq('ellis') if truth=='Ellis' else z.truth.ne('ellis')].copy()
            plan=p[p.truth.eq('ellis') if truth=='Ellis' else p.truth.ne('ellis')]
            n=len(q);pc=plan.groupby('source_id').size();qc=q.groupby('source_id').size()
            complete=pc.index[pc.eq(qc.reindex(pc.index,fill_value=0))];sc=q[q.source_id.isin(complete)]
            for g in GATES[2:]:
                k=int(flag(q,g).sum());l,h,u=cp(k,n)
                anyflag=flag(sc,g).groupby(sc.source_id).any();ns=len(complete);ks=int(anyflag.sum());sl,sh,su=cp(ks,ns)
                rate_rows.append(dict(cohort=cohort,origin=origin,truth=truth,gate=g,planned=len(plan),n=n,flags=k,rate=k/n if n else np.nan,event_lo=l,event_hi=h,event_upper_95=u,complete_clusters=ns,flagged_clusters=ks,cluster_any_rate=ks/ns if ns else np.nan,cluster_lo=sl,cluster_hi=sh,cluster_any_upper_95=su))
            if n:
                for g1,g0 in [('influence_screened','conditional_predictive'),('conditional_predictive','predictive_screened')]:
                    q['delta']=flag(q,g1).astype(int)-flag(q,g0).astype(int);gr=q.groupby('source_id').delta.agg(['sum','count']);ns=len(gr);inds=rng.integers(0,ns,size=(10000,ns));sample=gr['sum'].to_numpy()[inds].sum(axis=1)/gr['count'].to_numpy()[inds].sum(axis=1)
                    diffs.append(dict(cohort=cohort,origin=origin,truth=truth,contrast=f'{g1} - {g0}',N=n,source_clusters=ns,rate_difference=q.delta.mean(),lo=np.quantile(sample,.025),hi=np.quantile(sample,.975)))
    return truth_rows,rate_rows,diffs
def savefig(fig,name):
    fig.savefig(O/f'Phase11_{name}.png',dpi=170,bbox_inches='tight',facecolor='white');plt.close(fig)
def theme(ax):
    ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.17);ax.set_axisbelow(True)
def figs(td,rd,rr,full,summary):
    for cohort in ['calibration','transfer']:
        t=td[(td.cohort==cohort)&(td.origin=='all')].copy()
        if t.empty:continue
        t['truth']=pd.Categorical(t.truth,ORDER,ordered=True);t=t.sort_values('truth'); y=np.arange(len(t));n=t.N.to_numpy()
        fig,ax=plt.subplots(figsize=(11,6.3));w=.24
        for j,(k,l,c) in enumerate(zip(GATES[2:],LABELS[2:],COLORS[2:])):
            values=np.divide(t[k].to_numpy()*100,n,out=np.zeros(len(n),float),where=n>0)
            ax.barh(y+(j-1)*w,values,height=w*.9,label=l,color=c)
            for x,yy,kk,nn in zip(values,y+(j-1)*w,t[k],n):
                if nn:ax.text(x+.22,yy,f'{kk}/{nn}',va='center',fontsize=8,color='#263747')
        ax.set_yticks(y,labels=[NAMES[str(v)] for v in t.truth]);ax.invert_yaxis();ax.set_xlabel('Flag rate (%)');ax.set_xlim(0,max(8,1.36*ax.get_xlim()[1]));ax.legend(loc='lower right',frameon=False);ax.spines[['top','right']].set_visible(False);ax.grid(axis='x',alpha=.16);ax.set_axisbelow(True)
        fig.suptitle(f'Phase 11 | {cohort.title()} recovery by added signal',weight='bold');fig.text(.5,.015,'Denominators show scored cases only; repeated events share baseline cadences.',ha='center',fontsize=9);fig.tight_layout(rect=[0,.04,1,.95]);savefig(fig,f'{cohort.title()}_Recovery')
    x=rd[(rd.cohort=='calibration')&(rd.origin=='all')&(rd.truth=='Non-Ellis')].copy()
    if len(x):
        fig,ax=plt.subplots(figsize=(9.8,5.4));pos=np.arange(len(x));w=.34
        ax.bar(pos-w/2,100*x.rate,width=w,color='#178078',label='Per scored non-Ellis event')
        ax.bar(pos+w/2,100*x.cluster_any_rate,width=w,color='#556e9a',label='Any flag per complete source')
        for p,k,n,u in zip(pos-w/2,x['flags'],x.n,x.event_upper_95):
            if n:ax.plot([p,p],[100*k/n,100*u],color='#263747',lw=1.5);ax.scatter([p],[100*u],marker='_',s=90,color='#263747');ax.text(p,100*u+.22,f'{k}/{n}',ha='center',fontsize=9)
        for p,k,n,u in zip(pos+w/2,x.flagged_clusters,x.complete_clusters,x.cluster_any_upper_95):
            if n:ax.plot([p,p],[100*k/n,100*u],color='#263747',lw=1.5);ax.scatter([p],[100*u],marker='_',s=90,color='#263747');ax.text(p,100*u+.22,f'{k}/{n}',ha='center',fontsize=9)
        ax.set_xticks(pos,LABELS[2:]);ax.set_ylabel('Observed rate / one-sided 95% upper bound (%)');ax.set_ylim(0,max(1,100*max(x.event_upper_95.max(),x.cluster_any_upper_95.max())*1.27));ax.legend(frameon=False);theme(ax);fig.suptitle('Non-Ellis flags: event vs independent-source precision',weight='bold');fig.tight_layout();savefig(fig,'False_Alarm_Precision')
    ff=full[flag(full,'conditional_predictive')].copy()
    if len(ff) and 'influence_gain_without_top' in ff:
        fig,ax=plt.subplots(1,2,figsize=(11,4.7))
        for truth,g in ff.groupby('truth'):
            is_e=truth=='ellis';cc='#178078' if is_e else '#c35545'
            ax[0].scatter(g.conditional_null_gap,g.influence_gain_without_top,c=cc,label='Ellis' if is_e else NAMES.get(truth,truth),s=25,alpha=.7,marker='o' if is_e else 'x')
            ax[1].scatter(g.influence_refit_delta,g.influence_refit_improvement,c=cc,s=25,alpha=.7,marker='o' if is_e else 'x')
        ax[0].axhline(9,color='#34495e',ls='--');ax[0].set(xlabel='Conditional null - Ellis chi²',ylabel='Gain after deleting top visit',xscale='symlog',yscale='symlog');ax[0].legend(frameon=False,fontsize=8)
        ax[1].axvline(15,color='#34495e',ls='--');ax[1].axhline(25,color='#34495e',ls='--');ax[1].set(xlabel='Refit point - Ellis chi²',ylabel='Refit null - Ellis chi²',xscale='symlog',yscale='symlog')
        for a in ax:theme(a)
        fig.suptitle('Phase 11 | Conditional flags under locked visit-influence screen',weight='bold');fig.tight_layout();savefig(fig,'Influence_Prediction')
    if len(rr):
        agg=rr.groupby('group',sort=False)[['requested','selected','both','ingested','scored']].sum().reset_index();pos=np.arange(len(agg));fig,ax=plt.subplots(1,2,figsize=(11,4.7),gridspec_kw={'width_ratios':[1.5,1]})
        for j,k in enumerate(['requested','selected','both','ingested','scored']):ax[0].bar(pos+(j-2)*.15,agg[k],width=.14,color=COLORS[j],label=k.title())
        ax[0].set_xticks(pos,agg.group);ax[0].set_ylabel('Sources');ax[0].legend(frameon=False,fontsize=8,ncol=2);theme(ax[0])
        tiers=[summary.get('tiers',{}).get(str(i),0) for i in range(5)]
        ax[1].bar(range(5),tiers,color=['#8292a3','#d18b39','#9b7769','#426998','#178078']);ax[1].set_xticks(range(5),['No flag','Original','Expanded','P9','P10'],rotation=30,ha='right');ax[1].set_ylabel('Scored sources')
        for i,k in enumerate(tiers):ax[1].text(i,k+.15,str(k),ha='center',fontsize=9)
        theme(ax[1]);fig.suptitle('Phase 11 | Prospective Gaia acquisition and fixed ranking',weight='bold');fig.tight_layout();savefig(fig,'Prospective_Search')
    n=np.geomspace(5,1_000_000,500);u=100*(-np.expm1(np.log(.05)/n));fig,ax=plt.subplots(figsize=(9.6,4.9));ax.loglog(n,u,color='#178078',lw=2)
    for x,label in [(64,'64 cadence clusters'),(1792,'1,792 planned non-Ellis events')]:
        y=100*upper(x);ax.scatter(x,y,color='#d18b39');ax.annotate(f'{label}\n{y:.3g}%',(x,y),xytext=(8,8),textcoords='offset points',fontsize=9)
    for p in [.1,.01,.001]:
        ax.axhline(p,color='#718496',ls=':',lw=1);ax.text(6,p*1.08,f'{p:g}% target',fontsize=8)
    ax.set(xlabel='Independent trials with zero flags',ylabel='One-sided 95% upper probability (%)');ax.grid(True,which='both',alpha=.14);ax.spines[['top','right']].set_visible(False);fig.suptitle('How much evidence is needed to bound rare false alarms?',weight='bold');fig.text(.5,.01,'Binomial thought experiment only; repeated injections do not meet independence.',ha='center',fontsize=9);fig.tight_layout(rect=[0,.05,1,.96]);savefig(fig,'Zero_Flag_Requirements')
def main():
    tt=[];rrates=[];bb=[];data=[];status={}
    for cohort in ['calibration','transfer']:
        path=V/cohort
        if not (path/'draws.csv').exists():status[cohort]=dict(planned=None,scored=0,source_clusters=0,status='not_run');continue
        p=read(path/'draws.csv');d=read(path/'injection_scores.csv')
        status[cohort]=dict(planned=len(p),scored=len(d),source_clusters=d.source_id.nunique(),status='no_eligible_cadences' if len(p)==0 else 'complete' if len(d)==len(p) else 'incomplete')
        if len(p):
            a,b,c=stats(d,p,cohort);tt+=a;rrates+=b;bb+=c
        if len(d):data.append(d)
    td=pd.DataFrame(tt);rd=pd.DataFrame(rrates);br=pd.DataFrame(bb);full=pd.concat(data,ignore_index=True)
    td.to_csv(V/'truth_recovery.csv',index=False);rd.to_csv(V/'rates_intervals.csv',index=False);br.to_csv(V/'paired_cluster_bootstrap.csv',index=False)
    n=full[flag(full,'conditional_predictive')];n.to_csv(V/'conditional_flags.csv',index=False)
    f=n[n.truth.ne('ellis')];f.to_csv(V/'non_ellis_conditional_flags.csv',index=False)
    rows=[];a=read(V/'real/audit.csv') if (V/'real/audit.csv').exists() else pd.DataFrame()
    ranked=read(V/'real/candidate_ranking.csv') if (V/'real/candidate_ranking.csv').exists() else pd.DataFrame()
    for field in ['F9','F10','F11','F12']:
        for group,target in [('stable',16),('unclassified',24),('classified',9)]:
            z=a[a.field.eq(field)&a.group.eq(group)] if len(a) else pd.DataFrame()
            r=ranked[ranked.field.eq(field)&ranked.group.eq(group)] if len(ranked) else pd.DataFrame()
            row=dict(field=field,group=group,requested=target,selected=len(z),both=int((flag(z,'has_phot')&flag(z,'has_ast')).sum()),ingested=int(flag(z,'ingested').sum()),scored=len(r))
            for g in GATES:row[g]=int(flag(r,g).sum())
            rows.append(row)
    real=pd.DataFrame(rows);real.to_csv(V/'real_summary.csv',index=False)
    tiers={str(k):int(v) for k,v in ranked.tier.value_counts().to_dict().items()} if len(ranked) else {}
    summary=dict(cohorts=status,real={k:int(real[k].sum()) for k in ['requested','selected','both','ingested','scored']+GATES},tiers=tiers)
    (V/'summary.json').write_text(json.dumps(summary,indent=2))
    figs(td,rd,real,full,summary)
    z=pd.DataFrame([dict(probability_target=p,percent=100*p,minimum_independent_zero_flag_trials=minimum(p)) for p in [.001,.0001,.00001]])
    z.to_csv(V/'zero_flag_requirements.csv',index=False)
    totals=summary['real'];ver=json.loads((V/'verification.json').read_text()) if (V/'verification.json').exists() else {'status':'not_yet_verified'}
    out=['# Phase 11 | Large-scale nuisance calibration and prospective candidate ranking','27 December 2026 (Melbourne). Unreviewed working supplement to the Phases 1–9 manuscript and Phase 10 supplement. **No claim of a wormhole discovery, population false-alarm probability, or exclusion.**','## 1. Design and provenance','The protocol was hashed before new catalogue queries or injection scoring. The existing Phase 8, 9 and 10 detectors and threshold gates were unchanged. Calibration used new draws on 64 previously tested cadence clusters; fresh transfer used only newly acquired stable-labelled cadence clusters selected independently of scores. All observations retain measured baseline G flux, along-scan position, scan geometry, uncertainties and CCD flags. The parameters are not a survey population prior.']
    for co,p in status.items():out.append(f"- **{co.title()}:** {p['scored']}/{p['planned']} planned events, {p['source_clusters']} source clusters, status {p['status']}.")
    if any(p['status']!='complete' for p in status.values()):
        out.append('**Compute-limited checkpoint:** simulation estimates are provisional. Scored rows follow source and trial processing order, not a randomized stopping sample. Unscored planned events are not negatives. Retain the frozen draw manifests and resume missing trials without re-selecting cases or thresholds.')
    out.append(f"- **Prospective Gaia:** {totals['selected']}/{totals['requested']} selected, {totals['both']} complete epoch pairs, {totals['ingested']} ingested, {totals['scored']} scored.")
    out+=['The eccentric orbit and photocentre use a flux- and mass-weighted two-component position. Scan residuals and combined finite point-lens + companion variability are deliberately idealized challenge signals, not a full Gaia-specific response simulation or full binary-lens caustic model. The DR4 documentation describes a third harmonic for astrometric scan-angle checks and a second harmonic for G-flux; our prescribed second-harmonic AL perturbation is a toy stress test, not an implementation of the DPAC calibration model.','## 2. Synthetic recovery (all scored events, counts by family)']
    for co in status:
        t=td[(td.cohort==co)&(td.origin=='all')]
        if t.empty:continue
        out += [f'### {co.title()}',md(t[['truth','planned','N','source_clusters']+GATES]),f'![Recovery](Phase11_{co.title()}_Recovery.png)']
    out+=['## 3. False flags: event-level and source-level precision','Clopper–Pearson intervals use an independent Bernoulli model. Repeated draws within a cadence are dependent through shared baseline and observing geometry: event intervals are descriptive, not population-valid. Source-level any-flag is defined only on complete clusters. These selected sources are also not a representative random Galactic sample. The 64-cluster calibration reused prior cadences, so independent parameter draws are not independent sky observations.',md(rd[(rd.origin=='all')][['cohort','truth','gate','n','flags','rate','event_upper_95','complete_clusters','flagged_clusters','cluster_any_upper_95']]),'![False alarms](Phase11_False_Alarm_Precision.png)','A one-sided 95% exact upper limit after zero independent flags is 1−0.05^(1/N). For perspective:',md(z),'![Zero flag requirements](Phase11_Zero_Flag_Requirements.png)','Paired source-cluster bootstrap, 10,000 predeclared resamples. Zero-width estimates in all-zero strata are not proof of no risk.',md(br[br.origin.eq('all')][['cohort','truth','contrast','rate_difference','lo','hi','source_clusters']]),'## 4. Conditional flags and failure modes']
    for co,g in n.groupby('cohort'):
        all_e=int(g.truth.eq('ellis').sum());ec=int((g.truth.eq('ellis')&flag(g,'influence_screened')).sum());all_n=len(g)-all_e;nc=int((g.truth.ne('ellis')&flag(g,'influence_screened')).sum())
        out.append(f"- **{co}:** P10 retains {ec}/{all_e} P9 Ellis flags; {nc}/{all_n} P9 non-Ellis flags survive.")
    if len(f):out += ['Known non-Ellis conditional flags (including surviving false flags):',md(f.reindex(columns=['cohort','source_id','trial','truth','conditional_null_gap','influence_gain_without_top','influence_refit_delta','influence_refit_improvement','influence_screened']))]
    else:out+=['No added non-Ellis signal passed the P9 conditional gate in completed cases.']
    if (O/'Phase11_Influence_Prediction.png').exists():out.append('![Influence diagnostics](Phase11_Influence_Prediction.png)')
    out+=['## 5. Prospective Gaia screening','The ordinal ranking is a detection-workflow priority, not a significance or wormhole probability.',md(real[['field','group','requested','selected','both','ingested','scored','old_final_flag','wide_after_orbit','conditional_predictive','influence_screened']]),'![Prospective search](Phase11_Prospective_Search.png)',f"Of {totals['scored']} scored stars: {totals['old_final_flag']} original, {totals['wide_after_orbit']} expanded + orbit, {totals['conditional_predictive']} P9 and {totals['influence_screened']} P10 flags. Tiers: {tiers}. Missing observations and failed fits are not negative classifications."]
    if len(ranked):
        v=ranked[ranked.tier.ge(1)]
        if len(v):
            out+=['Flagged sources, sorted by locked tier and margins:',md(v.reindex(columns=['rank','tier','source_id','field','group','wide_delta','conditional_null_gap','influence_gain_without_top','wide_ellis_at_bound','orbit_chi2']))]
            scores=read(V/'real/scores.csv');detail=scores[scores.source_id.isin(v.source_id)]
            out+=['Wide deletion-refit audit (the frozen broad comparison requires a point-minus-Ellis chi² advantage of at least 15 and null-minus-Ellis gain of at least 25 after deleting the most influential transit):',md(detail.reindex(columns=['source_id','wide_delta','wide_refit_delta','wide_refit_improvement','wide_robust_flag','wide_final_flag','wide_after_orbit']))]
        else:out+=['No source reached a nonzero ranking tier.']
    if (V/'real/posthoc_comparison.csv').exists():
        v=read(V/'real/posthoc_comparison.csv')
        if len(v):out+=['Exploratory conventional competitor replay (not a change to ranking):',md(v.reindex(columns=['source_id','tier','wide_delta','wide_ellis_chi2','orbit_chi2','wide_ellis_at_bound','orbit_minus_wide_ellis']))]
    if (V/'real/external_manifest.json').exists():
        e=json.loads((V/'real/external_manifest.json').read_text())
        if e:out+=['External catalogue queries (successful zero matches are distinct from failed requests; no counterpart confirmation from positional proximity alone):',md(pd.DataFrame(e).reindex(columns=['source_id','label','status','n','error']))]
    out+=['## 6. Scientific decision','The search cannot establish that a flag is a wormhole. Preserve P9 and P10 alongside all ranking tiers. Surviving non-Ellis injections are critical failure examples; robust reduction in such false flags would require fresh held-out calibration after specifying a separate Phase 12 competitor. For surviving real flags, follow independent conventional source vetting, multi-band photometry and external astrometric or spectroscopic measurements. With sparse sampling, poor signal recovery and dependent samples, no population abundance or survey false-discovery inference follows.','## 7. Reproducibility',f"Audit status: **{ver.get('status')}**. Completed synthetic arrays reconstructed: {ver.get('simulation_events_verified','not yet checked')}; conditional saved prediction evidence checked: {ver.get('conditional_sim_evidence','not yet checked')}; prior files verified: {ver.get('inherited_files_verified','not yet checked')}; frozen code modules: {ver.get('frozen_modules_verified','not yet checked')}. The audit does not independently re-optimize every numerical fit.",'All source IDs, draws, scores, raw and derived products, masks, compressed injection arrays and evidence are included in the checkpoint. The published previous manuscript is unchanged.','## References','Abe, F. (2010), Gravitational microlensing by the Ellis wormhole, ApJ 725, 787. https://doi.org/10.1088/0004-637X/725/1/787','Toki, Y., Kitamura, T., Asada, H., & Abe, F. (2011), Astrometric image centroid displacements due to gravitational microlensing by the Ellis wormhole, ApJ 740, 121. https://doi.org/10.1088/0004-637X/740/2/121','Holl et al. (2023), Gaia DR3: Gaia scan-angle-dependent signals and spurious periods, A&A 674, A25. https://arxiv.org/abs/2212.11971','ESA/Gaia/DPAC (2026), Gaia DR4 documentation, epoch astrometry, astrometric binary models, and microlensing. https://gea.esac.esa.int/archive/documentation/GDR4/index.html']
    (O/'Week11_Large_Scale_Calibration_Report.md').write_text('\n\n'.join(out)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
