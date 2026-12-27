"""Produce Phase10 tables, uncertainty intervals and figures from final score archives."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase10';O=ROOT/'04_results'
GATES=['old_final_flag','wide_after_orbit','quality_screened','predictive_screened','joint_supported','conditional_predictive','influence_screened']
SHORT=['Original','Reference','P8 quality','P8 predictive','P9 joint','P9 predictive','P10 influence']
COHORT=['archive_transfer','fresh']; LABEL={'archive_transfer':'Archival transfer','fresh':'Fresh independent stars'}
TRUTHS=['ellis','point','visit_artifact','aperiodic_blend','multivisit_confound','double_visit_artifact','eclipse_blend']
TN=dict(zip(TRUTHS,['Ellis lens','Point lens','Single-visit artefact','Aperiodic blend','Multi-visit confound','Double-visit artefact','Eclipsing blend']))
COLORS=['#7d8ca2','#8794ad','#9aa7c2','#327ba8','#9b77ab','#e0a14a','#18856e']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.grid':False,'savefig.dpi':180})
def read(p):return pd.read_csv(p,dtype={'source_id':str,'trial':str})
def md(df):
    cols=list(df.columns);s=['| '+' | '.join(map(str,cols))+' |','| '+' | '.join(['---']*len(cols))+' |']
    for row in df.itertuples(index=False,name=None):s.append('| '+' | '.join(('—' if pd.isna(v) else f'{v:.4g}' if isinstance(v,float) else str(v)) for v in row)+' |')
    return '\n'.join(s)
def cp(k,n):
    if not n:return np.nan,np.nan
    return 0 if not k else beta.ppf(.025,k,n-k+1),1 if k==n else beta.ppf(.975,k+1,n-k)
def counts(g):
    return {'N':len(g),**{k:int(g[k].sum()) if k in g else 0 for k in GATES}}
def countrow(g):return dict(zip(['N']+SHORT,counts(g).values()))
def interval_table(df):
    rows=[];rng=np.random.default_rng(20261227)
    for c,g in df.groupby('cohort',sort=False):
      for t,h in [('Ellis',g[g.truth=='ellis']),('Non-Ellis',g[g.truth!='ellis'])]:
        n=len(h);p9=int(h.conditional_predictive.sum());p10=int(h.influence_screened.sum());p8=int(h.predictive_screened.sum())
        q=h.assign(d=h.influence_screened.astype(int)-h.conditional_predictive.astype(int),d8=h.conditional_predictive.astype(int)-h.predictive_screened.astype(int)).groupby('source_id').agg(d=('d','sum'),d8=('d8','sum'),n=('truth','size'))
        ix=rng.integers(0,len(q),(10000,len(q)));den=q.n.to_numpy()[ix].sum(1)
        for key,rate in [('P10 − P9', (p10-p9)/n),('P9 − P8',(p9-p8)/n)]:
            a=q['d' if key=='P10 − P9' else 'd8'].to_numpy()[ix].sum(1)/den;lo,hi=np.quantile(a,[.025,.975])
            rows.append(dict(cohort=c,truth=t,contrast=key,rate_difference=rate,cluster_lo=lo,cluster_hi=hi,source_clusters=len(q),events=n))
    return pd.DataFrame(rows)
def saved(fig,name):
    fig.savefig(O/name,bbox_inches='tight',pad_inches=.15);plt.close(fig)
def main():
    frames=[];status={}
    for c in COHORT:
        p=V/c/'status.json';status[c]=json.loads(p.read_text())
        path=V/c/'injection_scores.csv'
        if path.exists():frames.append(read(path))
    d=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
    audit=read(V/'real/audit.csv');real=read(V/'real/scores.csv').merge(audit[['source_id','group','field']],on='source_id',validate='one_to_one')
    trows=[];rrows=[];quality=[];det=[];raw=[]
    txt=['# Phase 10 | Prospective validation of predictive visit-influence screening','27 December 2026 (Melbourne). **Locked Track A pilot.** Protocol: `03_validation/phase10/PROTOCOL.md`. This is an unreviewed model-testing experiment, not a discovery or a survey completeness/false-alarm calibration.']
    txt+=['## 1. Executive findings']
    for c,g in d.groupby('cohort',sort=False):
        e=g[g.truth=='ellis'];f=g[g.truth!='ellis'];p9=int(e.conditional_predictive.sum());p10=int(e.influence_screened.sum());f9=int(f.conditional_predictive.sum());f10=int(f.influence_screened.sum())
        txt+=[f'**{LABEL[c]}:** {len(g)} scored simulated cases on {g.source_id.nunique()} distinct real cadences; Ellis recovery Phase 8 predictive {int(e.predictive_screened.sum())}/{len(e)}, Phase 9 {p9}/{len(e)}, Phase 10 {p10}/{len(e)}. Non-Ellis flags Phase 9 {f9}/{len(f)}, Phase 10 {f10}/{len(f)}. Conditional true-signal retention {p10}/{p9} and non-Ellis rejection {f9-f10}/{f9} (if denominator zero, not estimable). {status[c]["status"]} relative to locked eligible cohort ({status[c]["planned_events"]} planned cases).']
    txt+=[f'**Prospective Gaia controls:** {len(audit)} of 78 predeclared sources selected; {int((audit.has_phot&audit.has_ast).sum())} have both products, {int(audit.ingested.sum())} ingested, {len(real)} scored; {int(real.old_final_flag.sum())} original-only or original-complete flags, {int(real.wide_after_orbit.sum())} expanded reference, {int(real.conditional_predictive.sum())} conditional predictive and {int(real.influence_screened.sum())} influence-screened flags. No missing or failed sources count as negatives. Real controls are catalogue-labelled, not proven physical nulls.']
    txt+=['## 2. Locked design and statistical interpretation',
    'Phase 9 identified a false synthetic flag whose apparent predictive gain was concentrated in one observing visit. Before acquiring new sources or generating new draws, Phase 10 freezes its targeted remedy. On each conditional predictive flag, group cross-fitted AL squared-pull improvements (null minus Ellis) by quality-subset visit; choose the largest signed contributor, using earliest visit for a tie. Arithmetic deletion of its contribution (without refitting predictions) must leave gain ≥9. Additionally refit unchanged wide joint models after deleting the entire selected visit from both G and AL; require at least 25 remaining matched transits, rank 5, point-minus-Ellis χ² ≥15 and null-minus-Ellis χ² ≥25. These are sensitivity screens, not calibrated p-values. All inherited gates unchanged. Unevaluable cases cannot pass and are reported separately. The refit is deliberately not a held-out prediction.',
    'Fresh F7 (RA 80°, Dec −20°) and F8 (RA 285°, Dec +25°) catalogue cells: 2° cones, fixed ranked random_index selection, G 15–19, both epoch flags. Each field targets 12 standard stable stars (RUWE <1.4, ≥45 catalogue matched transits) and 12 challenge stable stars (1.4≤RUWE<2, ≥30 transits). Also 15 F7 eclipsing and 15 F8 classified other variables. No substitutions. Archive transfer uses all eligible previously scored pilot stable-control cadences never injected in Phases 1–9, not an independent real-sky control cohort.',
    'Each eligible stable cadence receives eight paired physical finite-source simulations (4 Ellis, 4 point on matched parameters) and five nuisance cases, including new double-visit artefacts and eclipsing blends. Prior illustrative ranges, actual noise, scan times, angles and recorded CCD masks retained; no Gaia processing rerun. All draws scored including out-of-bound parameters and inadequate event sampling. Truth labels describe the added synthetic signal, not the underlying object. 10000 source-cluster bootstrap resamples quantify paired differences within the selected cadence distribution. Exact binomial intervals are descriptive per-event intervals that ignore within-source dependence; they are not sky-wide rate intervals.']
    txt+=['## 3. Synthetic recovery and non-Ellis flags']
    for c,g in d.groupby('cohort',sort=False):
        txt+=[f'### {LABEL[c]}']
        rows=[]
        for t in TRUTHS:
            h=g[g.truth==t];r=dict(Signal=TN[t],**countrow(h));rows.append(r);trows.append(dict(cohort=c,truth=t,**counts(h)))
        txt+=[md(pd.DataFrame(rows))]
        h=g[g.truth=='ellis'];rows=[]
        for k in [5,6]:
            z=h[h.log10_radius_lower==k];r=dict(Radius=f'10^{k}–10^{k+1} km',**countrow(z));rows.append(r);rrows.append(dict(cohort=c,radius_lower=k,**counts(z)))
        txt+=[md(pd.DataFrame(rows))]
        cad=g.drop_duplicates('source_id');n=int(cad.source_id.nunique())
        qfrac=cad.agis_ccd_fraction;qt=cad.n_agis_transits
        inb=h.wide_in_bounds.sum()
        txt+=[f'AGIS selected CCD retention median {100*qfrac.median():.2f}% (range {100*qfrac.min():.2f}–{100*qfrac.max():.2f}%); matched AGIS transit count median {qt.median():.0f} (range {qt.min()}–{qt.max()}); {int((qt<25).sum())}/{n} cadences have fewer than 25 AGIS-matched transits (including {int((qt==0).sum())} with zero). {int(inb)}/{len(h)} matched physical draws within wide bounds.']
        for k,subset in [('CCD fraction < 0.98',g[g.agis_ccd_fraction<.98]),('CCD fraction ≥ 0.98',g[g.agis_ccd_fraction>=.98])]:
            for t,h1 in [('Ellis',subset[subset.truth=='ellis']),('Non-Ellis',subset[subset.truth!='ellis'])]:
                quality.append(dict(cohort=c,stratum=k,truth=t,sources=h1.source_id.nunique(),**counts(h1)))
        for t,h in [('Ellis',g[g.truth=='ellis']),('Non-Ellis',g[g.truth!='ellis'])]:
            for gate in ['predictive_screened','conditional_predictive','influence_screened']:
                k=int(h[gate].sum());lo,hi=cp(k,len(h));det.append(dict(cohort=c,truth=t,gate=gate,flags=k,n=len(h),rate=k/len(h),event_exact_lo=lo,event_exact_hi=hi))
            q=h[h.conditional_predictive];lo,hi=cp(int(q.influence_screened.sum()),len(q))
            det.append(dict(cohort=c,truth=t,gate='P10 retention given P9',flags=int(q.influence_screened.sum()),n=len(q),rate=q.influence_screened.mean() if len(q) else np.nan,event_exact_lo=lo,event_exact_hi=hi))
    rates=pd.DataFrame(det);rates.to_csv(V/'rates_intervals.csv',index=False)
    tdf=pd.DataFrame(trows);tdf.to_csv(V/'truth_recovery.csv',index=False)
    pd.DataFrame(rrows).to_csv(V/'radius_recovery.csv',index=False)
    qdf=pd.DataFrame(quality);qdf.to_csv(V/'quality_strata.csv',index=False)
    boot=interval_table(d);boot.to_csv(V/'paired_cluster_bootstrap.csv',index=False)
    txt+=['![Recovery and nuisance flags](Phase10_Recovery_and_Nuisance.png)','### Paired source-cluster bootstrap (proportions; differences are P10 − P9 and P9 − P8)',md(boot),'### Descriptive exact 95% event-level intervals (dependent events)',md(rates),'### Quality-stratified transfer (descriptive)',md(qdf[['cohort','stratum','truth','sources','N','conditional_predictive','influence_screened']]),'![Quality transfer](Phase10_Quality_Transfer.png)']
    txt+=['## 4. Influence diagnostic among conditional predictive flags']
    flags=d[d.conditional_predictive].copy();detail=[]
    for c,g in flags.groupby('cohort',sort=False):
        for t,h in [('Ellis',g[g.truth=='ellis']),('Non-Ellis',g[g.truth!='ellis'])]:
            detail.append(dict(cohort=c,truth=t,conditional_flags=len(h),ablation_pass=int(h.influence_ablation_pass.sum()),refit_pass=int(h.influence_refit_pass.sum()),unevaluable=int((h.influence_status!='evaluated').sum()),both_pass=int(h.influence_screened.sum())))
    detdf=pd.DataFrame(detail,columns=['cohort','truth','conditional_flags','ablation_pass','refit_pass','unevaluable','both_pass']);detdf.to_csv(V/'influence_attrition.csv',index=False)
    txt+=[md(detdf),'![Influence margins](Phase10_Influence_Margins.png)']
    cols=['cohort','source_id','trial','truth','conditional_null_gap','influence_gain_without_top','influence_refit_delta','influence_refit_improvement','influence_status','influence_screened']
    # Preserve source IDs & exact case identities in the separate flag table.
    flags.to_csv(V/'conditional_flags.csv',index=False)
    nuisance=flags[flags.truth!='ellis']
    if len(nuisance):
        cols += [k for k in ['oracle_top_hits_corrupted'] if k in nuisance]
        txt+=['Non-Ellis conditional flags, including any surviving:',md(nuisance.reindex(columns=cols))]
        rejected=nuisance[(~nuisance.influence_screened)&nuisance.influence_status.eq('evaluated')].sort_values(['cohort','source_id','trial'])
        if len(rejected):
            for cc,h in rejected.groupby('cohort',sort=False):
                rr=h.iloc[0];fn='Phase10_Nuisance_Case_Study.png' if cc=='archive_transfer' else 'Phase10_Fresh_Nuisance_Case_Study.png'
                txt+=[f'Illustrative {LABEL[cc].lower()} nuisance rejection: cadence {rr.source_id}, {rr.truth}; conditional gain {rr.conditional_null_gap:.3f}, after ablation {rr.influence_gain_without_top:.3f} (margin from locked threshold: {rr.influence_gain_without_top-9:+.3f}). The independent refit point−Ellis and null−Ellis gaps are {rr.influence_refit_delta:.3f} and {rr.influence_refit_improvement:.3f}. A threshold crossing is not a claim of robust universal rejection.','![Rejected nuisance case]('+fn+')']
    else:txt+=['No new non-Ellis case reached the Phase 9 conditional gate. Thus the new deletion rule has no independently estimated incremental nuisance rejection in these injections; the historical Phase 9 false flag motivated the rule and is not independent evidence.']
    lost=flags[(flags.truth=='ellis') & ~flags.influence_screened]
    txt+=['Ellis conditional flags rejected by the new gate:',md(lost.reindex(columns=cols[:10])) if len(lost) else 'None in the scored cases. This does not guarantee universal retention.']
    txt+=['## 5. Fresh prospective real observations']
    for (f,k),g in audit.groupby(['field','group'],sort=False):
        h=real[real.source_id.isin(g.source_id)];raw.append(dict(field=f,group=k,selected=len(g),photometry=int(g.has_phot.sum()),astrometry=int(g.has_ast.sum()),both=int((g.has_phot&g.has_ast).sum()),ingested=int(g.ingested.sum()),**countrow(h)))
    rdf=pd.DataFrame(raw);rdf.to_csv(V/'real_control_summary.csv',index=False);txt+=[md(rdf),'![Prospective controls](Phase10_Prospective_Controls.png)']
    rflags=real[real.wide_after_orbit]
    if len(rflags):
        txt+=['Reference flags (not discoveries):',md(rflags[['source_id','field','group','wide_delta','wide_ellis_improvement','predictive_screened','conditional_predictive','influence_screened']])]
    else:txt+=['No expanded+orbit reference flags; the nested screens cannot establish incremental real-data rejection in a cohort with no expanded reference flags.']
    oldflags=real[real.old_final_flag]
    if len(oldflags):
        cols=['source_id','field','group','old_delta','wide_delta','wide_ellis_chi2','wide_ellis_at_bound','orbit_chi2','wide_after_orbit']
        txt+=['### Original-detector flags: descriptive post hoc follow-up',md(oldflags.reindex(columns=cols))]
        for row in oldflags.to_dict('records'):
            txt+=[f"Gaia {row['source_id']} passes the original complete detector, but the expanded point-minus-Ellis gap is {row['wide_delta']:.3f} (initial required ≥15). Expanded Ellis χ² {row['wide_ellis_chi2']:.3f}; periodic orbital-motion competitor χ² {row['orbit_chi2']:.3f}. The expanded Ellis fit is at a parameter bound: {row['wide_ellis_at_bound']}. Raw χ² comparisons do not establish physical orbital identity. This source is not a Phase 9 or Phase 10 candidate, and no external confirmation is claimed."]
            fn='Phase10_Real_Diagnostic_'+row['source_id']+'.png'
            if (O/fn).exists():txt+=['![Post hoc real-source model comparison]('+fn+')']
        extra=V/'real'/'posthoc_original_flags.csv'
        if extra.exists():
            txt+=[md(read(extra)[['source_id','orbit_period_days','orbit_max_projected_amp_mas','orbit_flux_fractional_amp','orbit_g_chi2','orbit_al_chi2','orbit_minus_wide_ellis']]),'The orbital competitor was repeated from the frozen model, and the saved expanded fit predictions independently reconstructed; this is an exploratory post hoc diagnostic, not part of the locked selection rule.']
    txt+=['These are new F7/F8 cells, separate from the original 360-target programme (178 selected/169 scored through Phase 9). Catalogue classes and stable labels are imperfect; a real flag would require independent conventional-source vetting, not be a confirmed wormhole. No external follow-up or candidate counterpart confirmation is claimed.']
    txt+=['## 6. Interpretation and next step']
    survive=int(flags[flags.truth!='ellis'].influence_screened.sum());nd=int((flags.truth!='ellis').sum());lostn=len(lost)
    if survive:txt+=[f'{survive} of {nd} new conditional non-Ellis flags survive the added rule. Therefore the influence screen does not eliminate all nuisance hypotheses and should remain a supplementary ranking label.']
    elif nd:txt+=[f'All {nd} new conditional non-Ellis flags fail the added rule. This is encouraging independent rejection evidence for these injected nuisance distributions, not sufficient to estimate a low survey false-alarm rate.']
    else:txt+=['No independent conditional non-Ellis flag is available to measure additional rejection. A targeted adversarial test plus independently sampled conventional transients is needed.']
    txt+=[f'The additional gate rejects {lostn} conditional Ellis injections in this experiment. Keep all preceding rankings available; neither a pass nor a failure proves source identity. A much larger, representative validation incorporating blended variable stars, binaries, compact-object microlensing, scan-correlated errors, quality changes that Gaia would make for real events, and survey-scale trials calibration is required. Predeclare new thresholds if desired and validate on held-out cadences rather than retuning this cohort. Then perform a broader anomaly search with independent astrometric/photometric and spectroscopic follow-up. The bounded Phase 10 pilot cannot support an abundance bound, false discovery rate or existence claim.']
    v=json.loads((V/'verification.json').read_text()) if (V/'verification.json').exists() else {}
    txt+=['## 7. Reproducibility and data provenance',
          f'Protocol SHA-256: `{(V/"protocol_sha256.txt").read_text().split()[0]}`. Verification status: {v.get("status","pending")}; {v.get("frozen_code_files","not yet verified")} inherited code files compared against Week 9 archive; {v.get("simulation_events_verified","not yet verified")} synthetic events checked, {v.get("injection_files_hashed","not yet verified")} injection files hashed; {v.get("verified_raw_products","not yet verified")} raw split Gaia products verified. Reconstructed signal, mask, fold, residual and nested gate checks are separate from re-optimizing every numerical fit. Code, draw tables, scores, full manifests, plots and raw/derived products archived.',
          'Data credit: ESA/Gaia/DPAC. Public Gaia DR4 archive and DataLink: https://gea.esac.esa.int/archive/ . The previous scientific manuscript describes phases 1–9; this report is a supplementary update, not a new peer-reviewed paper.']
    # charts
    fig,axes=plt.subplots(len(frames),2,figsize=(12.8,3.8*len(frames)),squeeze=False,gridspec_kw={'width_ratios':[1,1.8]})
    legend=None
    shorttruth={'point':'Point\nlens','visit_artifact':'Single-visit\nartefact','aperiodic_blend':'Aperiodic\nblend','multivisit_confound':'Multi-visit\nconfound','double_visit_artifact':'Double-visit\nartefact','eclipse_blend':'Eclipsing\nblend','ellis':'Ellis lens'}
    for j,(c,g) in enumerate(d.groupby('cohort',sort=False)):
        for ax,truthlist,title in [(axes[j,0],['ellis'],'Ellis recovery'),(axes[j,1],TRUTHS[1:],'Non-Ellis flag rate')]:
            gates=GATES[1:];x=np.arange(len(truthlist));w=.12;bars=[]
            for k,gate in enumerate(gates):
                vals=[g[g.truth==t][gate].mean()*100 for t in truthlist]
                bar=ax.bar(x+(k-2.5)*w,vals,w,color=COLORS[k+1],label=SHORT[k+1]);bars.append(bar)
                if len(truthlist)==1:ax.bar_label(bar,labels=[f'{int(g.loc[g.truth=="ellis",gate].sum())}'],padding=3,fontsize=8)
            if legend is None:legend=bars
            ax.set_title(LABEL[c]+' | '+title,loc='left',weight='bold',fontsize=11)
            ax.set_xticks(x,[shorttruth[t]+'\n(n='+str((g.truth==t).sum())+')' for t in truthlist],rotation=0,ha='center',fontsize=9)
            ax.set_ylabel('% of scored simulations');ax.set_ylim(bottom=0);ax.grid(axis='y',alpha=.2)
    for k in [0,1]:
        hi=max(ax.get_ylim()[1] for ax in axes[:,k])*1.1
        for ax in axes[:,k]:ax.set_ylim(0,max(1,hi))
    fig.suptitle('Phase 10 | Nested detector performance',weight='bold',fontsize=15,y=.99)
    fig.legend(legend,SHORT[1:],loc='upper center',bbox_to_anchor=(.5,.955),ncol=6,frameon=False,fontsize=9)
    fig.tight_layout(rect=[0,0,1,.91]);saved(fig,'Phase10_Recovery_and_Nuisance.png')
    fig,axes=plt.subplots(1,2,figsize=(11,4.6))
    for c,g in flags.groupby('cohort'):
        for t,h in [('Ellis',g[g.truth=='ellis']),('Non-Ellis',g[g.truth!='ellis'])]:
            marker='o' if c=='fresh' else '^';color='#18856e' if t=='Ellis' else '#c35346'
            for ax,xx,yy in [(axes[0],'conditional_null_gap','influence_gain_without_top'),(axes[1],'influence_refit_delta','influence_refit_improvement')]:
                ax.scatter(h[xx],h[yy],label=LABEL[c]+' · '+t,marker=marker,color=color,alpha=.85,edgecolor='white',s=55)
    for ax in axes:
        ax.set_xscale('symlog',linthresh=15);ax.set_yscale('symlog',linthresh=15);ax.grid(alpha=.2)
    axes[0].axhline(9,color='#111827',ls='--',lw=1);axes[0].set(xlabel='Total held-out null–Ellis gain',ylabel='Gain excluding top visit',title='Arithmetic ablation (threshold 9)')
    axes[1].axvline(15,color='#111827',ls='--',lw=1);axes[1].axhline(25,color='#111827',ls='--',lw=1);axes[1].set(xlabel='Refit point–Ellis Δχ²',ylabel='Refit null–Ellis Δχ²',title='Whole-visit deletion refit')
    if len(flags):axes[0].legend(frameon=False,loc='best',fontsize=8)
    else:
        for ax in axes:ax.text(.5,.5,'No conditional flags',ha='center',transform=ax.transAxes)
    fig.suptitle('Phase 10 | Independent influence margins (conditional flags only)',fontsize=14,weight='bold');fig.tight_layout();saved(fig,'Phase10_Influence_Margins.png')
    fig,axes=plt.subplots(1,2,figsize=(12,4.8))
    x=np.arange(len(rdf));gl={'stable_standard':'Standard\nstable','stable_challenge':'Challenge\nstable','eclipsing':'Eclipsing','other_variable':'Other\nvariable'};labs=[f'{r.field}\n{gl.get(r.group,r.group)}' for r in rdf.itertuples()];width=.23
    for i,(k,color) in enumerate([('selected','#8794ad'),('both','#327ba8'),('N','#18856e')]):axes[0].bar(x+(i-1)*width,rdf[k],width,label={'selected':'Selected','both':'Both products','N':'Scored'}[k],color=color)
    axes[0].set_xticks(x,labs,rotation=0,ha='center',fontsize=9);axes[0].set_ylabel('Sources');axes[0].set_title('Acquisition and scoring');axes[0].legend(frameon=False,fontsize=8);axes[0].grid(axis='y',alpha=.2)
    for i,k in enumerate(['Reference','P9 predictive','P10 influence']):axes[1].bar(x+(i-1)*width,rdf[k],width,label=k,color=[COLORS[1],COLORS[-2],COLORS[-1]][i])
    axes[1].set_xticks(x,labs,rotation=0,ha='center',fontsize=9);axes[1].set_ylabel('Flagged sources');axes[1].set_title('Flags among scored sources');axes[1].legend(frameon=False,fontsize=8);axes[1].set_ylim(0,max(1,rdf['Reference'].max()+1));axes[1].grid(axis='y',alpha=.2)
    if not rdf['Reference'].sum():
        axes[1].set_yticks([0,1]);axes[1].text(.5,.48,f'0 reference flags among {int(rdf.N.sum())} scored sources',ha='center',transform=axes[1].transAxes,color='#4b5563',fontsize=10)
    fig.suptitle('Phase 10 | Fresh prospective Gaia controls',fontsize=15,weight='bold');fig.tight_layout();saved(fig,'Phase10_Prospective_Controls.png')
    fig,axes=plt.subplots(1,2,figsize=(11,4.7))
    for c,g in d.groupby('cohort',sort=False):
        cad=g.drop_duplicates('source_id')
        axes[0].scatter(cad.n_agis_transits,100*cad.agis_ccd_fraction,s=26,alpha=.75,label=LABEL[c])
    axes[0].set(xlabel='AGIS-matched transits',ylabel='AGIS fraction of selected CCDs (%)',title='New cadence quality distributions');axes[0].legend(frameon=False,fontsize=8);axes[0].grid(alpha=.2)
    q=qdf[qdf.truth=='Ellis'];x=np.arange(len(q));w=.3
    for i,key in enumerate(['conditional_predictive','influence_screened']):
        vals=np.divide(q[key],q.N,out=np.zeros(len(q),float),where=q.N>0)*100;axes[1].bar(x+(i-.5)*w,vals,w,label=['P9 predictive','P10 influence'][i],color=COLORS[-2+i])
    axes[1].set_xticks(x,[('Archival' if r.cohort=='archive_transfer' else 'Fresh')+'\n'+('CCD <98%' if '<' in r.stratum else 'CCD ≥98%')+f'\nn={r.N}' for r in q.itertuples()],rotation=0);axes[1].set(ylabel='% of Ellis cases recovered',title='Quality-stratified recovery');axes[1].legend(frameon=False,fontsize=8);axes[1].grid(axis='y',alpha=.2)
    fig.suptitle('Phase 10 | CCD quality and recovery transfer',fontsize=15,weight='bold');fig.tight_layout();saved(fig,'Phase10_Quality_Transfer.png')
    (O/'Week10_Predictive_Influence_Validation_Report.md').write_text('\n\n'.join(txt)+'\n')
    print('REPORT COMPLETE',len(d),'simulations',len(real),'real scores',len(flags),'conditional flags')
if __name__=='__main__':main()
