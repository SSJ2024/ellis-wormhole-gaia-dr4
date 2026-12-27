"""Phase9 aggregate analysis, verification of real provenance, report, figures."""
import json,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from phase9_detector import ROOT,V,D
O=ROOT/'04_results'
M=['old_final_flag','wide_after_orbit','quality_screened','predictive_screened','joint_supported','conditional_predictive']
N=['Original','Reference','P8 quality','P8 predictive','P9 joint','P9 predictive']
C=['#8c9baa','#426b9b','#84b5b4','#205f70','#e1ac63','#178b77']
T=['ellis','point','visit_artifact','aperiodic_blend','multivisit_confound'];L=['Ellis lens','Ordinary lens','Visit artefact','Variable blend','Multi-visit confound']
def table(d):
    def fmt(v):
        if isinstance(v,(float,np.floating)):return '—' if not np.isfinite(v) else f'{v:.4g}'
        return str(v).replace('|','/')
    return '| '+' | '.join(map(str,d.columns))+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(fmt(v) for v in row)+' |' for row in d.itertuples(index=False,name=None))
def style(a,axis='y'):
    a.spines[['top','right']].set_visible(False);a.grid(axis=axis,alpha=.16);a.set_axisbelow(True)
def bootstrap(x):
    rng=np.random.default_rng(92628);ids=sorted(x.source_id.unique());ix=rng.integers(0,len(ids),(10000,len(ids)));res=[]
    for t in T+['non_ellis']:
        z=x[x.truth==t] if t!='non_ellis' else x[x.truth!='ellis']
        a=z.groupby('source_id')[M].mean().loc[ids].to_numpy(float);s=a[ix].mean(1)
        for k,m in enumerate(M):
            lo,hi=np.quantile(s[:,k],[.025,.975]);res.append(dict(truth=t,method=m,rate=a[:,k].mean(),lo=lo,hi=hi))
        for u,v in [(2,4),(3,5),(1,5)]:
            lo,hi=np.quantile(s[:,v]-s[:,u],[.025,.975]);res.append(dict(truth=t,method=M[v]+'_minus_'+M[u],rate=(a[:,v]-a[:,u]).mean(),lo=lo,hi=hi))
    return pd.DataFrame(res)
def figures(x,b,inf,real,audit):
    e=x[x.truth=='ellis'];y=[int(e[m].sum()) for m in M];fig,ax=plt.subplots(1,2,figsize=(13,5.7),gridspec_kw={'width_ratios':[1.1,1]})
    ax[0].bar(range(6),np.array(y)/60*100,color=C,width=.7)
    for i,v in enumerate(y):ax[0].text(i,v/60*100+1.2,f'{v}/60\n{v/60:.1%}',ha='center',fontsize=9,fontweight='bold')
    ax[0].set_xticks(range(6),['Original','Expanded\n+ orbit','P8\nquality','P8\npredictive','P9\njoint','P9\npredictive']);ax[0].set_ylabel('Recovery (%)');ax[0].set_ylim(0,42);ax[0].set_title('A. Fresh simulated Ellis events (n=60)')
    xx=np.arange(4);w=.18;methods=[1,2,3,4,5];w=.155
    for j,i in enumerate(methods):
        v=[int(x.loc[x.truth==t,M[i]].sum()) for t in T[1:]]
        ax[1].bar(xx+(j-2)*w,v,width=w,color=C[i],label=N[i])
        for k,z in enumerate(v):
            if z:ax[1].text(xx[k]+(j-2)*w,z+.2,str(z),ha='center',fontsize=8)
    ax[1].set_xticks(xx,['Ordinary\nn=60','Visit\nn=30','Blend\nn=30','Multi-visit\nn=30']);ax[1].set_ylim(0,15);ax[1].set_ylabel('False Ellis flags');ax[1].set_title('B. Simulated non-Ellis events (n=150)');ax[1].legend(frameon=False,fontsize=8,loc='upper left')
    for a in ax:style(a)
    fig.suptitle('Phase 9 | Independent-cadence simulation transfer',fontsize=16,fontweight='bold');fig.text(.5,.02,'210 injections on 30 previously observed star cadences. No calibrated population false-alarm rate.',ha='center',fontsize=9.5,color='#475569');fig.tight_layout(rect=(0,.06,1,.93));fig.savefig(O/'Phase9_Recovery_Comparison.png',dpi=175,bbox_inches='tight');plt.close(fig)
    # Trace the falsely flagged single-visit nuisance, using exact held-out contributions.
    bad=inf[(inf.truth=='visit_artifact')&inf.conditional_predictive].iloc[0]
    t=pd.read_csv(V/'evidence'/f"{bad.source_id}_{bad.trial}_{bad.truth}"/'conditional_predictions.csv',dtype={'transit_id':str});t['gain']=t.null_sq_pull-t.ellis_sq_pull;vg=t.groupby('visit').gain.sum()
    fig,ax=plt.subplots(1,2,figsize=(12,5),gridspec_kw={'width_ratios':[1.5,1]})
    ax[0].bar(vg.index,vg,color=['#d8724a' if i==bad.top_predictive_visit else '#62849e' for i in vg.index]);ax[0].axhline(0,color='#82909c',lw=.8);ax[0].set_xlabel('Chronological visit index');ax[0].set_ylabel('Held-out AL null minus Ellis chi-square');ax[0].set_title('A. One corrupted visit dominates')
    ax[0].annotate(f"Injected visit {int(bad.injected_visit)}\nGain +{bad.top_positive_gain:.1f}",xy=(bad.top_predictive_visit,bad.top_positive_gain),xytext=(bad.top_predictive_visit-9,bad.top_positive_gain*.86),arrowprops=dict(arrowstyle='->',color='#a64c2a'),fontsize=10,ha='center')
    vals=[bad.total_gain,bad.gain_without_top];ax[1].bar([0,1],vals,color=['#319a92','#d8724a'],width=.6);ax[1].axhline(0,color='#82909c',lw=.8);ax[1].set_xticks([0,1],['All visits','Without top visit']);ax[1].set_ylabel('Total held-out AL gain')
    for i,v in enumerate(vals):ax[1].text(i,v+(15 if v>0 else -12),f'{v:+.1f}',ha='center',va='bottom' if v>0 else 'top',fontweight='bold')
    ax[1].set_ylim(-500,220);ax[1].set_title('B. Apparent detection disappears')
    for a in ax:style(a)
    fig.suptitle('Phase 9 | Why the false predictive flag survived',fontsize=16,fontweight='bold');fig.text(.5,.02,'Post-hoc diagnostic on an injected artefact, not a real wormhole. Locked tier unchanged.',ha='center',fontsize=9.5,color='#475569');fig.tight_layout(rect=(0,.06,1,.93));fig.savefig(O/'Phase9_False_Flag_Influence.png',dpi=175,bbox_inches='tight');plt.close(fig)
    # Predictive visit-deletion stress across all accepted simulated cases.
    accepted=inf[(inf.truth!='real')&inf.conditional_predictive].copy().sort_values(['truth','source_id','trial']);fig,ax=plt.subplots(figsize=(11,5.5));yy=np.arange(len(accepted));vs=accepted.max_predictive_gain_delta.to_numpy();co=['#d8724a' if t!='ellis' else '#178b77' for t in accepted.truth];labs=[('Ellis' if t=='ellis' else 'Artefact')+' '+s[-6:]+' / '+str(q) for t,s,q in zip(accepted.truth,accepted.source_id,accepted.trial)];ax.barh(yy,vs,color=co);ax.axvline(15,color='#334155',ls='--',label='Reference gap threshold = 15');ax.set_yticks(yy,labs);ax.set_xlabel('Refit ordinary-minus-Ellis chi-square after deleting top predictive visit');ax.set_title('Phase 9 | Supplementary visit-deletion stress test',fontsize=15,fontweight='bold')
    for i,v in enumerate(vs):ax.text(v+max(vs)*.015,i,f'{v:.1f}',va='center',fontsize=9)
    ax.legend(frameon=False,loc='lower right');ax.set_xlim(min(0,min(vs)*1.2),max(vs)*1.15);style(ax,'x');fig.text(.5,.02,'Exploratory post-hoc refit, not a prospectively validated rule; improvement vs null also required.',ha='center',fontsize=9.5,color='#475569');fig.tight_layout(rect=(0,.06,1,1));fig.savefig(O/'Phase9_Visit_Deletion_Stress.png',dpi=175,bbox_inches='tight');plt.close(fig)
    # Prospective cohort: planned/selected/paired/flags by sample.
    cohorts=['Classified controls','Unclassified pilot'];planned=[30,24];sel=[];sc=[];ref=[];pred=[]
    for m in [audit.group.ne('unclassified'),audit.group.eq('unclassified')]:
        ids=set(audit.loc[m,'source_id']);r=real[real.source_id.isin(ids)];sel.append(int(m.sum()));sc.append(len(r));ref.append(int(r.wide_after_orbit.sum()));pred.append(int(r.conditional_predictive.sum()))
    fig,ax=plt.subplots(figsize=(9.5,5.6));xx=np.arange(2);w=.15
    for j,(val,lab,col) in enumerate(zip([planned,sel,sc,ref,pred],['Planned','Selected','Scored','Reference flags','P9 predictive flags'],['#94a3b8','#426b9b','#319a92','#e1ac63','#d8724a'])):
        ax.bar(xx+(j-2)*w,val,width=w,color=col,label=lab)
        for i,v in enumerate(val):ax.text(xx[i]+(j-2)*w,v+.5,str(v),ha='center',fontsize=9)
    ax.set_xticks(xx,cohorts);ax.set_ylim(0,34);ax.set_ylabel('Gaia sources');ax.legend(frameon=False,fontsize=9);style(ax);ax.set_title('Phase 9 | Prospective multi-field transfer',fontsize=15,fontweight='bold');fig.text(.5,.02,'F4 cells unavailable; F6 cells returned. Missing sources are not negative controls.',ha='center',fontsize=9.5,color='#475569');fig.tight_layout(rect=(0,.06,1,1));fig.savefig(O/'Phase9_Prospective_Search.png',dpi=175,bbox_inches='tight');plt.close(fig)
def main():
    x=pd.read_csv(V/'injection_scores.csv',dtype={'source_id':str,'trial':str});b=pd.read_csv(V/'retrospective_scores.csv',dtype={'source_id':str,'trial':str});inf=pd.read_csv(V/'posthoc_influence.csv',dtype={'source_id':str,'trial':str});r=pd.read_csv(V/'real/scores.csv',dtype={'source_id':str});a=pd.read_csv(V/'real/audit.csv',dtype={'source_id':str});cat=pd.read_csv(D/'sample.csv',dtype={'source_id':str});assert len(x)==210 and len(b)==23 and len(a)==len(cat)==27 and cat.source_id.is_unique
    assert set(r.source_id)==set(a[a.scored].source_id)
    prior={'4511290951726598656'}
    for n in ['development','holdout','pilot','phase7','phase8']:prior|=set(pd.read_csv(ROOT/f'01_data/{n}/sample.csv',dtype={'source_id':str}).source_id)
    assert not set(cat.source_id)&prior
    logs=json.loads((V/'real/batch_manifest.json').read_text());receipts=set()
    for rec in logs:
        if rec['status']=='ok':assert hashlib.sha256((ROOT/rec['file']).read_bytes()).hexdigest()==rec['sha256']
        for z in rec['received']:
            assert hashlib.sha256((ROOT/z['file']).read_bytes()).hexdigest()==z['sha256'];receipts.add((z['source_id'],rec['product']))
    for z in a.itertuples(index=False):
        assert z.has_phot==((z.source_id,'epoch_photometry') in receipts) and z.has_ast==((z.source_id,'epoch_astrometry') in receipts)
    for j in json.loads((V/'catalogue_manifest.json').read_text()):
        if j['status']=='ok':assert hashlib.sha256((ROOT/j['file']).read_bytes()).hexdigest()==j['sha256']
    e=x[x.truth=='ellis'];bt=bootstrap(x);bt.to_csv(V/'cluster_bootstrap.csv',index=False)
    cts=pd.DataFrame([dict(truth=l,N=len(x[x.truth==t]),**{n:int(x.loc[x.truth==t,m].sum()) for m,n in zip(M,N)}) for t,l in zip(T,L)]);cts.to_csv(V/'recovery_summary.csv',index=False)
    strata=pd.DataFrame([dict(radius=f'10^{int(k)}–10^{int(k)+1} km',N=len(g),**{n:int(g[m].sum()) for m,n in zip(M,N)}) for k,g in e.groupby('log10_radius_lower')])
    bridge=b.groupby('truth')[['reference','quality_screened','predictive_screened','joint_supported','conditional_predictive']].sum().reset_index();c=bt[(bt.truth=='ellis')&bt.method.isin(M+['conditional_predictive_minus_predictive_screened'])][['method','rate','lo','hi']]
    r=r.merge(cat[['source_id','field','group','phot_variable_best_class']],on='source_id',validate='one_to_one')
    summary=[]
    for k,g in a.groupby('group'):
        z=r[r.group==k];summary.append(dict(group=k,selected=len(g),photometry=int(g.has_phot.sum()),astrometry=int(g.has_ast.sum()),scored=len(z),**{n:int(z[m].sum()) for m,n in zip(M,N)}))
    summary=pd.DataFrame(summary);summary.to_csv(V/'real/summary.csv',index=False)
    bad=inf[(inf.truth=='visit_artifact')&inf.conditional_predictive].iloc[0];post=inf[(inf.truth=='ellis')&inf.conditional_predictive]
    assert len(post)==8
    figures(x,b,inf,r,a)
    v=json.loads((V/'verification.json').read_text());controls=summary[summary.group!='unclassified'];unknown=summary[summary.group=='unclassified']
    refs=r[r.old_final_flag|r.wide_after_orbit]
    parts=[
    '# Phase 9 | Photometry-conditioned astrometric prediction and prospective search',
    '26 December 2026. Locked experiment: 03_validation/phase9/PROTOCOL.md. Prior detector and Phase8 tiers unchanged. New tiers are complementary research rankings, not significance tests or an adopted discovery rule.',
    '## Executive findings',
    'Retrospective Phase8 transfer increased predictive recovery from 4/42 to 7/42, with no previous nuisance/reference real flag passing. Fresh paired injection test on 30 previously unused F3 injection cadences: 210 cases (60 Ellis, 60 ordinary, and 90 nuisance). Phase8 predictive recovered 3/60; Phase9 recovered 8/60, retaining all three prior hits and adding five. Both predictive methods flagged the same single-visit artefact (1/150 non-Ellis). The new joint tier also flagged a multi-visit confound. This is evidence of a sensitivity improvement within the test distribution, not enough to claim specificity or replace prior tiers.',
    '## 1. Method and validation design',
    'Keep expanded+orbit, original, and Phase8 thresholds exactly as frozen. The complementary joint-supported tier retains every Phase8 screen except requiring AL point-minus-Ellis >= -9 instead of >=5 on full and AGIS subset. G and AL improvement vs their nulls each >=9; joint classification already requires reference criteria. This accepts positional evidence of lensing when it does not separately discriminate lens geometry; large AL contradiction still disallowed. All absolute, conventional spline, CCD quality and whole-visit deletion checks retained. New conditional predictive tier fits all quality-subset G photometry and only alternating AL visits, using unchanged wide optimizer with an unequal-channel adapter. It predicts withheld AL from training-only astrometric baseline and lens shape: held-out null–Ellis >=9 and point–Ellis >=-9. Not independent of photometry, not proof of astrophysical identity; geometry and G selection can correlate with AL systematics. Phase8 predicts AL from fits excluding both channels per test visit, and requires positive point–Ellis gap.',
    '## 2. Retrospective bridge (not independent)',
    table(bridge),'Full Phase8 simulation denominators 42 Ellis + 84 non-Ellis; only the 19 reference hits are replayed because both tiers are nested. All four previously inspected real reference flags fail. No threshold tuned after the prospective test.',
    '## 3. Fresh paired simulations',
    '60 matched physical configurations over 30 Phase8 F3 stable-star cadences never used for injections previously, random fresh physical draws. Include all configurations (48/60 inside wide bounds). Finite-source CCD-aware AL and G signals preserve actual noise, times, scan angles and recorded masks. Simulated distances/stellar sizes/blends are illustrative assumptions, not measured source properties. The additional multi-visit nuisance has Gaussian central brightening and adjacent dips plus a smooth, fixed-direction astrometric bump offset in time, not a lens centroid model. Other nuisances as Phase8. No Gaia processing rerun; AGIS inclusion may change for genuine events.',
    table(cts),table(strata),'![Recovery comparison](Phase9_Recovery_Comparison.png)',
    f'F3 quality subset median {e.n_agis_transits.median():.0f} matched transits (range {int(e.n_agis_transits.min())}–{int(e.n_agis_transits.max())}); mean selected CCD AGIS retention {e.agis_ccd_fraction.mean():.2%}, compared to 97.59% on Phase8 F5 cadences. This is a different and cleaner/higher-coverage sample, not a transfer to heavily rejected CCDs. Independent simulation cadences, not a representative real population. Source-cluster bootstrap (10,000 draws; paired conditional uncertainty):',table(c),
    '## 4. The false predictive flag and why it matters',
    f'Injected single-visit artefact on {bad.source_id}, original visit {int(bad.injected_visit)}, passed both locked predictive tiers. Two corrupted transits had an injected AL offset of about 4.79 mas with correlated G change. The locked maximum ordinary–Ellis deletion removed a different visit. Conditional prediction total AL null–Ellis gain {bad.total_gain:+.2f}, of which one visit contributed {bad.top_positive_gain:+.2f} (largest positive visit contribution {bad.max_positive_share:.1%} of sum of positive visit gains). Other fold gain {bad.fold1_gain:+.2f} despite positive fold0 {bad.fold0_gain:+.2f}. Excluding that visit without refit changes total to {bad.gain_without_top:+.2f}. Algorithmic deletion of max predictive-gain visit is the oracle corrupted visit here; refit delta drops to {bad.max_predictive_gain_delta:.3f} vs required 15, improvement vs null {bad.max_predictive_gain_improvement:.3f}. No locked classification changed. Zero false claims are unwarranted.',
    '![False flag influence](Phase9_False_Flag_Influence.png)',
    f'Post-hoc sensitivity: all 8 recovered Ellis cases have held-out gain >=9 even after subtracting the maximum contributor without refit; full model refit after removing that visit preserves the initial 15/25 gaps for {int(post.max_predictive_gain_initial_pass.eq(True).sum())}/8. This motivates, but does not validate, a separate visit-level predictive influence check. It needs a new independent test before use. Both genuine and nuisance cases remain in historical score counts.',
    '![Visit deletion stress](Phase9_Visit_Deletion_Stress.png)',
    '## 5. Prospective Gaia observations',
    'Two F4 catalogue cells (15 other-variable controls, 12 unclassified) terminated ABORTED. F6 returned 15 eclipsing controls and 12 unclassified sources under fixed ranked-prefix queries (exact complete TOP-N). All source IDs distinct from every earlier selection. No replacements.',
    table(summary),'![Prospective search](Phase9_Prospective_Search.png)',
    f'Original control target now {163+int(controls.selected.sum())} selected; {154+int(controls.scored.sum())} scored of 360 planned. All new controls classified eclipsing; label not a proven astrophysical truth. Unclassified sample is enriched and not a blind sky census. {len(logs)} actual DataLink requests, {sum(z["status"]=="ok" for z in logs)} successful, {len(receipts)} verified split products. Missing products and cells not negatives. The two nested new tiers can only affect reference flags.',
    '## 6. Real flagged sources',
    (table(refs[['source_id','group','phot_variable_best_class','old_final_flag','wide_after_orbit','quality_screened','predictive_screened','joint_supported','conditional_predictive']]) if len(refs) else 'No source passed either complete original or expanded+orbit reference rule. No candidate is supported by the locked tiers. No external counterpart investigation needed for a final flag in this checkpoint.'),
    '## 7. Reproducibility and decision',
    f'Compared {len(v["frozen_code_files_equal_phase8"])} inherited code files byte-for-byte to Week8 ZIP. Deterministic draw/CCD injection reconstruction, {v["verified_injection_files"]} injected CSVs SHA256, nested gates and held-out prediction checks (exact row/fold partitions and chi-square reconciliation). Verified catalogue and product receipts. All-null class column was normalized for CSV replay without changing calculations.',
    'Use Phase9 conditional prediction as an additional prioritization label, not a discovery decision and not sole detector. The 2.67x recovery vs old predictive on fresh tests comes with the same 1/150 false flag, not adequate survey specificity. Phase10 should predeclare a predictive-influence rule, test independent artefact/variable populations, add new classified-variable controls, and continue targeted candidate searches. No credible Ellis-wormhole detection or population abundance claim.',
    'Data provenance: ESA Gaia DR4 epoch photometry and astrometry via public DataLink, Gaia DPAC. Archive query and acquisition manifests and all raw products retained. ESA Gaia mission: https://www.cosmos.esa.int/gaia ; DPAC https://www.cosmos.esa.int/web/gaia/dpac/consortium.']
    (O/'Week9_Conditional_Prediction_Report.md').write_text('\n\n'.join(parts)+'\n');print('REPORT',len(x),'injections,',len(r),'real,',len(receipts),'verified source products; flags',len(refs))
if __name__=='__main__':main()
