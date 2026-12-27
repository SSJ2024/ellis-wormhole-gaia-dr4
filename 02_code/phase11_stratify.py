"""Predeclared radius, field, CCD-quality strata and conditional retention diagnostics."""
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from phase11_report import ROOT,V,O,GATES,LABELS,COLORS,read,md,flag,savefig,theme
def main():
    frames=[]
    for co in ['calibration','transfer']:
        p=V/co/'injection_scores.csv'
        if p.exists():
            d=read(p)
            if len(d):frames.append(d)
    d=pd.concat(frames,ignore_index=True)
    d['binary_truth']=np.where(d.truth.eq('ellis'),'Ellis','Non-Ellis')
    d['quality_stratum']=np.where(d.n_agis_transits.lt(25),'AGIS <25 matched',np.where(d.agis_ccd_fraction.lt(.98),'AGIS CCD fraction <0.98','AGIS CCD fraction >=0.98'))
    def counts(g):
        r=dict(N=len(g),source_clusters=g.source_id.nunique())
        r.update({k:int(flag(g,k).sum()) for k in GATES})
        return r
    radius=[]
    for (co,origin,k,truth),g in d[d.truth.isin(['ellis','point'])].groupby(['cohort','origin','log10_radius_lower','truth']):radius.append(dict(cohort=co,origin=origin,log10_radius_lower=int(k),truth=truth,**counts(g)))
    radius=pd.DataFrame(radius);radius.to_csv(V/'radius_strata.csv',index=False)
    q=[]
    for key,g in d.groupby(['cohort','origin','quality_stratum','binary_truth']):q.append(dict(zip(['cohort','origin','quality_stratum','truth'],key),**counts(g)))
    q=pd.DataFrame(q);q.to_csv(V/'quality_strata.csv',index=False)
    fld=[]
    for key,g in d.groupby(['cohort','field','binary_truth']):fld.append(dict(zip(['cohort','field','truth'],key),**counts(g)))
    pd.DataFrame(fld).to_csv(V/'field_strata.csv',index=False)
    c=[]
    for key,g in d[flag(d,'conditional_predictive')].groupby(['cohort','truth']):
        c.append(dict(cohort=key[0],truth=key[1],conditional_flags=len(g),ablation_pass=int(flag(g,'influence_ablation_pass').sum()),refit_pass=int(flag(g,'influence_refit_pass').sum()),influence_unevaluable=int(g.influence_status.ne('evaluated').sum()),retained=int(flag(g,'influence_screened').sum())))
    c=pd.DataFrame(c,columns=['cohort','truth','conditional_flags','ablation_pass','refit_pass','influence_unevaluable','retained']);c.to_csv(V/'influence_attrition.csv',index=False)
    fig,ax=plt.subplots(1,2,figsize=(11,5))
    a=radius[radius.truth.eq('ellis')].groupby(['cohort','log10_radius_lower'])[['N']+GATES[2:]].sum().reset_index();a['label']=a.cohort.str.title()+'\n10^'+a.log10_radius_lower.astype(str)+'–10^'+(a.log10_radius_lower+1).astype(str)
    b=q[q.truth.eq('Ellis')].groupby(['cohort','quality_stratum'])[['N']+GATES[2:]].sum().reset_index();b['label']=b.cohort.str.title()+'\n'+b.quality_stratum.str.replace('AGIS CCD fraction','CCD',regex=False)
    for aa,x,lab in [(ax[0],a,'Throat radius (km)'),(ax[1],b,'Quality subset')]:
        pos=np.arange(len(x))
        for j,(k,l,col) in enumerate(zip(GATES[2:],LABELS[2:],COLORS[2:])):
            aa.bar(pos+(j-1)*.24,100*x[k]/x.N,width=.23,color=col,label=l)
        aa.set_xticks(pos,x.label,rotation=25,ha='right',fontsize=8);aa.set_xlabel(lab);aa.set_ylabel('Ellis recovery (%)');aa.legend(frameon=False,fontsize=8);theme(aa)
    fig.suptitle('Phase 11 | Descriptive recovery by radius and CCD quality',weight='bold');fig.tight_layout();savefig(fig,'Radius_Quality_Strata')
    report=O/'Week11_Large_Scale_Calibration_Report.md'
    text=report.read_text();header='## 6a. Prespecified strata and posthoc diagnostics'
    if header in text:text=text.split(header)[0].rstrip()+'\n'
    sections=[header,'Full calibration origin strata (repeated cadences, separate from fresh transfer):',md(read(V/'truth_recovery.csv').query("cohort == 'calibration' and origin != 'all'")[['origin','truth','N','source_clusters']+GATES]),'Radius strata:',md(radius),'CCD quality strata:',md(q),'![Radius and quality](Phase11_Radius_Quality_Strata.png)','Conditional gate attrition:',md(c)]
    for fname,title in [('oracle_corruption_diagnostic.csv','Known injected visit (posthoc oracle, unavailable for real observations)'),('posthoc_smooth_comparison.csv','Exploratory smooth morphology competitor (not a new gate)')]:
        p=V/fname
        if p.exists():
            t=read(p)
            if len(t):
                cols=['source_id','cohort','trial','nominated_visit','simulated_corrupted_visits','nominated_matches_corruption','known_corruption_gain','gain_after_nominated','oracle_wide_delta','oracle_wide_initial_flag'] if fname.startswith('oracle') else ['source_id','cohort','trial','wide_ellis_chi2','chi2','smooth_minus_ellis']
                sections += [title,md(t.reindex(columns=cols))]
    scan=V/'posthoc_scan_comparison.csv'
    if scan.exists():
        t=read(scan)
        if len(t):
            sections += ['Exploratory scan-dependent competitor (timing and width searched, same toy CCD multiplier, second-harmonic G; second or third AL harmonic; in-sample fit only, selected known scan survivors, not a gate):',md(t.reindex(columns=['source_id','cohort','trial','al_harmonic','wide_ellis_chi2','chi2','scan_minus_ellis']))]
            for p in sorted(O.glob('Phase11_Scan_Diagnostic_*.png')):sections.append(f'![Known simulated scan-like survivor]({p.name})')
    for p in sorted(O.glob('Phase11_False_Flag_Case_*.png')):sections.append(f'![Posthoc known non-Ellis survivor]({p.name})')
    for p in sorted(O.glob('Phase11_Smooth_*.png')):sections.append(f'![Exploratory conventional fit, not classification]({p.name})')
    report.write_text(text+'\n\n'+'\n\n'.join(sections)+'\n')
    print('STRATA',len(radius),len(q),len(fld),len(c),flush=True)
if __name__=='__main__':main()
