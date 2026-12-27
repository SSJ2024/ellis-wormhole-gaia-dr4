"""Reproducible aggregate report, checks and visuals for Phase8."""
import hashlib,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from phase8_detector import V,D,ROOT
O=ROOT/'04_results'
M=['old_final_flag','wide_after_orbit','quality_screened','predictive_screened']
N=['Original','Expanded + orbit','Quality-screened','Held-out prediction']
C=['#73889c','#3975b8','#319a92','#14395c']
T=['ellis','point','visit_artifact','aperiodic_blend']
L=['Ellis lens','Ordinary lens','Visit artefact','Variable blend']
def table(d):
    def fmt(x):
        if isinstance(x,(float,np.floating)):return '—' if not np.isfinite(x) else f'{x:.4g}'
        return str(x)
    return '| '+' | '.join(map(str,d.columns))+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(fmt(v) for v in row)+' |' for row in d.itertuples(index=False,name=None))
def style(ax,axis='y'):
    ax.spines[['top','right']].set_visible(False);ax.grid(axis=axis,alpha=.15);ax.set_axisbelow(True)
def bootstrap(x):
    rng=np.random.default_rng(82628);sids=sorted(x.source_id.unique());ix=rng.integers(0,len(sids),(10000,len(sids)));rows=[]
    for t in T+['non_ellis']:
        z=x[x.truth==t] if t!='non_ellis' else x[x.truth!='ellis']
        a=z.groupby('source_id')[M].mean().loc[sids].to_numpy(float);s=a[ix].mean(1)
        for i,m in enumerate(M):
            lo,hi=np.quantile(s[:,i],[.025,.975]);rows.append(dict(truth=t,method=m,rate=a[:,i].mean(),cluster_bootstrap_low=lo,cluster_bootstrap_high=hi))
        for u,v in [(1,2),(2,3),(1,3)]:
            lo,hi=np.quantile(s[:,v]-s[:,u],[.025,.975]);rows.append(dict(truth=t,method=M[v]+'_minus_'+M[u],rate=(a[:,v]-a[:,u]).mean(),cluster_bootstrap_low=lo,cluster_bootstrap_high=hi))
    return pd.DataFrame(rows)
def figures(x,real,audit):
    e=x[x.truth=='ellis'];fig,ax=plt.subplots(1,2,figsize=(12,5.5),gridspec_kw={'width_ratios':[1,1.05]})
    y=[int(e[m].sum()) for m in M];ax[0].bar(range(4),np.array(y)/len(e)*100,color=C,width=.65)
    for i,v in enumerate(y):ax[0].text(i,v/len(e)*100+1.6,f'{v}/{len(e)}\n{v/len(e):.1%}',ha='center',fontsize=10,fontweight='bold')
    ax[0].set_xticks(range(4),['Original','Expanded\n+ orbit','Quality\nscreen','Held-out\nprediction']);ax[0].set_ylim(0,48);ax[0].set_ylabel('Ellis recovery (%)');ax[0].set_title('A. Genuine simulated signals')
    xx=np.arange(3);w=.18
    for i,(m,n,c) in enumerate(zip(M,N,C)):
        z=[int(x.loc[x.truth==t,m].sum()) for t in T[1:]];ax[1].bar(xx+(i-1.5)*w,z,width=w,color=c,label=n)
        for j,v in enumerate(z):
            if v:ax[1].text(xx[j]+(i-1.5)*w,v+.09,str(v),ha='center',fontsize=9)
    ax[1].set_xticks(xx,['Ordinary lens\nn=42','Visit artefact\nn=21','Variable blend\nn=21']);ax[1].set_ylim(0,5.5);ax[1].set_ylabel('False Ellis flags');ax[1].set_title('B. Non-Ellis simulated signals');ax[1].legend(frameon=False,fontsize=8,loc='upper left')
    for a in ax:style(a)
    fig.suptitle('Phase 8 | Specificity–sensitivity trade-off',fontsize=16,fontweight='bold');fig.text(.5,.025,'126 simulations on 21 actual Gaia-star cadences; not a calibrated survey false-alarm rate.',ha='center',fontsize=10,color='#475569');fig.tight_layout(rect=(0,.07,1,.92));fig.savefig(O/'Phase8_Recovery_Tradeoff.png',dpi=170,bbox_inches='tight');plt.close(fig)
    ref=x[x.wide_after_orbit].copy();keys=[None,'channel_pass','absolute_pass','conventional_pass','quality_initial','quality_channel_pass','quality_absolute_pass','visit_pass','predictive_screened'];names=['Reference expanded + orbit','Full channel support','Full absolute fit','Conventional spline','AGIS re-fit','AGIS channel support','AGIS absolute fit','Delete whole visit','Held-out AL prediction']
    ye=[];yn=[];mask=np.ones(len(ref),dtype=bool)
    for k in keys:
        if k:mask&=ref[k].eq(True).to_numpy()
        ye.append(int((mask&ref.truth.eq('ellis')).sum()));yn.append(int((mask&~ref.truth.eq('ellis')).sum()))
    gates=pd.DataFrame(dict(gate=names,ellis=ye,non_ellis=yn));gates.to_csv(V/'cumulative_gates.csv',index=False)
    fig,ax=plt.subplots(figsize=(10,6));yy=np.arange(len(names));ax.barh(yy-.17,ye,height=.32,color='#3975b8',label='Ellis injections');ax.barh(yy+.17,yn,height=.32,color='#cc7855',label='Non-Ellis injections')
    for i,(a,b) in enumerate(zip(ye,yn)):ax.text(a+.2,i-.17,str(a),va='center',fontsize=10);ax.text(b+.2,i+.17,str(b),va='center',fontsize=10)
    ax.set_yticks(yy,names);ax.invert_yaxis();ax.set_xlim(0,17);ax.set_xlabel('Reference flags surviving each cumulative gate');ax.legend(frameon=False,loc='lower right');style(ax,'x');ax.set_title('Phase 8 | Where genuine events are lost',fontweight='bold',fontsize=15);fig.tight_layout();fig.savefig(O/'Phase8_Gate_Attrition.png',dpi=170,bbox_inches='tight');plt.close(fig)
    p=x[x.quality_screened].sort_values('predictive_null_gap');fig,ax=plt.subplots(figsize=(10,5.5));yy=np.arange(len(p));labs=[f'{s[-6:]} / {t}' for s,t in zip(p.source_id,p.trial)];cols=['#319a92' if v else '#cb7855' for v in p.predictive_screened];ax.barh(yy,p.predictive_null_gap,color=cols);ax.axvline(9,color='#334155',ls='--',label='Pass threshold = 9');ax.axvline(0,color='#aab4be',lw=.8)
    for i,v in enumerate(p.predictive_null_gap):ax.text(v+(12 if v>=0 else -12),i,f'{v:+.1f}',va='center',ha='left' if v>=0 else 'right',fontsize=9)
    ax.set_yticks(yy,labs);ax.set_xlabel('Held-out AL chi-square: null minus Ellis (positive favours Ellis)');ax.set_ylabel('Source ID suffix / radius stratum');ax.set_xlim(-800,550);ax.legend(frameon=False,loc='lower right');style(ax,'x');ax.set_title('Phase 8 | Can a fitted signal predict unseen measurements?',fontsize=14,fontweight='bold');fig.text(.5,.015,'Seven quality-screened Ellis injections. Each test fold was not used for its fit.',ha='center',fontsize=9,color='#475569');fig.tight_layout(rect=(0,.05,1,1));fig.savefig(O/'Phase8_Predictive_Validation.png',dpi=170,bbox_inches='tight');plt.close(fig)
    fig,ax=plt.subplots(figsize=(9.2,5.3));labs=['Planned\nF2 + F3','Selected','Photometry\nreceived','Astrometry\nreceived','Scored','Quality\nflags','Predictive\nflags'];vs=[45,len(audit),int(audit.has_phot.sum()),int(audit.has_ast.sum()),len(real),int(real.quality_screened.sum()),int(real.predictive_screened.sum())];ax.bar(range(7),vs,color=['#94a3b8','#3975b8','#3975b8','#3975b8','#319a92','#d29852','#d29852'],width=.65)
    for i,v in enumerate(vs):ax.text(i,v+.8,str(v),ha='center',fontweight='bold')
    ax.set_xticks(range(7),labs);ax.set_ylim(0,51);ax.set_ylabel('Gaia sources');style(ax);ax.set_title('Phase 8 | New real-sky controls',fontsize=15,fontweight='bold');fig.text(.5,.025,'F2 eclipsing cell unavailable. Missing sources are not negative controls.',ha='center',fontsize=10,color='#475569');fig.tight_layout(rect=(0,.07,1,1));fig.savefig(O/'Phase8_Prospective_Controls.png',dpi=170,bbox_inches='tight');plt.close(fig)
    return gates
def main():
    x=pd.read_csv(V/'injection_scores.csv',dtype={'source_id':str,'trial':str});r=pd.read_csv(V/'retrospective_flags.csv',dtype={'source_id':str})
    real=pd.read_csv(V/'real/scores.csv',dtype={'source_id':str});audit=pd.read_csv(V/'real/audit.csv',dtype={'source_id':str});cat=pd.read_csv(D/'sample.csv',dtype={'source_id':str})
    assert len(x)==126 and len(r)==4 and len(audit)==len(cat)==30 and cat.source_id.is_unique
    assert set(real.source_id)==set(audit[audit.scored].source_id)
    prior={'4511290951726598656'}
    for name in ['development','holdout','pilot','phase7']:prior|=set(pd.read_csv(ROOT/f'01_data/{name}/sample.csv',dtype={'source_id':str}).source_id)
    assert not set(cat.source_id)&prior
    manifest=json.loads((V/'real/batch_manifest.json').read_text());receipts=set()
    for rec in manifest:
        if rec['status']=='ok':assert hashlib.sha256((ROOT/rec['file']).read_bytes()).hexdigest()==rec['sha256']
        for z in rec['received']:
            assert hashlib.sha256((ROOT/z['file']).read_bytes()).hexdigest()==z['sha256'];receipts.add((z['source_id'],rec['product']))
    for z in audit.itertuples(index=False):
        assert z.has_phot==((z.source_id,'epoch_photometry') in receipts);assert z.has_ast==((z.source_id,'epoch_astrometry') in receipts)
    jobs=json.loads((V/'catalogue_manifest.json').read_text())
    for j in jobs:
        if j['status']=='ok':assert hashlib.sha256((ROOT/j['file']).read_bytes()).hexdigest()==j['sha256']
    bt=bootstrap(x);bt.to_csv(V/'cluster_bootstrap.csv',index=False)
    cts=pd.DataFrame([dict(truth=l,N=len(x[x.truth==t]),**{n:int(x.loc[x.truth==t,m].sum()) for m,n in zip(M,N)}) for t,l in zip(T,L)]);cts.to_csv(V/'recovery_summary.csv',index=False)
    gates=figures(x,real,audit);e=x[x.truth=='ellis'];refs=x[x.wide_after_orbit];p=x[x.quality_screened]
    strata=pd.DataFrame([dict(radius=f'10^{int(k)}–10^{int(k)+1} km',N=len(g),**{n:int(g[m].sum()) for m,n in zip(M,N)}) for k,g in e.groupby('log10_radius_lower')])
    b=bt[(bt.truth=='ellis')&bt.method.isin(M)][['method','rate','cluster_bootstrap_low','cluster_bootstrap_high']]
    pred=p[['source_id','trial','predictive_null_gap','predictive_point_gap','predictive_screened']]
    retro=r[['source_id','delta_al','al_improvement','channel_pass','absolute_pass','conventional_pass','quality_initial','visit_pass','quality_screened']]
    nr=len(real);ph=int(audit.has_phot.sum());ast=int(audit.has_ast.sum());rv=int(real.wide_after_orbit.sum());qv=int(real.quality_screened.sum());pv=int(real.predictive_screened.sum())
    v=json.loads((V/'verification.json').read_text())
    report=[
    '# Phase 8 | Quality-aware detector and held-out astrometric prediction',
    '26 December 2026. Locked protocol: 03_validation/phase8/PROTOCOL.md. This is detection-method calibration, not evidence of an Ellis wormhole. All inherited detector source files and thresholds unchanged.',
    '## Executive result',
    f'126 completed cases on 21 new Phase7 stable-star injection cadences. Original 14/42 true Ellis recovered; expanded+orbit 15/42; quality-screened 7/42; held-out prediction 4/42. The reference flagged 4/84 simulated non-Ellis cases; all four fail quality screening. Four retrospective real reference flags also fail, but motivated the design. New real control transfer: {len(cat)}/45 planned selected; {nr} scored; {rv} reference, {qv} quality, {pv} strict prediction flags. No credible candidate. Use the two stricter labels for ranking/follow-up alongside the reference, not a hard replacement or calibrated discovery statistic.',
    '## 1. Locked design',
    'Require the frozen expanded+orbit flag. Full joint model must show G improvement >=9 vs constant, AL improvement >=9 vs five-parameter null and AL ordinary-minus-Ellis delta >=5. Geometry shared by channels, so these are conditional, not independent statistical tests. Each channel chi-square per observation <=2 is a residual screen, not a p-value. Require constant or cubic fixed 100/200/400-day spline plus null AL not favoured under a rank-penalized heuristic criterion. Reaggregate selected CCDs marked as used by Gaia AGIS, refit both lens families and repeat initial, channel and absolute gates. Delete the entire strongest visit (consecutive gaps <=1 day) on that subset; require both initial fit gaps after refitting. Require >=25 matched transits on quality and deletion sets. For strict tier independently fit alternating visits, then predict AL of the other fold without using any of its observations to fit the shape or baseline. Summed held-out null-minus-Ellis >=9 and ordinary-minus-Ellis >=0. Neither tier is a calibrated significance threshold.',
    'Gaia DR4 data model defines used_by_agis_al as whether a CCD AL measurement was used in AGIS final astrometric update. It is not a truth label; our quality sensitivity preserves project floors and weights, not a full reproduction of AGIS weighting. Source: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html',
    '## 2. Fresh CCD-aware simulations',
    f'42 matched physical draws, 21 in each radius stratum; 42 finite-source Ellis plus 42 ordinary injections, and 21 single-visit flux/astrometric artefacts and 21 nonperiodic unresolved variable blends. Distances, velocities, stellar radii and blend fractions drawn from illustrative priors, not measured properties. Add finite-source signal at each selected CCD time/scan angle before weighted aggregation; leave real residuals, cadence, recorded quality flags, errors and original selected mask fixed. A real lens might change Gaia inclusion decisions: no Gaia-processing or selection-function simulation. Mean AGIS-selected CCD fraction {e.agis_ccd_fraction.mean():.1%}, quality-subset median {e.n_agis_transits.median():.0f} transits (range {e.n_agis_transits.min()}–{e.n_agis_transits.max()}).',
    table(cts),'![Recovery tradeoff](Phase8_Recovery_Tradeoff.png)',table(strata),
    f'{int(e.wide_in_bounds.sum())}/42 within expanded search parameter bounds. Within these 38 placements, 15 reference and 7 quality recoveries. Four out-of-bounds draws remain in denominators. Source-cluster bootstrap (10,000 resamples over 21 distinct cadence IDs; descriptive conditional intervals):',table(b),
    f'No simulated non-Ellis tier flags does not establish survey specificity. Even assuming 84 independent negative trials, zero flags would give a nominal one-sided 95% upper bound of {1-.05**(1/84):.2%}; our correlated simulations do not justify this as a real sky rate.',
    '## 3. Gate attrition',table(gates),'![Gate attrition](Phase8_Gate_Attrition.png)',
    'Of 15 reference Ellis flags, 8 pass full channel support; the absolute fit gate removes one more. All 15 independently pass spline, AGIS initial and whole-visit removal. Both simulated variable-blend flags fail the full channel gate, both visit artefacts fail visit removal and one fails absolute fit as well. AGIS quality check rejects the old pilot outlier, but on stable cadences the high observed AGIS retention makes this a comparatively mild lens test. Do not tune cutoffs against these results.',
    '## 4. Out-of-sample astrometric prediction',table(pred),'![Held-out AL prediction](Phase8_Predictive_Validation.png)',
    'All seven quality-tier hits had evaluable folds. Four beat both null and ordinary predictions on held-out AL. The other three beat point lens but are worse than the null, so cannot claim independent position-prediction support. Sparse cadence and parameter degeneracy can drive real signal loss. Folds share the source/systematic errors; not independent-source validation.',
    '## 5. Retrospective flags (development diagnostics only)',table(retro),
    'All four historical wide+orbit flags fail. Three have inadequate channel support, and the pilot outlier fails absolute, AGIS refit and visit tests. These previously examined examples helped motivate the rule. Phase7 original-only LPV flag never passed reference expanded+orbit and is not eligible for this nested comparison. Historical detector flags preserved.',
    '## 6. Independent prospective real-sky control transfer',
    f'F2 eclipsing TOP15 (terminal ABORTED), F3 stable TOP30 (successful complete ranked-prefix). Fixed selection disjoint from all earlier sources. Photometry {ph}/30, astrometry {ast}/30, both and fitted {nr}/30. Missing {30-nr} selected scores are attrition, not negatives. Original {int(real.old_final_flag.sum())}, expanded+orbit {rv}, quality {qv}, predictive {pv}. All scored new controls are stable-labelled, not proven non-lenses. Missing eclipsing cell prevents fresh classified-variable testing. A nested stricter rule cannot demonstrate incremental specificity on real stars that never passed the reference.',
    f'Cumulative original 360-control plan: {133+len(cat)} selected, {124+nr} scored. {len(manifest)} DataLink batch requests; {sum(z["status"]=="ok" for z in manifest)} successful; {len(receipts)} hash-verified source products. Per-source audit: 03_validation/phase8/real/audit.csv. No all-sky rate.', '![New controls](Phase8_Prospective_Controls.png)',
    '## 7. Verification and next decision',
    f'Byte-compared {len(v["frozen_code_files_equal_phase7"])} inherited code files against Week7 ZIP. Regenerated deterministic draws and cadence records; verified 126 event scores and {v["verified_injection_files"]} injection files against model calculations, flags, CCD IDs, error alignment, nested rules, score decomposition and prediction fold sums. Recorded SHA-256s. CSV resume/verification index and all-null variability-class dtype normalization only; no selection, draw, threshold or fit changes.',
    'Retain the original/expanded reference list plus two conservative evidence tiers. Strict screen has sensitivity cost and does not yet justify adoption as a sole detector. Next: independent classified-variable controls and greater quality diversity; alternative predictive fitting on sparse cadences; injection coverage and candidate ranking with false-alert calibration; external light curves and image-level checks for plausible survivors. No discovery or abundance constraint.',
    'Data provenance: public ESA Gaia DR4 epoch astrometry and photometry (Gaia DPAC); catalogue and raw product manifests preserved. This work has made use of ESA Gaia mission (https://www.cosmos.esa.int/gaia), processed by DPAC (https://www.cosmos.esa.int/web/gaia/dpac/consortium).']
    (O/'Week8_Quality_Aware_Detector_Report.md').write_text('\n\n'.join(report)+'\n')
    print('REPORT',len(x),'injected,',nr,'real controls,',len(receipts),'verified raw products')
if __name__=='__main__':main()
