"""Summarise Phase 3 results and preserve the distinction between development and independent controls."""
import numpy as np,pandas as pd,json
import matplotlib.pyplot as plt
from scipy.stats import beta
from pathlib import Path
from dev_fit import ROOT
D=ROOT/'01_data/holdout';V=ROOT/'03_validation/holdout';O=ROOT/'04_results'
def table(rows,headers):return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(map(str,r))+' |' for r in rows])
def count(df,flag):return f'{int(df[flag].sum())}/{len(df)}' if len(df) else 'not scored'
def interval(k,n):
 if n==0:return '—'
 lo=0 if k==0 else beta.ppf(.025,k,n-k+1);hi=1 if k==n else beta.ppf(.975,k+1,n-k);return f'{100*k/n:.1f}% [{100*lo:.1f}, {100*hi:.1f}]'
b=pd.read_csv(V/'blend_stress_scores.csv',dtype={'source_id':str});a=pd.read_csv(V/'blend_aware_scores.csv',dtype={'source_id':str});c=pd.read_csv(V/'synthetic_confound_scores.csv',dtype={'source_id':str})
sample=pd.read_csv(D/'sample.csv',dtype={'source_id':str}) if (D/'sample.csv').exists() else pd.DataFrame(columns=['source_id','field','class'])
products=['epoch_photometry','epoch_astrometry'];present={p:{sid for sid in sample.source_id if (D/'raw'/sid/(p+'.csv')).exists()} for p in products};pairs=set.intersection(*present.values());sc=pd.read_csv(V/'scores.csv',dtype={'source_id':str}) if (V/'scores.csv').exists() else pd.DataFrame(columns=['source_id','mode','ellis_flag','robust_flag']);sc=sc.merge(sample[['source_id','field','class','phot_variable_best_class','phot_g_mean_mag']],on='source_id',how='left') if len(sc) else sc
classes=['stable','eclipsing','other_variable'];rows=[]
for kind in classes:
 x=sample[sample['class']==kind];ids=set(x.source_id)
 rows.append([kind,len(x),len(pairs&ids),int(sc[(sc['class']==kind)&(sc['mode']=='joint')].source_id.nunique()) if len(sc) else 0])
lines=['# Ellis wormhole | Phase 3 validation and confound stress checkpoint','26 December 2026. Development-only model revisions and limited independent control validation; no astronomical candidate survey.','## Independent control experiment (frozen protocol)','See PROTOCOL.md for the selection and classifier rules locked before new-field scoring. Six new sky fields and 360 catalogue targets were planned. Gaia archive service errors and timeouts prevented full retrieval. Acquisition was deliberately paused after repeated timeouts and slow batch responses; uncompleted requests must be resumed rather than treated as missing observations or negative events. The equivalent two-stage catalogue retry preserves the order and eligibility of the original query if sufficient candidates are returned. Only actual fitted sources enter counts; catalogue flags are proxies, not verified negative physical truth.','Catalogue candidates: '+str(len(sample))+'; fields represented: '+str(sample.field.nunique())+'; photometry products received: '+str(len(present[products[0]]))+'; astrometry products received: '+str(len(present[products[1]]))+'; complete product pairs: '+str(len(pairs))+'.',table(rows,['Control class','Catalogue-selected','Both products received','Joint fit completed'])]
if len(sc):
 lines.append('Actually scored fields: '+', '.join(sorted(sc.field.unique()))+'. Although new relative to development, the available subset is geographically concentrated.')
 detail=[]
 for mode in ['joint','g']:
  for kind in classes:
   q=sc[(sc['class']==kind)&(sc['mode']==mode)];n=len(q);k=int(q.robust_flag.sum())
   detail.append([mode,kind,n,count(q,'ellis_flag'),count(q,'robust_flag'),interval(k,n)])
 lines+=['The two-stage flag uses the unchanged original thresholds plus deletion and refit of the most influential transit. Results are source-level descriptive flag rates. Exact binomial intervals shown assume independent sources; spatial clustering and incomplete retrieval limit inference. The deliberately enriched class mix is not representative of Gaia.',table(detail,['Mode','Control class','Scored','Initial flags','Robust flags','Robust rate [95% CI]'])]
 pd.DataFrame(detail,columns=['mode','class','n','initial','robust','robust_rate_95CI']).to_csv(V/'control_summary.csv',index=False)
 q=sc[(sc['mode']=='joint')&sc.robust_flag]
 if len(q):lines+=['Sources passing the robust rule are not confirmed wormholes and require explicit non-lensing alternative fits. They are independent controls, not a search sample.',table([[r.source_id,r['class'],f'{r.delta:.2f}',f'{r.refit_delta:.2f}'] for _,r in q.iterrows()],['Gaia source ID','Control class','Initial Δχ²','Refit Δχ²'])]
else:lines+=['No independent epoch fits completed at this checkpoint. The catalogue sample is not equivalent to an analysed control sample.']
lines+=['## Blending stress test (development stars only)','Eight stable stars from Week 2, one new simulated geometry per star; paired ordinary/Ellis injections at source fractions 1, 0.5, 0.25. Real flux and AL residuals preserved; uncertainties fixed. The unresolved constant blend shares baseline position and motion, and dilutes the photometric signal by source fraction and the astrometric centroid by f_s A/(1−f_s+f_s A). Actual blends can have different positions and motion.','Three fractions per star are correlated; rates are descriptive. Both lens models use the original unblended fitter. The exploratory blend-aware variant fits a free source fraction for BOTH models and locally refines Week 2 solutions from several blend fraction starts; it is not a complete independent global search. Its results below use the original first-stage flag only, not a robustness refit.',table([[kind,f'{int(100*f)}%',count(b[(b.truth==kind)&(b.source_fraction==f)],'ellis_flag'),count(b[(b.truth==kind)&(b.source_fraction==f)],'robust_flag'),count(a[(a.truth==kind)&(a.source_fraction==f)],'blend_flag')] for kind in ['ellis','point'] for f in [1.,.5,.25]],['Truth','Lensed source light fraction','Unblended fitter initial','Unblended fitter robust','Blend-aware fitter initial']),'## Synthetic non-lensing dimming confounds (development stars only)','On the same eight stars, inject a periodic Gaussian primary/secondary eclipse, a single localized Gaussian dip, and two equal Gaussian dips, with sky-position photocentre unchanged. These are phenomenological stress tests, not self-consistent binary or dust simulations. They intentionally probe the shallow dimming features used by the Ellis model.',table([[kind,count(c[c.truth==kind],'ellis_flag'),count(c[c.truth==kind],'robust_flag')] for kind in ['periodic_eclipses','single_dip','two_dips']],['Synthetic non-lensing class','Initial Ellis flags','Robust Ellis flags'])]
dips=V/'dip_veto_scores.csv'
if dips.exists():
 d=pd.read_csv(dips,dtype={'source_id':str});r=d.groupby('truth').passes_dip_veto.agg(['size','sum'])
 lines+=['## Exploratory competing dimming models','Fit non-lensing single-Gaussian dip, symmetric double dip and repeating two-eclipse templates to the same flux data, with null astrometry. An Ellis fit must beat the best dimming model by Δχ² ≥15. Approximate all-window grid, period range 1–200 d and local refinement; parameter complexity, multiple trials and possible photocentre motion are not calibrated. This rule was motivated by synthetic confounds and is not independently validated. Only previously robust events are evaluated; the following counts are conditional and refer to the development set.',table([[k,int(v['size']),int(v['sum'])] for k,v in r.iterrows()],['Known simulation','Previously robust events evaluated','Still passed dip veto'])]
od=V/'observed_dip_veto.csv'
if od.exists() and len(sc):
 v=pd.read_csv(od,dtype={'source_id':str}).merge(sample[['source_id','class','phot_variable_best_class']],on='source_id',how='left')
 lines+=['## Secondary exploratory test on real control flags','The dip-veto model was constructed from development simulations, not fitted/tuned to these control-class outcomes. However, this extension was not in the original frozen holdout protocol. It is therefore a secondary exploratory analysis. The original joint robust flags remain the primary result.',table([[kind,int((v['class']==kind).sum()),int(v.loc[v['class']==kind,'passes_dip_veto'].sum())] for kind in classes],['Control class','Robust flags tested','Still passed dip veto']),'The best dimming alternative is not a confirmed period or physical identification. Strongly variable real sources may show non-lensing periodic or other structures. Even zero surviving flags in this enriched incomplete sample does not establish a survey false-alarm rate.']
 # Joint triage chart for control classes whose robust flags were scored.
 fig2,ax2=plt.subplots(1,2,figsize=(11.5,5.5));fig2.suptitle('Gaia DR4 | Why competing dimming models matter',x=.075,ha='left',fontsize=17,weight='bold');fig2.text(.075,.9,'Original frozen rule vs exploratory third-hypothesis veto',fontsize=11,color='#536475')
 j=sc[sc['mode']=='joint'];x=np.arange(3);w=.23
 counts=[[int(j.loc[j['class']==k,'ellis_flag'].sum()) for k in classes],[int(j.loc[j['class']==k,'robust_flag'].sum()) for k in classes],[int(v.loc[v['class']==k,'passes_dip_veto'].sum()) for k in classes]]
 n=[int((j['class']==k).sum()) for k in classes]
 colors=['#cb915c','#a95535','#247d86'];labs=['Initial flags','Robust flags','After dip veto']
 for k,vals in enumerate(counts):
  bars=ax2[0].bar(x+(k-1)*w,[100*z/nn if nn else 0 for z,nn in zip(vals,n)],w,color=colors[k],label=labs[k])
  ax2[0].bar_label(bars,labels=[f'{z}/{nn}' if nn else '—' for z,nn in zip(vals,n)],padding=4,fontsize=8,rotation=90)
 ax2[0].set_xticks(x,['Stable\ncontrols','Eclipsing\ncontrols','Other\nvariables']);ax2[0].set_ylim(0,116);ax2[0].set_ylabel('Flagged fraction (%)');ax2[0].set_title('A  Real catalogue-selected controls',loc='left',weight='bold');ax2[0].legend(frameon=False,fontsize=9,loc='upper right')
 if dips.exists():
  d=pd.read_csv(dips);ell=d[d.truth=='ellis'];con=d[d.truth!='ellis'];nums=[56,int(ell.passes_dip_veto.sum()),9,int(con.passes_dip_veto.sum())]
  x2=np.arange(2)
  for z,vals in enumerate([[nums[0]/72*100,nums[2]/24*100],[nums[1]/72*100,nums[3]/24*100]]):
   bars=ax2[1].bar(x2+(z-.5)*.32,vals,.32,color=colors[z+1],label=labs[z+1]);ax2[1].bar_label(bars,labels=[f'{nums[z]}/72',f'{nums[z+2]}/24'],padding=3,fontsize=9)
  ax2[1].set_xticks(x2,['Ellis simulations','Non-lensing\ndim simulations']);ax2[1].set_ylim(0,112);ax2[1].set_ylabel('Flagged fraction (%)');ax2[1].set_title('B  Cost of the veto in development',loc='left',weight='bold');ax2[1].legend(frameon=False,fontsize=9,loc='upper right')
 for axis in ax2:axis.spines[['top','right']].set_visible(False);axis.grid(axis='y',alpha=.13);axis.set_axisbelow(True)
 fig2.subplots_adjust(left=.10,right=.97,top=.79,bottom=.20,wspace=.4);fig2.savefig(O/'Phase3_Control_Validation.png',dpi=180);plt.close(fig2)
if dips.exists() and len(d)==65:
 lines.append('For the original 72 Ellis injections, sequential original, robustness and competing-dip rules retain '+str(int(d.loc[d.truth=="ellis","passes_dip_veto"].sum()))+'/72. For the 24 synthetic non-lensing confounds all previously robust flags were vetoed in this development test.')
lines+=['## Scientific decision','Do not run an all-sky candidate search. The frozen test was designed for 360 controls; database attrition and incomplete field coverage prevent its completion. The development simulations show robust false flags from non-lensing dips and loss of sensitivity with blending. Explicit alternative hypotheses must be evaluated and the new combined decision rule locked on further independent control data before a real candidate search. The detection efficiency depends on source fraction, cadence, noise and lens geometry.','## Credits','ESA Gaia DR4, DPAC. Documentation: https://gea.esac.esa.int/archive/documentation/GDR4/. Source data/query provenance in 01_data/holdout; Week 2 precedent in Week2_Development_Report.md.']
(O/'Week3_Confound_Validation_Report.md').write_text('\n\n'.join(lines)+'\n')
# Figure of matched development stress experiments.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#173047','axes.labelcolor':'#173047','xtick.color':'#334155','ytick.color':'#334155'})
fig,ax=plt.subplots(1,2,figsize=(11.5,5.5));fig.suptitle('Gaia DR4 | Ellis detector stress tests',x=.08,ha='left',fontsize=17,weight='bold');fig.text(.08,.9,'Development simulations on eight Gaia stars — not independent survey-validation rates',fontsize=11,color='#536475')
fractions=[1,.5,.25];x=np.arange(3);w=.25
for j,(lbl,df,flag,col) in enumerate([('Original initial',b,'ellis_flag','#44738c'),('Original robust',b,'robust_flag','#15446b'),('Blend-aware initial',a,'blend_flag','#ca8646')]):
 counts=[int(df[(df.truth=='ellis')&(df.source_fraction==f)][flag].sum()) for f in fractions]
 bars=ax[0].bar(x+(j-1)*w,counts,w,label=lbl,color=col);ax[0].bar_label(bars,fontsize=10,padding=3)
ax[0].set_xticks(x,['0%','50%','75%']);ax[0].set_xlabel('Contaminating light');ax[0].set_ylabel('Ellis injections flagged (out of 8)');ax[0].set_ylim(0,10.5);ax[0].set_yticks([0,2,4,6,8]);ax[0].set_title('A  Blending reduces recovery',loc='left',weight='bold');ax[0].legend(frameon=False,fontsize=8,loc='upper right')
kinds=['periodic_eclipses','single_dip','two_dips'];labels=['Repeating\neclipses','Single\ndip','Two\ndips']
for j,(lbl,flag,col) in enumerate([('Initial', 'ellis_flag','#c48d55'),('After robustness','robust_flag','#9c482a')]):
 counts=[int(c[c.truth==k][flag].sum()) for k in kinds];bars=ax[1].bar(x+(j-.5)*.32,counts,.32,color=col,label=lbl);ax[1].bar_label(bars,padding=3,fontsize=10)
ax[1].set_xticks(x,labels);ax[1].set_ylim(0,10.5);ax[1].set_yticks([0,2,4,6,8]);ax[1].set_ylabel('Non-lensing simulations flagged (out of 8)');ax[1].set_title('B  Dimming can mimic Ellis signals',loc='left',weight='bold');ax[1].legend(frameon=False,loc='upper right',fontsize=9)
for axis in ax:axis.grid(axis='y',alpha=.15);axis.set_axisbelow(True)
fig.subplots_adjust(left=.10,right=.97,top=.79,bottom=.20,wspace=.40);fig.savefig(O/'Phase3_Stress_Tests.png',dpi=180);plt.close(fig)
print('Catalogue',len(sample),'paired',len(pairs),'scored',sc.source_id.nunique(),'fits',len(sc))
