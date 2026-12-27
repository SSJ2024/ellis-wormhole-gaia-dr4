"""Summarize completed Phase 5 without pooling old controls or correlated benchmark runs."""
from pathlib import Path
import hashlib,json,math
import numpy as np,pandas as pd
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from dev_fit import ROOT
V=ROOT/'03_validation/phase5';D=ROOT/'01_data/holdout';O=ROOT/'04_results'
g=pd.read_csv(V/'injection_scores.csv',dtype={'source_id':str});draw=pd.read_csv(V/'draws.csv',dtype={'source_id':str})
p=pd.read_csv(V/'distance_anchored/parallax_audit.csv',dtype={'source_id':str});a=pd.read_csv(V/'distance_anchored/scores.csv',dtype={'source_id':str})
sample=pd.read_csv(D/'sample.csv',dtype={'source_id':str});prior=pd.read_csv(V/'prior_88.csv',dtype={'source_id':str});co=pd.read_csv(V/'cohort.csv',dtype={'source_id':str});ing=pd.read_csv(ROOT/'03_validation/holdout/ingest.csv',dtype={'source_id':str});h=pd.read_csv(ROOT/'03_validation/holdout/scores.csv',dtype={'source_id':str})
# All draws and paired scores must be complete with unique IDs.
assert len(draw)==120 and draw.source_id.nunique()==30 and len(g)==240 and not g.duplicated(['source_id','log10_radius_lower','truth']).any()
assert len(p)==30 and len(a)==4*int(p.eligible.sum()) and not a.duplicated(['source_id','log10_radius_lower','truth']).any()
assert set(sample.source_id)==set(prior.source_id)|set(co.source_id) and len(sample)==len(prior)+len(co)
baseline=h[(h['mode']=='joint')&h.source_id.isin(co.source_id)].copy()
dip=pd.read_csv(ROOT/'03_validation/holdout/observed_dip_veto.csv',dtype={'source_id':str})
baseline=baseline.merge(dip[['source_id','passes_dip_veto']],on='source_id',how='left',validate='one_to_one')
baseline['final_evaluated']=(~baseline.robust_flag)|baseline.passes_dip_veto.notna()
baseline['final_flag']=baseline.robust_flag&baseline.passes_dip_veto.eq(True)
baseline.to_csv(V/'prospective_scores.csv',index=False)
from holdout_retrieve import FIELDS,CLASSES
cc=[]
for field,*_ in FIELDS:
 for cl,n,*_ in CLASSES:
  pre=prior[(prior.field==field)&(prior['class']==cl)];cur=co[(co.field==field)&(co['class']==cl)];s=baseline[baseline.source_id.isin(cur.source_id)]
  both=sum(all((D/'raw'/sid/(product+'.csv')).exists() for product in ['epoch_photometry','epoch_astrometry']) for sid in cur.source_id)
  cat=(D/'catalogue'/f'{field}_{cl}.csv').exists()
  cc.append(dict(field=field,control_class=cl,target=n,prior_selected=len(pre),new_catalogue_selected=len(cur),catalogue_status='available' if cat else 'unavailable',new_complete_products=both,new_joint_scored=len(s),new_initial_flags=int(s.ellis_flag.sum()),new_robust_flags=int(s.robust_flag.sum()),new_final_evaluated=int(s.final_evaluated.sum()),new_final_flags=int(s.final_flag.sum())))
ctrl=pd.DataFrame(cc);ctrl.to_csv(V/'control_attrition.csv',index=False)
def ci(k,n):
 return (0 if k==0 else float(beta.ppf(.025,k,n-k+1)),1 if k==n else float(beta.ppf(.975,k+1,n-k)))
def tbl(d,columns):
 ss=['| '+' | '.join(columns)+' |','| '+' | '.join(['---']*len(columns))+' |']
 for row in d: ss.append('| '+' | '.join(str(v) for v in row)+' |')
 return '\n'.join(ss)
def summary(df):
 out=[]
 for (k,truth),s in df.groupby(['log10_radius_lower','truth']):
  lo,hi=ci(int(s.final_flag.sum()),len(s))
  out.append(dict(log10_radius_lower=k,truth=truth,n=len(s),inside_bounds=int(s.inside_search_scale_bounds.sum()),initial=int(s.ellis_flag.sum()),robust=int(s.robust_flag.sum()),final=int(s.final_flag.sum()),final_rate=float(s.final_flag.mean()),exact_95_lower=lo,exact_95_upper=hi))
 return pd.DataFrame(out)
s=summary(g);s.to_csv(V/'population_summary.csv',index=False)
sa=summary(a);sa.to_csv(V/'distance_anchored/summary.csv',index=False)
# Cluster bootstrap draws one star with all four correlated configurations.
rng=np.random.default_rng(526261226);boot=[]
for truth in ['ellis','point']:
 z=g[g.truth==truth].pivot(index='source_id',columns='log10_radius_lower',values='final_flag').to_numpy(dtype=float)
 vals=z[rng.integers(0,len(z),size=(20000,len(z)))].mean(axis=(1,2))
 boot.append(dict(truth=truth,pooled_rate=z.mean(),source_cluster_bootstrap_95_lower=np.quantile(vals,.025),source_cluster_bootstrap_95_upper=np.quantile(vals,.975),n_sources=len(z),n_events=z.size))
pd.DataFrame(boot).to_csv(V/'cluster_bootstrap.csv',index=False)
# Probability-of-zero calibration, never reported as a population false alarm bound.
sizes=[58,88,120,360,1000,3000,10000,100000,1000000,3000000]
sample_sizes=pd.DataFrame([dict(zero_failure_trials=n,upper95_one_sided=-math.expm1(math.log(.05)/n)) for n in sizes])
sample_sizes.to_csv(V/'zero_failure_bounds.csv',index=False)
targets=[.01,.001,.0001,.00001,.000001]
req=pd.DataFrame([dict(target_upper_rate=t,required_zero_failure_n=math.ceil(math.log(.05)/math.log1p(-t))) for t in targets]);req.to_csv(V/'zero_failure_requirements.csv',index=False)
m=g.merge(a,on=['source_id','log10_radius_lower','truth'],suffixes=('_generic','_anchored'),validate='one_to_one')
m.to_csv(V/'distance_anchored/paired_comparison.csv',index=False)
comp=[]
for (k,truth),q in m.groupby(['log10_radius_lower','truth']):
 comp.append(dict(log10_radius_lower=k,truth=truth,n=len(q),generic_in_bounds=int(q.inside_search_scale_bounds_generic.sum()),anchored_in_bounds=int(q.inside_search_scale_bounds_anchored.sum()),generic_final=int(q.final_flag_generic.sum()),anchored_final=int(q.final_flag_anchored.sum()),lost=int((q.final_flag_generic&~q.final_flag_anchored).sum()),gained=int((~q.final_flag_generic&q.final_flag_anchored).sum())))
comp=pd.DataFrame(comp);comp.to_csv(V/'distance_anchored/paired_summary.csv',index=False)
e=g[g.truth=='ellis'].copy();r=e[e.final_flag].copy()
r['abs_t0_error_over_tE']=(r.ellis_t0-r.true_t0).abs()/r.true_tE
for k in ['tE','thetaE','piE']:
 r[k+'_ratio']=r['ellis_'+k]/r['true_'+k]
r.to_csv(V/'recovered_parameter_errors.csv',index=False)
e['short']=e.true_tE<10;e['long']=e.true_tE>500;e['high_parallax']=e.true_piE>1;e['large_theta']=e.true_thetaE>20
bounds=e.groupby('log10_radius_lower')[['short','long','high_parallax','large_theta']].sum();bounds.to_csv(V/'bound_causes.csv')
labels={3:'1k–10k',4:'10k–100k',5:'100k–1M',6:'1M–10M'}
elig=p[p.eligible];frac=lambda n,d:f'{n}/{d} ({100*n/d:.1f}%)'
# Report text
lines=['# Ellis wormhole | Phase 5 search calibration checkpoint','26 December 2026. All primary 240 paired injections and the additional 64 distance-anchored injections completed. No blind survey search; new control data were not retrievable. Frozen detector unchanged.','## 1. Expanded real controls: archive blockage',
f'Original 360-control target; {len(prior)} preselected sources in Phase 4; {len(co)} new catalogue selections, {int(ctrl.new_complete_products.sum())} complete new product pairs and {len(baseline)} new fits. Current catalogue total {len(sample)}. Five of 18 field/class catalogue cells were previously available; the 13 absent cells were attempted with both original joined and equivalent ranked-prefix requests. See raw queries and failure logs. The official Gaia@AIP alternate TAP test of F3 stable and GSP-Phot properties also failed (HTTP 503). No missing values were substituted, and the 58 prospective controls from Phase 4 remain the most recent independent evidence. A missing query is not an empty field. The 360 target is a nominal target: the two earlier ECL cells returned 14 each rather than 15.',
tbl([[r.field,r.control_class,r.target,r.prior_selected,r.catalogue_status,r.new_catalogue_selected,r.new_complete_products,r.new_joint_scored] for r in ctrl.itertuples()],['Field','Class','Target','Previous','Catalogue','New selected','New pairs','New scored']),
'## 2. Primary paired physical injections',
'All 30 already-observed F1 stable controls were selected by catalogue class without conditioning on scores. Four random physical radius strata, one independent draw in each stratum per source; 120 Ellis and 120 ordinary-lens events with identical geometry and noise per pair. Priors are given in PROTOCOL.md; their purpose is a benchmark across plausible scales, not a Galactic event-rate prediction. Source and lens distances, transverse speed, stellar size, blending, impact, orientation, event centre and annual parallax were varied. Uniform-disk lens profiles and co-centred flux-weighted dilution were injected into actual Gaia epoch residuals. The original point-source fitter and three-stage thresholds were unchanged. Includes the 54 of 120 Ellis draws outside at least one fitter-scale bound; this is an important part of the measured inefficiency.',
tbl([[labels[q.log10_radius_lower],q.truth,q.n,q.inside_bounds,q.initial,q.robust,q.final,f'{100*q.final_rate:.1f}% [{100*q.exact_95_lower:.1f}, {100*q.exact_95_upper:.1f}]'] for q in s.itertuples()],['Throat scenario km','Truth','N','In bounds','Initial','Robust','Final','Final % (exact 95% CI)']),
f'Overall Ellis flags: {int(e.ellis_flag.sum())}/120 initial, {int(e.robust_flag.sum())}/120 robust, {int(e.final_flag.sum())}/120 final. Of these, {int((e.final_flag&e.inside_search_scale_bounds).sum())}/66 in-bound and {int((e.final_flag&~e.inside_search_scale_bounds).sum())}/54 outside-bound. Ordinary-lens flags: {int(g[g.truth=="point"].ellis_flag.sum())}/120 initial, {int(g[g.truth=="point"].robust_flag.sum())}/120 robust, {int(g[g.truth=="point"].final_flag.sum())}/120 final. All ordinary lenses are artificial paired controls, not independent Galactic lens events.',
f'Pooled descriptive Ellis recovery {100*boot[0]["pooled_rate"]:.1f}%; percentile source-cluster bootstrap 95% interval {100*boot[0]["source_cluster_bootstrap_95_lower"]:.1f}–{100*boot[0]["source_cluster_bootstrap_95_upper"]:.1f}%. The ordinary-lens bootstrap is degenerate at zero because all 30 source clusters had zero surviving ordinary flags; it does not establish a zero rate. Per-stratum intervals are binomial conditional descriptions of these benchmark draws; all share one sky field.',
'Cause of prior-draw mismatch with frozen fit bounds (overlap possible):',
tbl([[labels[k],*map(int,row)] for k,row in bounds.iterrows()],['Throat km','tE<10 d','tE>500 d','piE>1','thetaE>20 mas']),
f'Among the {len(r)} surviving Ellis simulated flags, {int((r.abs_t0_error_over_tE<.3).sum())} have |time error| <0.3 true tE, {int(r.tE_ratio.between(.5,2).sum())} duration within factor two, {int(r.thetaE_ratio.between(.5,2).sum())} angular scale within factor two, and only {int(r.piE_ratio.between(.5,2).sum())} parallax within factor two. {int(r.ellis_at_bound.sum())} fit at a nonlinear bound. These are diagnostics, not a calibrated parameter posterior. Source blending mismatch and sparse sampling impede physical radius estimation even for flagged events.',
'## 3. Source-distance reality check (separate, exploratory)',
'The ap_xp query to retrieve Gaia GSP-Phot inferred distances and stellar radii failed at ESA and AIP. Instead, fit the ordinary five-parameter astrometric baseline using our stored epoch astrometry and the existing 0.15 mas floor. Positive parallax at SNR >=5 (variance inflated by max(1,reduced chi-square)) defines the subset; no Gaia zero-point adjustment or correlated error modelling. The original benchmark used illustrative synthetic distances. This alternative replaces only the source distance by inverse reconstructed parallax and retained the lens distance fraction and remaining draws. It still uses synthetic stellar radius and blend priors, not measured radii.',
f'{len(elig)} of 30 sources had positive parallax SNR >=5. Approximate distances {elig.inverse_parallax_distance_kpc.min():.3f}–{elig.inverse_parallax_distance_kpc.max():.3f} kpc, median {elig.inverse_parallax_distance_kpc.median():.3f} kpc. Median absolute difference in the transit and CCD AGIS-reconstructed parallaxes for this subset {elig.parallax_difference_mas.abs().median():.4f} mas. This agreement is methodological, not independent external validation. Generic simulated median distance on the same paired subset {m.source_distance_kpc_generic.median():.3f} kpc; using actual epoch-fit parallaxes is important.',
tbl([[labels[q.log10_radius_lower],q.truth,q.n,q.generic_in_bounds,q.anchored_in_bounds,q.generic_final,q.anchored_final,q.lost,q.gained] for q in comp.itertuples()],['Throat km','Truth','N','Generic in bounds','Anchored in bounds','Generic final','Anchored final','Lost','Gained']),
'Only the same 16 eligible stellar cadences and two prespecified central radius bins are compared. The other 14 stars cannot support a simple inverse-parallax estimate under our criterion. The anchored sample is biased to closer/parallax-measurable stars. No claim of statistically different detection rates. Neither scenario is a population calibration; enlarged representative multi-field data are required.',
'## 4. False-alarm scale and readiness',
'With zero failures in N independent identically distributed trials, the exact one-sided 95% upper bound is 1 - 0.05^(1/N). In reality, catalogue class enrichment, field clustering, reused source residuals and simulation misspecification mean that this is an illustrative sample-size calculation, NOT a survey-wide confidence statement.',
tbl([[int(q.zero_failure_trials),f'{100*q.upper95_one_sided:.6f}%'] for q in sample_sizes.itertuples()],['Independent zero-failure trials (hypothetical)','95% upper per-trial rate']),
tbl([[f'{100*q.target_upper_rate:g}%',int(q.required_zero_failure_n)] for q in req.itertuples()],['Desired upper rate','Minimum independent zero-failure controls']),
'Even 360 independent zero-failure controls would only bound the per-source false-flag fraction to about 0.829%. For a search of a million sources that would be compatible with thousands of false flags in expectation. Conversely, 0/58 prospective real controls is insufficient to infer a very small false rate. Do not combine old exploratory controls or paired simulations as i.i.d. real controls. Candidate vetting must be staged, incorporate conventional lensing and variable/blend/orbit/systematics alternatives, use independent matched-control sampling, and calibrate the multiple-source search/selection function. No search of actual unknown candidates in this checkpoint.',
'**Decision:** the physical benchmark demonstrates a useful but incomplete response around 10^5–10^6 km under the chosen priors. The detector is not ready for a large blind search. Complete real controls using the existing selection when archives return, obtain source-specific Gaia properties and credible Galactic priors, then test a predeclared limited pilot with separate validation controls. The near-source result indicates fitter bounds and parameter-recovery quality should be reviewed on fresh development simulations; any altered detector needs entirely new prospective validation.',
'## References and data provenance',
'Abe (2010), ApJ 725,787, doi:10.1088/0004-637X/725/1/787; Toki et al. (2011), ApJ 740,121, doi:10.1088/0004-637X/740/2/121; Tsukamoto & Gong (2018), PRD 97,084051, doi:10.1103/PhysRevD.97.084051. The finite-source and event-rate theoretical ideas are published, not new discoveries. Gaia DR4 data model: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_xp.html and https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html . Gaia@AIP DR4 access: https://gaia.aip.de/cms/data/gdr4/ . All input epoch Gaia data previously retrieved from ESA DPAC; no new data claim from failed services.']
(O/'Week5_Search_Calibration_Report.md').write_text('\n\n'.join(lines)+'\n')
# Publication-style figures
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.right':False,'axes.spines.top':False,'axes.labelcolor':'#263f52','axes.titlecolor':'#18354a','xtick.color':'#263f52','ytick.color':'#263f52','figure.facecolor':'white','axes.facecolor':'white','savefig.dpi':170})
navy='#193d56';teal='#12858c';brown='#b76b42';blue='#709bb6';grey='#b3bac1'
def top(fig,title,sub):
 fig.text(.065,.96,title,fontsize=21,weight='bold',color='#16364b',va='top');fig.text(.065,.898,sub,fontsize=11,color='#5b6e7c',va='top')
def axes(ax,tt):
 ax.set_title(tt,loc='left',fontweight='bold',pad=11);ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
def save(fig,name):
 fig.savefig(O/name,bbox_inches='tight',facecolor='white');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(12,5.2));fig.subplots_adjust(top=.78,wspace=.34,bottom=.18)
top(fig,'Ellis physical-injection recovery','30 real Gaia stable-star cadences • 120 matched event pairs • frozen three-stage detector')
x=np.arange(4);z=s[s.truth=='ellis'].sort_values('log10_radius_lower');q=s[s.truth=='point'].sort_values('log10_radius_lower')
ax=axs[0];axes(ax,'A  Detector attrition by radius')
for name,dx,col in [('initial',-.24,blue),('robust',0,navy),('final',.24,teal)]:
 vals=z[name].to_numpy();bars=ax.bar(x+dx,vals,.23,color=col,label=name.capitalize());ax.bar_label(bars,padding=2,fontsize=9)
ax.set(xticks=x,xticklabels=[labels[k] for k in [3,4,5,6]],ylim=(0,34),ylabel='Ellis simulations flagged (of 30)',xlabel='Throat radius (km)');ax.legend(frameon=False,loc='upper left',ncol=3,fontsize=9)
ax=axs[1];axes(ax,'B  Final recovery and fitter bounds')
vals=z.final_rate.to_numpy()*100;low=z.exact_95_lower.to_numpy()*100;hi=z.exact_95_upper.to_numpy()*100
ax.bar(x-.19,z.inside_bounds/30*100,.35,color=grey,label='True scales in bounds');ax.bar(x+.19,vals,.35,color=teal,label='Final recovery',yerr=[vals-low,hi-vals],capsize=3,error_kw={'ecolor':navy,'linewidth':1.4})
for i,k in enumerate(z.final):ax.text(i+.19,hi[i]+2.4,f'{k}/30',ha='center',va='bottom',fontsize=9,color=navy)
ax.set(xticks=x,xticklabels=[labels[k] for k in [3,4,5,6]],ylim=(0,115),xlabel='Throat radius (km)',ylabel='Fraction of all injections (%)');ax.legend(frameon=False,loc='upper left',fontsize=9)
fig.text(.065,.035,'Ordinary-lens controls: 0/120 final flags. Error bars are descriptive exact 95% binomial intervals; not population limits.',fontsize=10,color='#5b6e7c')
save(fig,'Phase5_Population_Recovery.png')
fig,axs=plt.subplots(1,2,figsize=(12,5.2));fig.subplots_adjust(top=.78,wspace=.32,bottom=.19)
top(fig,'Source-distance reality check','16 of 30 stars have positive epoch-fit parallax SNR ≥ 5; source radii remain assumed')
ax=axs[0];axes(ax,'A  Generic vs distance-anchored draws')
x=np.arange(len(elig));pp=elig.sort_values('inverse_parallax_distance_kpc');mid=m[m.truth=='ellis'].groupby('source_id').source_distance_kpc_generic.median().reindex(pp.source_id)
ax.scatter(x,mid,c=grey,label='Generic draw median',s=38);ax.scatter(x,pp.inverse_parallax_distance_kpc,c=teal,label='Inverse parallax',s=38)
ax.set(yscale='log',xlabel='16 eligible sources (sorted by inverse distance estimate)',ylabel='Source distance (kpc)',xticks=[],ylim=(.1,12),yticks=[.1,.2,.5,1,2,5,10],yticklabels=['0.1','0.2','0.5','1','2','5','10']);ax.legend(frameon=False,fontsize=9,loc='lower right')
ax=axs[1];axes(ax,'B  Same events at the revised distances')
q=comp[comp.truth=='ellis'];x=np.arange(2)
for col,dx,c,lab in [('generic_final',-.18,blue,'Generic distance'),('anchored_final',.18,teal,'Epoch-distance anchored')]:
 b=ax.bar(x+dx,q[col],.34,color=c,label=lab);ax.bar_label(b,padding=3,fmt='%d')
ax.set(xticks=x,xticklabels=[labels[k] for k in q.log10_radius_lower],ylim=(0,17),ylabel='Final Ellis flags (of 16)',xlabel='Throat radius (km)');ax.legend(frameon=False,loc='upper left',fontsize=9)
fig.text(.065,.035,'Subset selected by parallax precision, not signal scores. No zero-point correction; not an independent population estimate.',fontsize=10,color='#5b6e7c')
save(fig,'Phase5_Distance_Anchored.png')
fig,ax=plt.subplots(figsize=(10,5.8));fig.subplots_adjust(top=.78,bottom=.17,left=.12)
top(fig,'Zero false flags ≠ zero false-alarm risk','Hypothetical independent and identically distributed control sources, zero surviving flags')
nn=np.geomspace(30,3e6,300);ub=-np.expm1(np.log(.05)/nn)
ax.plot(nn,ub*100,color=teal,lw=2.5);ax.set(xscale='log',yscale='log',xlabel='Independent zero-failure controls',ylabel='95% upper false-flag probability (%)');ax.grid(True,which='both',alpha=.14)
for n,label,offset in [(58,'58 prospective', (12,10)),(360,'360 target',(10,9)),(2995,'2,995 → 0.1%',(12,10)),(29956,'29,956 → 0.01%',(12,9)),(2995731,'≈3M → 0.0001%',(-142,12))]:
 y=-np.expm1(np.log(.05)/n)*100;ax.scatter(n,y,color=navy,s=40,zorder=5);ax.annotate(label,(n,y),xytext=offset,textcoords='offset points',fontsize=10,color=navy)
fig.text(.065,.028,'Actual Gaia controls are class-enriched and clustered in two fields. This curve is a calibration target, not an inferred population rate.',fontsize=10,color='#5b6e7c')
save(fig,'Phase5_False_Alarm_Calibration.png')
print('REPORT',len(g),len(a),'controls new',len(co),'boot',boot)
