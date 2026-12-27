"""Verification, descriptive plots and checkpoint report from Phase 7's actual observations."""
import json,math,hashlib,zipfile
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import beta
from phase7_catalogue import ROOT,V,D,CELLS
OUT=ROOT/'04_results'
FLAGS=['old_ellis_flag','old_robust_flag','old_final_flag','old_after_orbit','wide_ellis_flag','wide_robust_flag','wide_final_flag','wide_after_orbit']
PRODS=['epoch_photometry','epoch_astrometry']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return pd.read_csv(p,dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str})
def table(h,rs):return '| '+' | '.join(h)+' |\n| '+' | '.join(['---']*len(h))+' |\n'+'\n'.join('| '+' | '.join(map(str,r))+' |' for r in rs)+'\n'
def verify_scores(scores):
 assert scores.source_id.is_unique
 if scores.empty:
  for c in FLAGS:
   if c not in scores:scores[c]=pd.Series(dtype=bool)
  return
 for c in FLAGS:assert scores[c].isin([True,False]).all()
 for m in ['point','ellis']:assert (scores['wide_'+m+'_chi2']<=scores['old_'+m+'_chi2']+1e-7).all()
 for m in ['old','wide']:
  assert (scores[m+'_after_orbit']<=scores[m+'_final_flag']).all() and (scores[m+'_final_flag']<=scores[m+'_robust_flag']).all() and (scores[m+'_robust_flag']<=scores[m+'_ellis_flag']).all()
def verify_batch(path):
 logs=json.loads(path.read_text()) if path.exists() else [];covered={}
 for l in logs:
  if l['status']=='ok':
   assert sha(ROOT/l['file'])==l['sha256']
   for r in l['received']:
    p=ROOT/r['file'];assert sha(p)==r['sha256'];covered[(r['source_id'],l['product'])]=r
 return logs,covered
def cohort():
 s=read(D/'sample.csv');assert s.source_id.is_unique
 prior=set()
 for n in ['development','holdout','pilot']:prior|=set(read(ROOT/'01_data'/n/'sample.csv').source_id)
 prior.add('4511290951726598656')
 assert (s.previously_seen==s.source_id.isin(prior)).all()
 cat=[]
 for n in ['catalogue_manifest.json','catalogue_retry_manifest.json']:
  p=V/n
  if p.exists():cat+=json.loads(p.read_text())
 cells=[]
 for field,k,ra,dec,n,clause,prefix in CELLS:
  g=s[(s.field==field)&(s.group==k)];ok=[v for v in cat if v['status']=='ok' and v['field']==field and v['group']==k]
  if len(g):
   assert ok and len(g)==ok[-1]['n'] and sha(ROOT/ok[-1]['file'])==ok[-1]['sha256']
   assert sha(D/'catalogue'/f'{field}_{k}.csv')==ok[-1]['sha256']
   assert read(D/'catalogue'/f'{field}_{k}.csv').source_id.tolist()==g.source_id.tolist()
   assert g.random_index.is_monotonic_increasing and len(g)<=n
   rad=np.pi/180;dist=np.arccos(np.clip(np.sin(g.dec*rad)*np.sin(dec*rad)+np.cos(g.dec*rad)*np.cos(dec*rad)*np.cos((g.ra-ra)*rad),-1,1))/rad
   assert (dist<=2+1e-9).all() and g.phot_g_mean_mag.between(15,19).all() and (g.ruwe<1.4).all() and (g.astrometric_matched_transits>=45).all()
   if k=='unclassified':assert g.phot_variable_flag.isin(['VARIABLE','POSSIBLE']).all() and g.phot_variable_best_class.isna().all()
   elif k=='stable':assert (g.phot_variable_flag=='NON_VARIABLE').all()
   elif k=='eclipsing':assert (g.phot_variable_flag=='VARIABLE').all() and (g.phot_variable_best_class=='ECL').all()
   else:assert (g.phot_variable_flag=='VARIABLE').all() and g.phot_variable_best_class.notna().all() and not g.phot_variable_best_class.isin(['ECL','MICROLENSING']).any()
  cells.append(dict(field=field,group=k,target=n,selected=len(g),status=ok[-1]['status'] if ok else ', '.join(v['status'] for v in cat if v['field']==field and v['group']==k) or 'pending'))
 logs,verified=verify_batch(V/'batch_manifest.json')
 for prod in PRODS:s[prod]=s.source_id.map(lambda sid:(sid,prod) in verified)
 s['paired']=s.epoch_photometry&s.epoch_astrometry;s['eligible']=~s.previously_seen
 assert len(verified)==int(s.epoch_photometry.sum()+s.epoch_astrometry.sum())
 ing=read(V/'ingest.csv') if (V/'ingest.csv').exists() else pd.DataFrame(columns=['source_id','status'])
 sc=read(V/'scores.csv') if (V/'scores.csv').exists() else pd.DataFrame(columns=['source_id']+FLAGS)
 verify_scores(sc);assert ing.source_id.is_unique and set(sc.source_id)<=set(ing.source_id)<=set(s.loc[s.paired&s.eligible,'source_id'])
 s=s.merge(ing,on='source_id',how='left',validate='one_to_one').merge(sc,on='source_id',how='left',validate='one_to_one',suffixes=('','_score'))
 s['scored']=s.source_id.isin(sc.source_id)
 for c in FLAGS:s[c]=s[c].eq(True)
 s.to_csv(V/'prospective_audit.csv',index=False)
 return s,cells,logs,verified
def bridge():
 b=read(V/'retrospective/scores.csv');verify_scores(b)
 prior=read(ROOT/'03_validation/phase6/pilot_scores.csv');assert len(b)==len(prior)==45
 z=b.merge(prior,on='source_id',validate='one_to_one')
 for k in ['delta','point_chi2','ellis_chi2','ellis_improvement']:assert np.allclose(z['old_'+k],z[k],rtol=1e-9,atol=1e-6)
 for k in ['ellis_flag','robust_flag','final_flag']:assert (z['old_'+k]==z[k]).all()
 b=b.merge(read(ROOT/'01_data/pilot/sample.csv')[['source_id','group']],on='source_id',validate='one_to_one');return b
def followup():
 path=V/'pilot_followup';l,verified=verify_batch(path/'batch_manifest.json')
 d=read(path/'scores.csv') if (path/'scores.csv').exists() else pd.DataFrame(columns=['source_id']+FLAGS);verify_scores(d);assert set(d.source_id)<={sid for sid,prod in verified};return d,l
def plot_prospective(s,cells):
 stages=['Selected','Both epoch products','Scored','Original initial','Original final','Expanded initial','Expanded + orbit']
 keys=['selected','paired','scored','old_ellis_flag','old_final_flag','wide_ellis_flag','wide_after_orbit']
 fig,axs=plt.subplots(1,2,figsize=(12,4.7),sharey=True);colors=['#64748b','#2563eb'];x=np.arange(len(keys))
 for ax,gr in zip(axs,['controls','unclassified']):
  for j,(f,col) in enumerate(zip(['F2','F5'],colors)):
   g=s[(s.field==f)&((s.group=='unclassified') if gr=='unclassified' else (s.group!='unclassified'))];nums=[len(g)]+[int(g[k].sum()) for k in keys[1:]]
   bars=ax.bar(x+(j-.5)*.35,nums,.34,color=col,label=f)
   for b,n in zip(bars,nums):ax.text(b.get_x()+b.get_width()/2,n+.4,str(n),ha='center',fontsize=8)
  ax.set_xticks(x,stages,rotation=35,ha='right',fontsize=9);ax.set_title('Classified controls' if gr=='controls' else 'Unclassified targets',fontweight='bold');ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False);ax.legend(frameon=False)
 axs[0].set_ylabel('Distinct Gaia sources');fig.suptitle('Phase 7 | prospective sample and scoring attrition',fontweight='bold',fontsize=15);fig.tight_layout();fig.savefig(OUT/'Phase7_Prospective_Results.png',dpi=180,bbox_inches='tight');plt.close(fig)
def plot_bridge(b):
 f,ax=plt.subplots(figsize=(9,4.7));x=np.arange(4);cs=['#64748b','#0d9488']
 for j,m in enumerate(['old','wide']):
  flags=[m+'_ellis_flag',m+'_robust_flag',m+'_final_flag',m+'_after_orbit'];n=[int(b[c].sum()) for c in flags];bars=ax.bar(x+(j-.5)*.35,n,.33,color=cs[j],label='Original' if j==0 else 'Expanded')
  for k,v in zip(bars,n):ax.text(k.get_x()+k.get_width()/2,v+.15,str(v),ha='center')
 ax.set_xticks(x,['Initial','Leave-one-transit','Dip gate','Orbit check*']);ax.set_ylim(0,11);ax.set_ylabel('Flagged sources / 45');ax.legend(frameon=False);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True);ax.set_title('Retrospective Phase 6 bridge | 45 actual Gaia stars',fontweight='bold');f.text(.5,.01,'*Orbit check is auxiliary for original; expanded survivor failed subsequent quality vetting.',ha='center',fontsize=9);f.tight_layout(rect=(0,.05,1,1));f.savefig(OUT/'Phase7_Retrospective_Comparison.png',dpi=180,bbox_inches='tight');plt.close(f)
def plot_sensitivity():
 sid='4057409184527476096';p=V/'vetting'/sid;d=read(p/'quality_sensitivity.csv');s=json.loads((p/'summary.json').read_text())
 vals=[s['wide_delta']]+d.wide_delta.tolist();labs=['All selected\ntransits','Exclude zero-AGIS\ntransits','Remove strongest\n1-day visit','AGIS-used\nCCDs only'];assert len(vals)==4
 fig,ax=plt.subplots(figsize=(8.8,4.6));bars=ax.bar(np.arange(4),vals,color=['#2563eb','#dc2626','#64748b','#dc2626']);ax.axhline(15,ls='--',color='#0d9488',label='Initial Δχ² threshold (15)');ax.axhline(0,color='#64748b',lw=.7)
 for b,v in zip(bars,vals):ax.text(b.get_x()+b.get_width()/2,v+(.5 if v>=0 else -.65),f'{v:.2f}',ha='center',va='bottom' if v>=0 else 'top')
 ax.set_xticks(np.arange(4),labs);ax.set_ylim(-6,25);ax.set_ylabel('χ²(ordinary) − χ²(Ellis)');ax.legend(frameon=False);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.17);ax.set_axisbelow(True);ax.set_title('Anomaly fails post-flag quality-sensitivity checks',fontweight='bold');fig.tight_layout();fig.savefig(OUT/'Phase7_Quality_Sensitivity.png',dpi=180,bbox_inches='tight');plt.close(fig)
def upper(k,n):return 'not estimable' if not n else f'{100*beta.ppf(.95,k+1,n-k):.2f}%' if k<n else '100%'
def counts(d):return [int(d[c].sum()) for c in FLAGS]
def main():
 s,cells,logs,verified=cohort();b=bridge();f,flogs=followup();plot_prospective(s,cells);plot_bridge(b);plot_sensitivity()
 oldzip=ROOT.parent/'Ellis_Wormhole_Week6_Discovery_Pilot_Checkpoint.zip';unchanged=[]
 if oldzip.exists():
  with zipfile.ZipFile(oldzip) as z:
   for n in ['dev_fit.py','holdout_fit.py','dip_veto.py','dev_prepare.py','prepare.py','lens.py','finite_source.py','phase6_wide.py','phase6_orbit.py']:
    q=[x for x in z.namelist() if x.endswith('/02_code/'+n)];assert len(q)==1 and z.read(q[0])==(ROOT/'02_code'/n).read_bytes();unchanged.append(n)
 report='# Ellis wormhole search | Week 7 prospective transfer and anomaly investigation\n26 December 2026. **No credible Ellis wormhole has been identified.** Keep the prospectively locked original and expanded rules unchanged during the new-data test.\n\n'
 report+='## 1. New prospective multi-region catalogue and acquisition\nFixed 2-degree cones F2 (105°, −25°) and F5 (270°, −15°), equal quality cuts: G 15–19, RUWE <1.4, matched astrometric transits ≥45 and both product flags present. Top source IDs by random_index, not fit scores. 84 source target: three previously absent original-control cells (60 sources) plus 24 unclassified variable/possible-variable targets. No substitutions. Complete ranked prefixes retain identical TOP-N original results; any terminal failure is separately recorded. Previous 88-source holdout and 48-source Phase 6 catalogue remain unchanged.\n\n'
 rows=[]
 for c in cells:
  g=s[(s.field==c['field'])&(s.group==c['group'])];rows.append([c['field'],c['group'],c['target'],len(g),int(g.previously_seen.sum()),*[int(g[k].sum()) for k in ['epoch_photometry','epoch_astrometry','paired','scored']],c['status']])
 report+=table(['Field','Class','Target','Selected','Overlap','Phot','Ast','Paired','Scored','Catalogue status'],rows)
 controls=s[s.group!='unclassified'];unknown=s[s.group=='unclassified'];report+=f"\n**{len(s)} selected of 84**, with {int(s.paired.sum())} complete epoch pairs and {int(s.scored.sum())} fitted to both original and expanded pipelines. Of the {len(controls)} classified controls selected (separate original cohort expansion), {int(controls.scored.sum())} scored; of the {len(unknown)} unclassified selected, {int(unknown.scored.sum())} scored. Original 360 control plan: 88 prior + {len(controls)-int(controls.previously_seen.sum())} distinct newly selected controls = {88+len(controls)-int(controls.previously_seen.sum())} selected; 88 prior + {int(controls.scored.sum())} new complete scored controls = {88+int(controls.scored.sum())} scored, not 360. The 45-source retrospective bridge and pilot follow-up are not part of that original cohort. {len(logs)} epoch batch attempts, {sum(x['status']=='ok' for x in logs)} successful, {len(verified)} verified source-product files. Unavailable data and failed fits are not negatives.\n\n"
 report+='## 2. Frozen prospective detector comparison\nSame original 15/25 and deletion thresholds, dip gap ≥15; wider Phase 6 rule adds equal blend freedom and expanded limits to both lens families and final orbit competitor gap ≥15. Exact old-only, wide-only, and both flagged counts are measured on the same eligible sources. Primary pilot discovery gate still original (without orbit); expanded-plus-orbit is prospective control test and secondary anomaly flag for unknowns.\n\n'
 report+=table(['Group','Scored','Old initial','Old robust','Old final','Old + orbit*','Wide initial','Wide robust','Wide dip gate','Wide + orbit'],[[k,int(g.scored.sum()),*counts(g)] for k,g in [('Classified controls',controls),('Unclassified',unknown),('Total',s)]])
 report+='\n*Auxiliary comparison only.\n\n'
 report+=table(['Group','Both original final and wide + orbit','Original only','Wide only','Neither among scored'],[[k,int((g.old_final_flag&g.wide_after_orbit).sum()),int((g.old_final_flag&~g.wide_after_orbit).sum()),int((~g.old_final_flag&g.wide_after_orbit).sum()),int((g.scored&~g.old_final_flag&~g.wide_after_orbit).sum())] for k,g in [('Controls',controls),('Unclassified',unknown)]])
 report+=f"\nAmong scored classified controls, original final flag fraction {int(controls.old_final_flag.sum())}/{int(controls.scored.sum())}; wide+orbit {int(controls.wide_after_orbit.sum())}/{int(controls.scored.sum())}. Conditional hypothetical i.i.d. one-sided 95% exact upper bounds {upper(int(controls.old_final_flag.sum()),int(controls.scored.sum()))} and {upper(int(controls.wide_after_orbit.sum()),int(controls.scored.sum()))}, respectively; not survey-level rates. Controls are catalogue-labelled likely conventional objects, not proven negatives. The sample is small and selected/nonrepresentative.\n"
 if int(s.scored.sum()):
  g=s[s.scored].sort_values('wide_delta',ascending=False).head(10)
  report+='\nTop expanded preference (actual new data, not necessarily final flags):\n\n'+table(['Source ID','Field','Class','Matched transits','Old Δχ²','Wide Δχ²','Original final','Wide + orbit'],[[r.source_id,r.field,r.group,int(r.matched_transits_score),f'{r.old_delta:.2f}',f'{r.wide_delta:.2f}',r.old_final_flag,r.wide_after_orbit] for r in g.itertuples(index=False)])
 report+='\n## 3. Retrospective bridge: previous 45 Gaia sources\nDistinct from prospective evaluation. Exact original 45 scores reproduced at numerical tolerance 1e-6, same classifications and gates. Expanded model applied without changes.\n\n'
 report+=table(['Group','N','Original initial','Original robust','Original final','Original + orbit','Expanded initial','Expanded robust','Expanded dip gate','Expanded + orbit'],[[k,len(g),*counts(g)] for k,g in b.groupby('group')])
 report+='\nOne previously rejected variable source 4057409184527476096 passes the expanded frozen four-stage rule (it was never a new independent validation object). This triggered post-hoc quality investigation, not a claim.\n\n'
 r=b[b.source_id=='4057409184527476096'].iloc[0];q=json.loads((V/'vetting'/r.source_id/'summary.json').read_text());sens=read(V/'vetting'/r.source_id/'quality_sensitivity.csv')
 report+=table(['Gate','Original','Expanded'],[['Initial ordinary-vs-Ellis Δχ²',f'{r.old_delta:.3f}',f'{r.wide_delta:.3f}'],['Delete-one Δχ²',f'{r.old_refit_delta:.3f}',f'{r.wide_refit_delta:.3f}'],['Delete-one improvement vs null',f'{r.old_refit_improvement:.3f}',f'{r.wide_refit_improvement:.3f}'],['Dip Δχ²',f'{r.old_dip_minus_ellis:.3f} (auxiliary)',f'{r.wide_dip_minus_ellis:.3f}'],['Orbit Δχ²',f'{r.old_orbit_gap:.3f} (auxiliary)',f'{r.wide_orbit_gap:.3f}'],['Joint χ²',f'{r.old_ellis_chi2:.3f}',f'{r.wide_ellis_chi2:.3f}']])
 report+=f"\nWide fitted duration {r.wide_ellis_tE:.2f} days, angular scale {r.wide_ellis_thetaE:.2f} mas, relative parallax near zero, source fraction near 1, and nonlinear parameter at bound. Ordinary competitor uses duration 5 days and angular scale 40 mas at bounds. Joint fit χ² {r.wide_ellis_chi2:.2f} across 2×59 matched observations is very poor in absolute terms under these adopted errors. Large score gaps alone are not adequate.\n\n"
 report+=f"Most discriminating transit {q['top_transit']}: {q['top_n_agis']}/{q['top_n_selected']} selected CCDs used by Gaia AGIS. Observed residual {q['top_residual_mas']:.3f} mas vs {q['closest_residual_mas']:.3f} mas in next closest transit {q['closest_transit']}, separated by {q['closest_time_gap_hours']:.3f} hours and scan-angle difference {q['closest_scan_angle_diff_deg']:.3f}°. Observed discontinuity {q['observed_jump_mas']:.3f} mas compared with {q['fit_jump_same_agis_baseline_mas']:.4f} mas for the fitted Ellis predictions on the same AGIS baseline ({q['fit_jump_mas']:.4f} mas when evaluating difference of fitted lens residual relative to fitted null). Nominal difference {q['nominal_difference_sigma']:.1f} times the quadrature adopted errors, not calibrated Gaussian significance. Three selected transits have no AGIS-used CCDs; two have extreme residuals. Colour BP−RP at decisive transit {q['top_bp_rp']:.3f} vs median {q['median_bp_rp']:.3f}; colour changes could reflect variability/blending or data quality. Gaia's exclusion flag by itself does not establish artefact (true lensing could also be excluded), but paired close-in-time observations at almost identical scan angle contradict the smooth fitted lens waveform.\n\n"
 report+=table(['Post-hoc quality variation','Matched transits','Wide Δχ²','Wide improvement vs null','Wide initial','Wide + orbit'],[[r.variant,r.n,f'{r.wide_delta:.3f}',f'{r.wide_improvement:.3f}',r.wide_initial,r.wide_after_orbit] for r in sens.itertuples(index=False)])
 report+='\n**Verdict: reject this anomaly as a credible Ellis candidate.** The preference disappears when fully Gaia-rejected transits are excluded or CCDs not used by AGIS are discarded. Removing the complete strongest 1-day visit also drops below the initial gap. These are source-specific retrospective diagnostics, not a new threshold or prospectively validated veto. Retain the original frozen expanded flag in score table.\n'
 x=V/'vetting'/r.source_id/'external' if hasattr(r,'source_id') else V/'vetting'/'4057409184527476096'/'external'
 if (x/'manifest.json').exists():
  ext=json.loads((x/'manifest.json').read_text());report+='\nExternal queries (failed request ≠ no crossmatch):\n\n'+table(['Service','Status','Rows/error'],[[j['label'],j['status'],j.get('n',j.get('error',''))] for j in ext])
  for j in ext:
   if j['status']=='ok':assert sha(ROOT/j['file'])==j['sha256']
  if (x/'gaia_neighbours.csv').exists():
   n=read(x/'gaia_neighbours.csv');n=n[n.source_id!='4057409184527476096'];report+=f"\nGaia catalogue cone returned {len(n)} other resolved sources within 10 arcsec, closest {n.separation_arcsec.min():.3f} arcsec. This alone does not establish blending with the target. No independent OGLE or SIMBAD identification established.<br>\n".replace('<br>','')
 report+=f"\n## 4. Phase 6 missing-product follow-up\nSeparate follow-up of three previously selected stable controls. {len(f)} scored from the {sum(len(l['received']) for l in flogs)} returned astrometry products. These are not new Phase 7 controls. {'No conclusion for unreturned or unscored objects.' if len(f)<3 else 'All three previous missing objects were analysed in separate follow-up.'}\n"
 if len(f):report+=table(['Source ID','Original final','Expanded + orbit'],[[r.source_id,r.old_final_flag,r.wide_after_orbit] for r in f.itertuples(index=False)])
 report+='\n## 5. Prospective survivor vetting\n'
 for r in s[s.old_final_flag|s.wide_after_orbit].itertuples(index=False):
  path=V/'vetting'/r.source_id/'quality_sensitivity.csv';report+=f'- {r.source_id} ({r.field}/{r.group}): original final={r.old_final_flag}; expanded+orbit={r.wide_after_orbit}. '+('Post-hoc quality diagnostics saved; inspect before any interpretation.' if path.exists() else 'Quality checks still pending; not a discovery.')+'\n'
 if not (s.old_final_flag|s.wide_after_orbit).any():report+='No frozen-rule survivors among the actually scored new prospective objects. No conclusion for missing observations.\n'
 qrows=[];crows=[]
 for r in s.loc[s.old_final_flag|s.wide_after_orbit].itertuples(index=False):
  sid=r.source_id;path=V/'vetting'/sid
  ev=read(V/'evidence'/f'{sid}_wide_evidence.csv');gd=float((ev.g_p-ev.g_e).sum());ad=float((ev.al_p-ev.al_e).sum())
  qrows.append([sid,r.phot_variable_best_class if pd.notna(r.phot_variable_best_class) else 'unclassified',f'{gd:.2f}',f'{ad:.2f}',f'{r.wide_ellis_chi2:.2f}',r.old_final_flag,r.wide_after_orbit])
  if (path/'conventional_models.csv').exists():
   cm=read(path/'conventional_models.csv');con=cm[~cm.model.str.startswith('wide')].sort_values('approx_bic').iloc[0];ell=cm[cm.model=='wide_ellis'].iloc[0];crows.append([sid,con.model,f'{con.chi2_joint:.2f}',f'{ell.chi2_joint:.2f}',f'{con.approx_bic:.2f}',f'{ell.approx_bic:.2f}'])
 if qrows:report+='\nSeparate channel contributions to the expanded-fit comparison (these sum to joint Δχ²):\n\n'+table(['Source ID','Catalogue class','Photometry Δχ²','Astrometry Δχ²','Expanded Ellis joint χ²','Original final','Expanded + orbit'],qrows)
 if crows:report+='\nExploratory conventional photometric-variability alternatives (constant astrometry with a smooth spline or harmonic flux model):\n\n'+table(['Source ID','Best descriptive conventional model','Conventional χ²','Ellis χ²','Approx. BIC conventional','Approx. BIC Ellis'],crows)+'\nThese additional models were considered after flags appeared. Their BIC-like metric is descriptive only; the frequency/knot search, sparse time coverage, non-Gaussian data errors and boundary effects are not fully calibrated. A flexible spline is not a physical identification or prediction of unobserved epochs. The flagged classified controls have conventional catalogue classes; both the classified and unclassified flagged sources have apparent lensing readily matched or surpassed by a non-lensing variability description. The SOLARLIKE control 4145257900196643072 has 295.34 of 295.62 joint Δχ² from photometry, with only 0.28 from astrometry, despite passing the original and expanded gates and all source-specific AGIS sensitivity variants. Its fit is poor in absolute terms. The LPV 4145491821294935168 fails the expanded deletion test and is sensitive to CCD selection; it also has a much better conventional spline by descriptive BIC. Neither is a credible Ellis candidate; do not count them as confirmed negative astrophysical classes, but count their pipeline flags on labelled controls. Need independent astrometric support, channel-specific evidence and conventional broad variability alternatives prospectively validated before adoption.\n'
 # Explain the two prospectively selected unknowns separately, without assigning an astrophysical class.
 if {'2920640948841313024','4145945777814459264'}<=set(s.loc[s.wide_after_orbit,'source_id']):
  report+='\n**Unclassified F2 2920640948841313024:** all 104.51 joint Δχ² comes from photometry; both models fit angular astrometric scale exactly zero. Expanded χ² 1612.48 across 234 matched channel observations is poor; descriptive non-lensing spline χ² 1162.57, BIC-like 1315.32 vs 1683.40 Ellis. No independent astrometric support.\n\n**Unclassified F5 4145945777814459264:** passes both original and expanded rules but G contributes 151.65 of 157.33 preference, AL only 5.69. Expanded χ² 777.92 across 110 observations. The strongest complete 1-day visit exclusion gives wide Δχ² −201.54, despite passing leave-one-transit deletion. AGIS-only still flags it, so this is not the same failure mechanism as the first retrospective anomaly; a selected Gaia-rejected CCD has substantial leverage in an outlying AL transit. Non-lensing spline χ² 409.36, BIC-like 536.28 vs 839.03 Ellis; even flexible 3-harmonic plus null AL has smaller joint χ² than Ellis. These are exploratory conventional descriptions, not identifications. Neither unclassified object merits a wormhole-candidate claim.\n'
 ep=V/'vetting'/'asassn_manifest.json'
 if ep.exists():
  ex=json.loads(ep.read_text());report+='\nIndependent positional ASAS-SN catalogue query (VizieR II/366/catv2021, 5 arcsec; no proper-motion epoch adjustment and no light-curve retrieval):\n\n'+table(['Gaia source ID','Result'],[[x['source_id'],x['status']+' '+x.get('error','')] for x in ex])+'\nNo independent positional counterpart was established. HTTP errors are not evidence of absence. Catalogue reference: https://vizier.cds.unistra.fr/viz-bin/w/VizieR-3?-source=II%2F366.\n'


 report+=f"\n## 6. Verification and decisions\n- {len(unchanged)} frozen source files byte-identical to Week 6 checkpoint ({', '.join(unchanged)}). Nested objective and gate monotonicity verified for all completed fits, plus original 45 exact bridge reproduction. All successful raw batch file hashes and split-source product hashes verified. New catalogue IDs and selection/order verified.\n- Retain original detector for primary search. Expanded model can recover additional spurious anomalies, as the real retrospective flag shows. Do not equate zero control flags with survey readiness; do not use repeated observations as independent controls.\n- Next: predeclare AGIS/visit-coherence and absolute-fit diagnostics on a new independent sample, test sensitivity with injections explicitly preserving realistic Gaia rejection/quality patterns; compare with and without quality cuts to avoid rejecting genuine unusual lenses. Obtain independent light curves and image-level evidence for plausible survivors. Continue exact frozen original catalogue cells when the archive is available.\n\n## Data provenance\nESA Gaia DR4 epoch photometry and astrometry: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html and https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html (used_by_agis_al denotes inclusion in the final AGIS source update). Archive DataLink documentation: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html . Gaia@AIP alternate Data Delivery documented scripted workflow requires API token: https://gaia.aip.de/files/cms/services/data-delivery-service/ ; no token available, not used. This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). All selection, fit and catalogue request manifests retained.\n"
 (OUT/'Week7_Prospective_Transfer_Report.md').write_text(report);print('VERIFIED',len(s),'new selected',int(s.scored.sum()),'scored',len(b),'retrospective',len(f),'follow-up')
if __name__=='__main__':main()
