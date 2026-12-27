"""Generate Phase 6 audit, report and figures solely from bundled tables and Gaia products."""
from pathlib import Path
import json,hashlib,zipfile,math
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import beta
import dev_fit as F
from phase6_orbit import Orbit
ROOT=F.ROOT; V=ROOT/'03_validation/phase6'; OUT=ROOT/'04_results'; D=ROOT/'01_data/pilot'
KEY=['source_id','trial','truth']
COLS=['old_ellis_flag','old_robust_flag','old_final_flag','old_after_orbit','wide_ellis_flag','wide_robust_flag','wide_final_flag','wide_after_orbit']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return pd.read_csv(p,dtype={'source_id':str,'trial':str,'transit_id':str,'drop_transit':str})
def mdtable(h,rows):
 return '| '+' | '.join(h)+' |\n| '+' | '.join(['---']*len(h))+' |\n'+'\n'.join('| '+' | '.join(map(str,r))+' |' for r in rows)+'\n'
def verify_stage(path,score,expected):
 d=read(path/score);o=read(path/'orbit_competitor.csv')
 assert len(d)==expected and not d.duplicated(KEY).any() and not o.duplicated(KEY).any()
 expected_orbit=set(d.loc[d.old_final_flag|d.wide_final_flag,KEY].itertuples(index=False,name=None))
 assert set(o[KEY].itertuples(index=False,name=None))==expected_orbit
 for m in ['point','ellis']:assert (d[f'wide_{m}_chi2']<=d[f'old_{m}_chi2']+1e-7).all()
 d=d.merge(o,on=KEY,how='left',validate='one_to_one')
 for c in COLS:d[c]=d[c].eq(True)
 for m in ['old','wide']:
  assert (d[f'{m}_after_orbit']<=d[f'{m}_final_flag']).all() and (d[f'{m}_final_flag']<=d[f'{m}_robust_flag']).all() and (d[f'{m}_robust_flag']<=d[f'{m}_ellis_flag']).all()
 geom=read(path/'draws.csv');nuis=read(path/'nuisance_draws.csv')
 assert not geom.duplicated(['source_id','trial']).any()
 assert len(geom)*2+len(nuis)==expected
 assert set(geom[['source_id','trial']].itertuples(index=False,name=None))==set(d[d.truth=='ellis'][['source_id','trial']].itertuples(index=False,name=None))==set(d[d.truth=='point'][['source_id','trial']].itertuples(index=False,name=None))
 assert set(nuis[KEY].itertuples(index=False,name=None))==set(d[~d.truth.isin(['point','ellis'])][KEY].itertuples(index=False,name=None))
 manifest=[]
 for r in d.itertuples(index=False):
  p=path/'injections'/f'{r.source_id}_{r.trial}_{r.truth}_phot.csv';a=path/'injections'/f'{r.source_id}_{r.trial}_{r.truth}_ast.csv'
  ph,ast=read(p),read(a)
  assert ph.transit_id.is_unique and ast.transit_id.is_unique and set(ph.transit_id)==set(ast.transit_id) and len(ph)>=25
  for fn,tab in [(p,ph),(a,ast)]:manifest.append(dict(file=str(fn.relative_to(ROOT)),sha256=sha(fn),rows=len(tab)))
 assert len(manifest)==len(list((path/'injections').glob('*.csv')))==2*expected
 (path/'injection_file_manifest.json').write_text(json.dumps(manifest,indent=2))
 return d
def pilot():
 sample=read(D/'sample.csv');assert len(sample)==48 and sample.source_id.is_unique and not sample.previously_seen.any()
 radians=np.pi/180;ra=sample.ra*radians;dec=sample.dec*radians
 angle=np.arccos(np.clip(np.sin(dec)*np.sin(-29*radians)+np.cos(dec)*np.cos(-29*radians)*np.cos(ra-266.4*radians),-1,1))/radians
 assert (angle<=1+1e-9).all() and sample.phot_g_mean_mag.between(15,18.5).all() and (sample.ruwe<1.8).all() and (sample.astrometric_matched_transits>=45).all()
 prior=set()
 for name in ['holdout','development']:prior|=set(read(ROOT/'01_data'/name/'sample.csv').source_id)
 assert not set(sample.source_id)&prior
 for grp,g in sample.groupby('group'):
  assert len(g)==24 and g.random_index.is_monotonic_increasing and g.random_index.max()<50_000_000
  cc=read(D/'catalogue'/f'{grp}.csv');assert cc.source_id.tolist()==g.source_id.tolist()
  if grp=='stable_control':assert (g.phot_variable_flag=='NON_VARIABLE').all()
  else:assert g.phot_variable_flag.isin(['VARIABLE','POSSIBLE']).all() and g.phot_variable_best_class.isna().all()
 prefix=json.loads((V/'pilot_prefix_manifest.json').read_text())
 assert len(prefix)==2 and all(x['status']=='ok' and x['n']==24 and sha(D/'catalogue'/f"{x['group']}.csv")==x['sha256'] for x in prefix)
 manifests=[]
 for name in ['pilot_batch_manifest.json','pilot_retry_manifest.json']:
  p=V/name
  if p.exists():manifests+=json.loads(p.read_text())
 checked={}
 for m in manifests:
  if m['status']=='ok':
   p=ROOT/m['file'];assert sha(p)==m['sha256']
   for rec in m['received']:
    p=ROOT/rec['file'];assert sha(p)==rec['sha256'];checked[str(p)]=rec['sha256']
 for prod in ['epoch_photometry','epoch_astrometry']:sample[prod]=sample.source_id.map(lambda x: (D/'raw'/x/f'{prod}.csv').is_file())
 sample['paired']=sample.epoch_photometry&sample.epoch_astrometry
 assert int(sample.epoch_photometry.sum()+sample.epoch_astrometry.sum())==len(checked)
 ingest=read(V/'pilot_ingest.csv');scores=read(V/'pilot_scores.csv')
 assert ingest.source_id.is_unique and scores.source_id.is_unique and set(scores.source_id)<=set(ingest.source_id)<=set(sample.loc[sample.paired,'source_id'])
 sample=sample.merge(ingest,on='source_id',how='left',validate='one_to_one').merge(scores,on='source_id',how='left',validate='one_to_one')
 sample['scored']=sample.source_id.isin(scores.source_id)
 for c in ['ellis_flag','robust_flag','final_flag']:sample[c]=sample[c].eq(True)
 assert (sample.final_flag<=sample.robust_flag).all() and (sample.robust_flag<=sample.ellis_flag).all()
 sample.to_csv(V/'pilot_audit.csv',index=False)
 return sample
def figure_sim(d,path,title):
 fig,axs=plt.subplots(1,2,figsize=(12.5,4.8),gridspec_kw={'width_ratios':[1.12,1]})
 e=d[d.truth=='ellis'];bins=sorted(e.log10_radius_lower.unique());x=np.arange(len(bins));colors=['#64748b','#2563eb','#0d9488'];labels=['Original (frozen)','Expanded','Expanded + orbit check'];cs=['old_final_flag','wide_final_flag','wide_after_orbit']
 for i,(c,label,color) in enumerate(zip(cs,labels,colors)):
  vals=[100*e.loc[e.log10_radius_lower==b,c].mean() for b in bins]
  bars=axs[0].bar(x+(i-1)*.24,vals,.23,color=color,label=label)
  for bar,b in zip(bars,bins):
   sub=e[e.log10_radius_lower==b];axs[0].text(bar.get_x()+bar.get_width()/2,bar.get_height()+1.2,f'{int(sub[c].sum())}/{len(sub)}',ha='center',fontsize=9)
 axs[0].set_xticks(x,[f'$10^{int(b)}$–$10^{int(b+1)}$' for b in bins]);axs[0].set_ylim(0,max(50,axs[0].get_ylim()[1]+5));axs[0].set_ylabel('Recovered Ellis injections (%)');axs[0].set_xlabel('Throat radius (km)')
 names={'point':'Ordinary lens','orbit':'Circular orbit','dips_jitter':'Dips + jitter','variable_blend':'Variable blend','eccentric_orbit':'Eccentric orbit','harmonic_blend':'Harmonic blend'}
 g=d[d.truth!='ellis'];kinds=list(g.truth.unique());x=np.arange(len(kinds))
 for i,(c,label,color) in enumerate(zip(cs,labels,colors)):
  vals=[int(g.loc[g.truth==k,c].sum()) for k in kinds];bars=axs[1].bar(x+(i-1)*.24,vals,.23,color=color,label=label)
  for bar,n in zip(bars,vals):axs[1].text(bar.get_x()+bar.get_width()/2,n+.06,str(n),ha='center',fontsize=9)
 axs[1].set_xticks(x,[f'{names[k]}\n(n={int((g.truth==k).sum())})' for k in kinds],fontsize=9);axs[1].set_ylabel('False flags (count)');axs[1].set_ylim(0,max(3.5,axs[1].get_ylim()[1]+.5))
 for ax in axs:ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
 h,l=axs[0].get_legend_handles_labels();fig.legend(h,l,loc='lower center',ncol=3,frameon=False);fig.suptitle(title,fontsize=15,fontweight='bold');fig.tight_layout(rect=(0,.10,1,.93));fig.savefig(path,dpi=180,bbox_inches='tight');plt.close(fig)
def figure_pilot(p):
 cols=['source_id','epoch_photometry','epoch_astrometry','paired','scored','ellis_flag','robust_flag','final_flag'];labs=['Selected','G photometry','AL astrometry','Both products','Scored','Initial flag','Robust flag','Final flag'];x=np.arange(len(cols));fig,ax=plt.subplots(figsize=(11,4.7))
 for i,(grp,label,c) in enumerate([('uncategorised_variable','Unclassified / possible variables','#2563eb'),('stable_control','Stable controls','#64748b')]):
  s=p[p.group==grp];v=[len(s)]+[int(s[k].sum()) for k in cols[1:]];bars=ax.bar(x+(i-.5)*.35,v,.34,color=c,label=label)
  for b,n in zip(bars,v):ax.text(b.get_x()+b.get_width()/2,n+.35,str(n),ha='center',fontsize=10)
 ax.set_xticks(x,labs,rotation=20,ha='right');ax.set_ylim(0,28);ax.set_ylabel('Distinct real Gaia sources');ax.set_title('Restricted field pilot | original, frozen detector',fontweight='bold');ax.legend(frameon=False);ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False);fig.tight_layout();fig.savefig(OUT/'Phase6_Pilot_Results.png',dpi=180,bbox_inches='tight');plt.close(fig)
def candidate(p):
 F.D=D;rows=[]
 for r in p[p.final_flag].itertuples(index=False):
  sid=r.source_id;s=F.Search(sid,1.,1.);o=Orbit(s).fit(s.ft,s.wa);gap=o['orbit_chi2']-r.ellis_chi2
  ph=read(V/f'pilot_{sid}_phot.csv');a=read(V/f'pilot_{sid}_ast.csv');t=read(V/f'pilot_{sid}_transit_evidence.csv')
  baseline=s.X@np.linalg.lstsq(s.Xw,s.wa/s.sw,rcond=None)[0];scale=s.fbase
  fig,ax=plt.subplots(3,1,figsize=(10,8),sharex=True)
  ax[0].errorbar(ph.g_obs_time,ph.g_flux/scale,ph.g_flux_error/scale,fmt='.',color='#334155',alpha=.8,label='Gaia G');ax[0].plot(ph.g_obs_time,ph.point_fit/scale,'.-',color='#ea580c',label='Ordinary lens');ax[0].plot(ph.g_obs_time,ph.ellis_fit/scale,'.-',color='#2563eb',label='Ellis lens');ax[0].set_ylabel('Relative G flux');ax[0].legend(frameon=False,ncol=3)
  ax[1].errorbar(a.t,a.w-baseline,a.sigma,fmt='.',color='#334155');ax[1].plot(a.t,a.point_fit-baseline,'.-',color='#ea580c');ax[1].plot(a.t,a.ellis_fit-baseline,'.-',color='#2563eb');ax[1].set_ylabel('AL minus null (mas)')
  bp=ph.bp_mag-ph.rp_mag;ax[2].scatter(ph.g_obs_time,bp,s=12,color='#0d9488');ax[2].set_ylabel('BP − RP (mag)');ax[2].set_xlabel('Gaia epoch time (days)')
  for a1 in ax:a1.spines[['top','right']].set_visible(False);a1.grid(alpha=.15)
  fig.suptitle(f'Exploratory flag | Gaia DR4 {sid}\nNot a confirmed lens or wormhole',fontweight='bold');fig.tight_layout();fig.savefig(OUT/f'Phase6_Pilot_Candidate_{sid}.png',dpi=180,bbox_inches='tight');plt.close(fig)
  rows.append(dict(source_id=sid,group=r.group,flag=r.phot_variable_flag,matched_transits=r.matched_transits,delta=r.delta,baseline_improvement=r.ellis_improvement,drop_transit=r.drop_transit,refit_delta=r.refit_delta,dip_gap=r.dip_minus_ellis,at_bound=r.ellis_at_bound,t0=r.ellis_t0,tE=r.ellis_tE,thetaE=r.ellis_thetaE,piE=r.ellis_piE,u0=r.ellis_u0,n_dip_before=r.n_dip_before,n_dip_after=r.n_dip_after,**o,orbit_gap=gap,orbit_addon_pass=gap>=15,n_colour=int(bp.notna().sum()),median_BpRp=float(bp.median()),min_BpRp=float(bp.min()),max_BpRp=float(bp.max())))
 pd.DataFrame(rows,columns=list(rows[0]) if rows else ['source_id','group','delta','orbit_gap']).to_csv(V/'pilot_candidate_dossier.csv',index=False)
 return rows
def figure_rejected(p):
 from holdout_fit import evidence
 F.D=D
 g=p[p.robust_flag&~p.final_flag].sort_values('delta',ascending=False).head(3)
 if g.empty:return
 fig,axs=plt.subplots(len(g),2,figsize=(12,3.5*len(g)),squeeze=False)
 for i,r in enumerate(g.to_dict('records')):
  sid=r['source_id'];search=F.Search(sid,1.,1.);ev,pred=evidence(search,search.ft,search.wa,r,'joint')
  base=search.X@np.linalg.lstsq(search.Xw,search.wa/search.sw,rcond=None)[0];scale=search.fbase
  a,b=axs[i]
  a.errorbar(search.tp,search.ft/scale,search.sf/scale,fmt='.',color='#475569',alpha=.8,label='Gaia + error floor')
  b.errorbar(search.ta,search.wa-base,search.sw,fmt='.',color='#475569',alpha=.8,label='Gaia + error floor')
  for name,col,label in [('point','#ea580c','Ordinary fit'),('ellis','#2563eb','Ellis fit')]:
   a.scatter(search.tp,pred[name][0]/scale,s=12,marker='x',color=col,label=label);b.scatter(search.ta,pred[name][1]-base,s=12,marker='x',color=col,label=label)
  a.set_title(f'{sid} | Δχ² = {r["delta"]:.1f}',fontsize=10,fontweight='bold')
  b.set_title(f'Rejected: {r["best_dip_model"]} dip; gap {r["dip_minus_ellis"]:.1f} (<15)',fontsize=10,fontweight='bold')
  a.set_ylabel('G flux / null flux');b.set_ylabel('AL minus null (mas)')
  for ax in (a,b):
   ax.set_xlabel('Gaia epoch time (days)');ax.grid(alpha=.15);ax.spines[['top','right']].set_visible(False)
 h,l=axs[0,0].get_legend_handles_labels();fig.legend(h,l,loc='lower center',ncol=3,frameon=False);fig.suptitle('Real Gaia signals eliminated by the final non-lensing test',fontweight='bold',fontsize=15)
 fig.tight_layout(rect=(0,.07,1,.94));fig.savefig(OUT/'Phase6_Rejected_Flags.png',dpi=180,bbox_inches='tight');plt.close(fig)
def summary_table(d):
 return mdtable(['Truth','N','Original initial','Original robust','Original final','Original + orbit','Expanded initial','Expanded robust','Expanded final','Expanded + orbit'],[[k,len(g),*[int(g[c].sum()) for c in COLS]] for k,g in d.groupby('truth')])
def radius_table(d):
 e=d[d.truth=='ellis']
 return mdtable(['Throat km','N','Original final','Expanded final','Original + orbit','Expanded + orbit','Original in bounds','Expanded in bounds'],[[f'10^{int(b)}–10^{int(b+1)}',len(g),*[int(g[c].sum()) for c in ['old_final_flag','wide_final_flag','old_after_orbit','wide_after_orbit','old_in_bounds','wide_in_bounds']]] for b,g in e.groupby('log10_radius_lower')])
def paired(d):
 e=d[d.truth=='ellis'];a=e.old_after_orbit;b=e.wide_after_orbit;return int((a&b).sum()),int((~a&b).sum()),int((a&~b).sum())
def main():
 dev=verify_stage(V,'development_scores.csv',120);tr=verify_stage(V/'transfer','scores.csv',180);p=pilot();candidates=candidate(p)
 figure_sim(dev,OUT/'Phase6_Detector_Comparison.png','Development | paired physics and nuisance injections');figure_sim(tr,OUT/'Phase6_Transfer_Validation.png','Transfer | different cadences, harder confounds');figure_pilot(p);figure_rejected(p)
 assert not set(dev.source_id)&set(tr.source_id)
 oldzip=ROOT.parent/'Ellis_Wormhole_Week5_Search_Calibration_Checkpoint.zip';unchanged=[]
 if oldzip.exists():
  with zipfile.ZipFile(oldzip) as z:
   for n in ['dev_fit.py','holdout_fit.py','dip_veto.py','dev_prepare.py','prepare.py','lens.py','finite_source.py']:
    matches=[f for f in z.namelist() if f.endswith('/02_code/'+n) or f=='02_code/'+n];assert len(matches)==1 and z.read(matches[0])==(ROOT/'02_code'/n).read_bytes();unchanged.append(n)
 rows=[]
 for group,g in p.groupby('group'):
  rows.append([group,len(g),*[int(g[k].sum()) for k in ['epoch_photometry','epoch_astrometry','paired','scored','ellis_flag','robust_flag','final_flag']]])
 scores=p.loc[p.scored].sort_values('delta',ascending=False) if p.scored.any() else p.loc[p.scored]
 e=tr[tr.truth=='ellis'];a=e.old_final_flag;b=e.wide_after_orbit
 report=f"""# Ellis wormhole search | Week 6 checkpoint
26 December 2026. Restricted Gaia DR4 pilot, original-detector comparison and independent-cadence transfer stress test. **These are exploratory anomaly tests, not detection of an Ellis wormhole, nor a survey abundance constraint.**

## 1. Frozen pilot selection and real-sky results
First predeclared narrow search beyond the earlier benchmark/control samples. One previously unused inner-Galactic cone (ICRS RA 266.4°, Dec −29.0°, radius 1°). Gaia G magnitude 15–18.5, RUWE below 1.8, at least 45 catalogue matched astrometric transits and both epoch data availability flags. Select TOP 24 variable/possible-variable without best catalogue class and TOP 24 NON_VARIABLE, ascending random_index. The final 48 IDs are distinct and disjoint from the prior 88 holdout and 20 development sources. The selected variable group contains {int((p.phot_variable_flag=='VARIABLE').sum())} VARIABLE and {int((p.phot_variable_flag=='POSSIBLE').sum())} POSSIBLE entries. These ensemble labels are not astrophysical identifications.

Initial synchronous ESA TAP and AIP mirror attempts failed. Earlier asynchronous jobs entered EXECUTING but their job IDs were lost during the interruption; no data were attributed to them. The rerun successfully obtained both complete sorted TOP-24 lists using identical selection plus random_index <50,000,000. This is logically equivalent to the unrestricted TOP-24 because the respective maximum returned ranks are {int(p.loc[p.group=='uncategorised_variable','random_index'].max()):,} and {int(p.loc[p.group=='stable_control','random_index'].max()):,}, both inside the prefix. Verified the query selection and file hashes; official UWS job URLs, ADQL, raw catalogue responses, raw epoch products and SHA-256 retrieval manifests are retained. The catalogue is distinct from the original 360-control plan.

{mdtable(['Group','Selected','G epoch','AL epoch','Paired','Scored','Initial flag','Robust flag','Final flag'],rows)}
Original detector only. Same canonical quality/matched-transit preprocessing, ≥25 matched transits, 0.5% photometric and 0.15 mas astrometric floors, constant G + five-parameter astrometry null. Ordinary point-mass vs weak-field Ellis lens joint fit: require χ²(point)−χ²(Ellis) ≥15 and χ²(null)−χ²(Ellis) ≥25; remove most supportive transit and require both gates on refit; require best non-lensing dip-model χ²−χ²(Ellis) ≥15. No threshold or modified model tuning on new pilot sources. Data availability and ingestion failures are counted separately, not as negatives.

**Real data:** {int(p.paired.sum())}/48 have both epoch products; {int(p.scored.sum())}/48 were actually scored; {int(p.final_flag.sum())} final flags among the {int(p.scored.sum())} scored. {'No inference is possible for unscored objects.' if not p.scored.all() else 'Every selected source was scored.'} {'No source survived all three frozen gates; no candidate was discovered in this limited field.' if p.scored.any() and not p.final_flag.any() else 'See candidate dossier below; a flag is not an identification.' if p.final_flag.any() else 'No actual fit result is available; no zero-detection claim.'}
"""
 if len(scores):
  report+='\nTop initial-fit Ellis preferences (actual real-source scores, not candidates unless all gates pass):\n\n'+mdtable(['Gaia DR4 source_id','Group','Matched transits','Δχ²','Initial','Robust','Final'],[[r.source_id,r.group,int(r.matched_transits),f'{r.delta:.2f}',bool(r.ellis_flag),bool(r.robust_flag),bool(r.final_flag)] for r in scores.head(10).itertuples(index=False)])
 rejected=p[p.robust_flag&~p.final_flag]
 if len(rejected):
  report+='\n### Real anomalies rejected by the final non-lensing competitor\n\n'+mdtable(['Gaia DR4 source ID','Joint Δχ²','Delete-one Δχ²','Best dip model','Dip gap (need ≥15)','Fitted angular scale (mas)'],[[r.source_id,f'{r.delta:.2f}',f'{r.refit_delta:.2f}',r.best_dip_model,f'{r.dip_minus_ellis:.2f}',f'{r.ellis_thetaE:.3f}'] for r in rejected.itertuples(index=False)])+'\nLarge original improvements alone are not reliable: the competing non-lensing solutions must also be excluded. A zero fitted angular scale does not give independent astrometric evidence. See Phase6_Rejected_Flags.png for the observed flux and along-scan residuals with the sampled lens predictions for up to three rejected high-score objects.\n'
 if candidates:
  report+='\n### Exploratory survivor dossiers\n'+mdtable(['Source ID','Group','Δχ²','Delete-one Δχ²','Dip gap','Orbit gap (exploratory)','At nonlinear bound','BP−RP available'],[[r['source_id'],r['group'],f"{r['delta']:.2f}",f"{r['refit_delta']:.2f}",f"{r['dip_gap']:.2f}",f"{r['orbit_gap']:.2f}",r['at_bound'],r['n_colour']] for r in candidates])+'\nIndividual plots show observed G flux, the along-scan astrometric residual from the five-parameter null, fitted lens models, and BP−RP colour where available. The orbital comparison is auxiliary, not a post-hoc change of the frozen pilot rule. Need external catalogue, image-level blending checks, independent observations, plausible stellar and lens parameters and other conventional explanations before any claim.\n'
 report+=f"""
## 2. Development experiment
Eight reused development star cadences; 48 matched Ellis/ordinary lens placements (2 per star in each of three log-radius bins), plus 24 nuisance cases, all drawn and saved before scoring. Finite uniform stellar disk, co-centred constant blending, actual residuals and scan angles. Wider detector: jointly fit source fraction 0.2–1 and expand duration to 5–1000 d, angular scale to 0–40 mas and relative parallax to 0–3. Fit both lens types with the same freedom; nested original model non-worse for both objectives, which does not guarantee improved classification. Full-window grid plus local fits. Original 15/25/15 thresholds and deletion test remain. Because nuisance flags emerged, a shared-period sinusoidal flux + astrometric ellipse competitor (5–2000 days, 15-point gap) was added in development, so development gains are exploratory.

{summary_table(dev)}
{radius_table(dev)}
Of the Ellis events, {paired(dev)[0]} passed both orbital-gated rules, {paired(dev)[1]} only expanded, {paired(dev)[2]} only original. The expanded model improves recovery from 6/48 to 11/48, with 3 nuisance flags before the orbital check, zero after. No unbiased false-alarm estimate follows.

## 3. Locked transfer stress test
Disjoint observing cadences from development: 30 earlier F1 stable holdout stars, 60 matched lens placements (one each in two radius bins) with 30 eccentric Keplerian orbit cases and 30 harmonic variable-blend cases. New injections, but these cadences were previously used in Phase 5 and are not independent newly observed stars. Sixteen source distances are anchored to inverse epoch-fit parallax; other source distances, stellar radii, and event geometry assumed as documented. All 180 cases included irrespective of fitter bounds. Test frozen widened model and shared-period competitor unchanged. No tuning to transfer scores.

{summary_table(tr)}
{radius_table(tr)}
Original final (no orbit): {int(a.sum())}/60 Ellis, {int(tr.loc[tr.truth!='ellis','old_final_flag'].sum())}/120 non-Ellis. Expanded without orbit: {int(e.wide_final_flag.sum())}/60 Ellis, {int(tr.loc[tr.truth!='ellis','wide_final_flag'].sum())}/120 non-Ellis. Expanded plus orbit: {int(b.sum())}/60 Ellis, {int(tr.loc[tr.truth!='ellis','wide_after_orbit'].sum())}/120 non-Ellis. The additional orbital gate removes two genuine simulated expanded-model Ellis flags alongside four nuisance flags. Comparing the two orbital-gated algorithms, {paired(tr)[0]} shared Ellis recoveries, {paired(tr)[1]} expanded-only, and {paired(tr)[2]} original-only; comparing the original frozen detector and the modified full pipeline, {int((a&b).sum())} shared, {int((~a&b).sum())} new and {int((a&~b).sum())} lost. Exact descriptive rates are conditional on the chosen injections and observing cadences; trials share source-level noise and selection, so a naive i.i.d. uncertainty interval would not describe the real sky. Even hypothetically independent 0/120 non-Ellis flags gives a one-sided 95% upper bound of {100*(1-.05**(1/120)):.2f}%, not a usable survey-level false-alarm bound.

## 4. Verification and limits
- {len(dev)+len(tr)} unique simulated cases, {2*(len(dev)+len(tr))} photometry/astrometry files audited with per-file SHA-256, verified matched transit IDs, exact draw/score identity and exact orbital-gate union. Both models satisfy the nested fit objective at tolerance 1e-7. All selected real source IDs verified, successful raw product hashes checked. 
- Original fitter/preprocessing/physics/veto verified byte-identical to Week 5 for {len(unchanged)} files: {', '.join(unchanged) or 'Week 5 ZIP not accessible; inspect separately'}.
- The search is a local 48-source enrichment pilot rather than a complete unbiased sky search. Catalogue and quality cuts can exclude real lensing; sparse sampling, residual correlations, astrometric systematics, blending and variable stars remain limiting. Report zero flags as 0 among scored sources, not as a rule-out of wormholes.
- The weak-field Ellis template is one specific lens geometry, not a general wormhole test. Ordinary dark lenses, binaries, blended variability, non-lensing dips and calibration artefacts may imitate individual signatures. No inferred throat radius, space density or all-sky discovery significance from an anomaly.
- Expanded detector is promising but not adopted for real-sky discovery: need newly selected prospective independent, multi-field real controls and independently constructed astrophysical nuisance populations. The original 360-control target is still a separate incomplete cohort. If no pilot survivors, scale the predeclared original-detector search and matched real controls while improving population priors; if survivors, independently vet those sources before further claims.

## Files and provenance
Gaia catalogue and epoch input from ESA DR4 Archive; sample and raw data under 01_data/pilot, complete acquisition manifests under 03_validation/phase6. See PROTOCOL.md and transfer/PROTOCOL.md for the locked selections and observational/physical assumptions. All figures are regenerated from included CSVs by 02_code/phase6_report.py. Scientific/theoretical references and DataLink provenance are carried forward in the Week 1–5 reports. Pilot results are actual archive observations; development and transfer time series are synthetic injected or nuisance cases.
"""
 (OUT/'Week6_Discovery_Pilot_Report.md').write_text(report)
 print('VERIFIED',len(dev),len(tr),len(p),'pilot paired',int(p.paired.sum()),'scores',int(p.scored.sum()),'flags',int(p.final_flag.sum()))
if __name__=='__main__':main()
