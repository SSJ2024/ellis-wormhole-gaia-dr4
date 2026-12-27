"""Post-flag diagnostics; never modify the frozen candidate/control scores."""
from pathlib import Path
import json, math, sys
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import dev_fit as F
from prepare import matrix,fit_agis
from holdout_fit import robust
from phase6_wide import Wide,wide_robust
from phase6_orbit import Orbit
from dip_veto import Dips
ROOT=F.ROOT;V=ROOT/'03_validation/phase7';O=ROOT/'04_results'
def fit_variant(sid,label,p,a,work):
 d=work/label/'derived'/sid;d.mkdir(parents=True,exist_ok=True)
 assert set(p.transit_id)==set(a.transit_id)
 p.to_csv(d/'photometry_transit.csv',index=False);a.to_csv(d/'astrometry_transit.csv',index=False);F.D=work/label
 s=F.Search(sid,1.,1.);old=s.compare(s.ft,s.wa,'joint');r=robust(s,sid,s.ft,s.wa,old,'joint');wide=Wide(s).compare(s.ft,s.wa,old);b=wide_robust(s,sid,s.ft,s.wa,wide)
 dip=np.nan;kind='';o=np.nan
 if r['robust_flag'] or b['robust_flag']:
  kind,dd=Dips(s).fit(s.ft,s.wa);dip=dd[kind]
 if (r['robust_flag'] and dip-old['ellis_chi2']>=15) or (b['robust_flag'] and dip-wide['ellis_chi2']>=15):
  o=Orbit(s).fit(s.ft,s.wa)['orbit_chi2']
 row=dict(source_id=sid,variant=label,n=len(p),baseline_g=s.null(s.ft,s.wa)[0],baseline_al=s.null(s.ft,s.wa)[1],best_dip=kind,orbit_chi2=o)
 for pref,q,z in [('old',old,r),('wide',wide,b)]:
  final=bool(z['robust_flag'] and dip-q['ellis_chi2']>=15);g=o-q['ellis_chi2']
  row.update({pref+'_'+k:v for k,v in dict(delta=q['delta'],improvement=q['ellis_improvement'],chi2=q['ellis_chi2'],thetaE=q['ellis_thetaE'],tE=q['ellis_tE'],piE=q['ellis_piE'],at_bound=q['ellis_at_bound'],initial=q['ellis_flag'],robust=z['robust_flag'],refit_delta=z['refit_delta'],dip_gap=dip-q['ellis_chi2'],final=final,orbit_gap=g,after_orbit=bool(final and g>=15)).items()})
 return row
def analyze(sid,group,dat,evdir,scorecsv):
 out=V/'vetting'/sid;out.mkdir(parents=True,exist_ok=True);path=dat/'derived'/sid
 c=pd.read_csv(path/'astrometry_ccd.csv',dtype={'transit_id':str});a=pd.read_csv(path/'astrometry_transit.csv',dtype={'transit_id':str});p=pd.read_csv(path/'photometry_transit.csv',dtype={'transit_id':str})
 r=pd.read_csv(scorecsv,dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str});r=r.loc[r.source_id==sid].iloc[0]
 cc=c[c.selected].groupby('transit_id').agg(n_selected=('agis','size'),n_agis=('agis','sum'),ccd_min=('w','min'),ccd_max=('w','max'),ccd_sd=('w','std'));co,n=fit_agis(c);a['agis_baseline']=matrix(a)@co;a['residual_agis']=a.w-a.agis_baseline;a['sigma_used']=np.hypot(a.sigma,.15);a['pull']=a.residual_agis/a.sigma_used
 a=a.merge(cc,on='transit_id',validate='one_to_one');ev=pd.read_csv(evdir/f'{sid}_wide_evidence.csv',dtype={'transit_id':str});a=a.merge(ev,on='transit_id',validate='one_to_one')
 a.to_csv(out/'transit_quality.csv',index=False)
 # Reuse original preprocessing output; quality comparisons are post-hoc, not pipeline gates.
 rej=set(a.loc[a.n_agis==0,'transit_id'])
 rows=[]
 for label,ids in [('exclude_zero_AGIS_transits',set(a.transit_id)-rej),('remove_max_support_1day_visit',set(a.loc[abs(a.t-a.loc[a.gap.idxmax(),'t'])>1,'transit_id']))]:
  aa=a[a.transit_id.isin(ids)].copy();pp=p[p.transit_id.isin(ids)].copy()
  if len(pp)>=25:rows.append(fit_variant(sid,label,pp,aa,out))
 # Recompute only with the original selected CCDs which Gaia actually used.
 atr=[]
 for tr,g in c[c.selected&c.agis].groupby('transit_id'):
  wt=1/g.sigma.to_numpy()**2;wt/=wt.sum();row={k:np.dot(wt,g[k]) for k in ['t','t_native','w','sin','cos','parallax_factor_al','parallax_factor_ac']};row['sigma']=1/np.sqrt(np.sum(1/g.sigma**2));row['n_ccd']=len(g);row['transit_id']=tr;row['scan_deg']=np.rad2deg(np.arctan2(row['sin'],row['cos']));row['p_e']=row['parallax_factor_al']*row['sin']-row['parallax_factor_ac']*row['cos'];row['p_n']=row['parallax_factor_al']*row['cos']+row['parallax_factor_ac']*row['sin'];atr.append(row)
 aa=pd.DataFrame(atr);pp=p.drop(columns=['t','p_e','p_n','time_diff_s']).merge(aa[['transit_id','t','p_e','p_n']],on='transit_id',validate='one_to_one');pp['time_diff_s']=(pp.g_obs_time-pp.t)*86400;pp=pp[pp.time_diff_s.abs()<90];aa=aa[aa.transit_id.isin(pp.transit_id)]
 if len(pp)>=25:rows.append(fit_variant(sid,'AGIS_used_CCDs_only',pp,aa,out))
 pd.DataFrame(rows).to_csv(out/'quality_sensitivity.csv',index=False)
 # Compare residuals at the strongest supporting transit vs closest-in-time other scan.
 top=a.loc[a.gap.idxmax()];other=a[a.transit_id!=top.transit_id].copy();near=other.loc[(other.t-top.t).abs().idxmin()]
 ast=pd.read_csv(evdir/f'{sid}_ast.csv',dtype={'transit_id':str});ph=pd.read_csv(evdir/f'{sid}_phot.csv',dtype={'transit_id':str});ph['bp_rp']=ph.bp_mag-ph.rp_mag
 fits=ast.set_index('transit_id');dt=abs(near.t-top.t)*24;delta=float(abs(top.residual_agis-near.residual_agis));fdelta=float(abs((fits.loc[top.transit_id,'wide_ellis_fit']-fits.loc[top.transit_id,'null_fit'])-(fits.loc[near.transit_id,'wide_ellis_fit']-fits.loc[near.transit_id,'null_fit'])));agis_fit_jump=float(abs((fits.loc[top.transit_id,'wide_ellis_fit']-top.agis_baseline)-(fits.loc[near.transit_id,'wide_ellis_fit']-near.agis_baseline)))
 summary=dict(source_id=sid,group=group,n=len(a),zero_agis_transits=len(rej),selected_ccds=int(a.n_selected.sum()),agis_selected_ccds=int(a.n_agis.sum()),agis_fit_ccds=n,agis_baseline_parallax_mas=float(co[-1]),top_transit=top.transit_id,top_n_agis=int(top.n_agis),top_n_selected=int(top.n_selected),top_pull=float(top.pull),top_residual_mas=float(top.residual_agis),top_wide_gap=float(top.gap),closest_transit=near.transit_id,closest_n_agis=int(near.n_agis),closest_time_gap_hours=float(dt),closest_scan_angle_diff_deg=float(abs((near.scan_deg-top.scan_deg+180)%360-180)),closest_residual_mas=float(near.residual_agis),observed_jump_mas=delta,fit_jump_mas=fdelta,fit_jump_same_agis_baseline_mas=agis_fit_jump,nominal_difference_sigma=float(delta/np.hypot(top.sigma_used,near.sigma_used)),top_bp_rp=float(ph.loc[ph.transit_id==top.transit_id,'bp_rp'].iloc[0]),median_bp_rp=float(ph.bp_rp.median()),wide_delta=float(r.wide_delta),wide_refit_delta=float(r.wide_refit_delta),wide_chi2=float(r.wide_ellis_chi2))
 (out/'summary.json').write_text(json.dumps(summary,indent=2))
 # Diagnostic visualization, both full timeline and local comparison.
 fig,ax=plt.subplots(2,2,figsize=(12.8,8),gridspec_kw={'width_ratios':[1.6,1]})
 scale=np.median(ph.g_flux);no=a.n_agis==0
 ax[0,0].errorbar(ph.g_obs_time,ph.g_flux/scale,ph.g_error_used/scale,fmt='.',color='#455a64',alpha=.8,label='Gaia G')
 ax[0,0].scatter(ph.g_obs_time,ph.wide_ellis_fit/scale,marker='x',s=16,color='#2563eb',label='Expanded Ellis fit');ax[0,0].set_ylabel('G flux / median');ax[0,0].legend(frameon=False)
 for b in [ax[1,0],ax[1,1]]:
  b.errorbar(a.loc[~no,'t'],a.loc[~no,'residual_agis'],a.loc[~no,'sigma_used'],fmt='.',color='#475569',label='≥1 CCD used by AGIS')
  b.errorbar(a.loc[no,'t'],a.loc[no,'residual_agis'],a.loc[no,'sigma_used'],fmt='o',color='#dc2626',label='0 CCDs used by AGIS')
  aa=ast.merge(a[['transit_id','agis_baseline']],on='transit_id',validate='one_to_one');pred=aa.wide_ellis_fit-aa.agis_baseline;b.scatter(aa.t,pred,color='#2563eb',marker='x',s=15,label='Fitted Ellis minus AGIS baseline');b.set_ylabel('AL minus AGIS baseline (mas)')
 ax[1,0].legend(frameon=False,fontsize=8,loc='lower right')
 ax[1,1].set_xlim(top.t-.2,top.t+.5);loc=ph[ph.g_obs_time.between(top.t-.2,top.t+.5)]
 ax[0,1].errorbar(loc.g_obs_time,loc.g_flux/scale,loc.g_error_used/scale,fmt='o',color='#475569');ax[0,1].scatter(loc.g_obs_time,loc.wide_ellis_fit/scale,marker='x',color='#2563eb');ax[0,1].set_xlim(top.t-.2,top.t+.5);ax[0,1].set_ylabel('G flux / median');ax[0,1].set_title('Close-up of decisive transit')
 for b in ax.flat:b.grid(alpha=.17);b.spines[['top','right']].set_visible(False);b.set_xlabel('Gaia epoch time (days)')
 fig.suptitle(f'Quality investigation | Gaia DR4 {sid}\nStrongest transit: {int(top.n_agis)}/{int(top.n_selected)} selected CCDs used by Gaia AGIS',fontweight='bold')
 fig.tight_layout(rect=(0,0,1,.93));fig.savefig(O/f'Phase7_Anomaly_{sid}.png',dpi=170,bbox_inches='tight');plt.close(fig)
 print(json.dumps(summary),flush=True);print(pd.DataFrame(rows)[['variant','n','wide_delta','wide_improvement','wide_robust','wide_after_orbit']].to_string(index=False),flush=True)
if __name__=='__main__':
 groups=[(ROOT/'01_data/pilot',V/'retrospective'),(ROOT/'01_data/phase7',V)]
 for dat,out in groups:
  scorecsv=out/'scores.csv'
  if not scorecsv.exists():continue
  d=pd.read_csv(scorecsv,dtype={'source_id':str});s=pd.read_csv(dat/'sample.csv',dtype={'source_id':str})
  d=d.merge(s[['source_id','group']],on='source_id')
  for r in d[d.old_final_flag|d.wide_after_orbit].itertuples(index=False):
   print('VET',r.source_id,flush=True);analyze(r.source_id,r.group,dat,out/'evidence',scorecsv)
