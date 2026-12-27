"""Inspect preselected observed control flags; do not revise the flag threshold."""
import numpy as np,pandas as pd,json,matplotlib.pyplot as plt
from dev_fit import Search,track,MODELS,D,V,ROOT
r=pd.read_csv(V/'dev_scores.csv',dtype={'source_id':str,'trial':str});settings=json.loads((V/'dev_settings.json').read_text());sel=r[(r.trial=='observed')&(r['mode']=='joint')&r.ellis_flag];rows=[];plots=[]
for q in sel.itertuples(index=False):
 sid=q.source_id;s=Search(sid,settings['phot_scale'],settings['ast_scale']);pred={};part={}
 for name,fun in MODELS.items():
  x=np.array([getattr(q,name+'_t0'),np.log(getattr(q,name+'_tE')),np.log(abs(getattr(q,name+'_u0'))),getattr(q,name+'_phi'),getattr(q,name+'_piE')]);sign=np.sign(getattr(q,name+'_u0'));th=getattr(q,name+'_thetaE')
  _,_,u=track(s.tp,s.e,s.n,x,sign);mag,_=fun(u);m=mag/s.sf;f0=(m@(s.ft/s.sf))/(m@m);f=f0*mag
  ue,un,u=track(s.ta,s.ae,s.an,x,sign);_,sc=fun(u);shift=th*sc*(ue*s.s+un*s.c);coef=np.linalg.lstsq(s.Xw,(s.wa-shift)/s.sw,rcond=None)[0];w=s.X@coef+shift;pred[name]=(f,w,mag,th,shift);part[name]=pd.DataFrame({'transit_id':s.p.transit_id,'g':((s.ft-f)/s.sf)**2}).merge(pd.DataFrame({'transit_id':s.a.transit_id,'al':((s.wa-w)/s.sw)**2}),on='transit_id')
 p=part['point'].merge(part['ellis'],on='transit_id',suffixes=('_point','_ellis'));p['delta']=p.g_point+p.al_point-p.g_ellis-p.al_ellis;drop=str(p.loc[p.delta.idxmax(),'transit_id']);assert abs(p.delta.sum()-q.delta)<1e-4,(p.delta.sum(),q.delta)
 ss=Search(sid,settings['phot_scale'],settings['ast_scale'],drop_transit=drop);refit=ss.compare(ss.ft,ss.wa,'joint');p.to_csv(V/f'diagnostic_{sid}_transits.csv',index=False)
 # compare high-level evidence against no-lens baseline, not a physical identification.
 t0=q.ellis_t0;te=q.ellis_tE;mag=pred['ellis'][2];data=dict(source_id=sid,control_class=q.truth,joint_delta=q.delta,ellis_improvement=q.ellis_improvement,tE=q.ellis_tE,thetaE=q.ellis_thetaE,u0=q.ellis_u0,time_from_nearest_window_edge_days=min(t0-s.tp.min(),s.tp.max()-t0),n_within_tE=int((abs(s.tp-t0)<te).sum()),n_below_1pct=int((mag<.99).sum()),n_before_dips=int(((mag<.99)&(s.tp<t0)).sum()),n_after_dips=int(((mag<.99)&(s.tp>t0)).sum()),most_influential_transit=drop,influential_delta=float(p.delta.max()),leave_one_out_delta=refit['delta'],leave_one_out_ellis_improvement=refit['ellis_improvement'],leave_one_out_flag=refit['ellis_flag']);rows.append(data);print(json.dumps(data),flush=True);plots.append((q,s,pred,data))
 pd.DataFrame({'transit_id':s.p.transit_id,'time':s.tp,'flux':s.ft,'error':s.sf,'ordinary_fit':pred['point'][0],'ellis_fit':pred['ellis'][0]}).to_csv(V/f'diagnostic_{sid}_phot.csv',index=False)
 pd.DataFrame({'transit_id':s.a.transit_id,'time':s.ta,'al':s.wa,'error':s.sw,'ordinary_fit':pred['point'][1],'ellis_fit':pred['ellis'][1]}).to_csv(V/f'diagnostic_{sid}_al.csv',index=False)
pd.DataFrame(rows).to_csv(V/'flagged_control_diagnostics.csv',index=False)
if plots:
 fig,axs=plt.subplots(len(plots),2,figsize=(11,3.6*len(plots)),squeeze=False);fig.suptitle('Why an Ellis-like fit is not a discovery',x=.07,ha='left',fontsize=17,weight='bold');fig.text(.07,.925,'Real catalogue-selected control stars; provisional flags must survive further validation.',color='#475569',fontsize=10)
 for i,(q,s,pred,data) in enumerate(plots):
  x=s.tp-q.ellis_t0;ax=axs[i,0];ax.errorbar(x,s.ft/s.fbase,s.sf/s.fbase,fmt='o',ms=3,color='#64748b',alpha=.8,lw=.7);ax.plot(x,pred['point'][0]/s.fbase,'o',ms=3,color='#007799',label='Ordinary');ax.plot(x,pred['ellis'][0]/s.fbase,'x',ms=4,color='#b84a30',label='Ellis');ax.axvline(0,ls=':',lw=.8,color='#64748b');ax.set_ylabel('G flux / baseline');ax.set_title(f'{q.truth.capitalize()} control • Median G flux {s.p.g_flux.median():.0f} e⁻/s',loc='left',fontsize=11,weight='bold');ax.set_xlabel('Days relative to Ellis fit t₀');ax.legend(frameon=False,fontsize=9)
  ax=axs[i,1];ax.barh([1,0],[q.delta,data['leave_one_out_delta']],color=['#b45309','#0e7490']);ax.set_yticks([1,0],['All transits','Drop one transit']);ax.axvline(15,ls='--',color='#64748b',label='Provisional threshold');ax.set_xlabel('Δχ² (ordinary − Ellis)');ax.set_title('Does the model gap persist?',loc='left',fontsize=11,weight='bold');ax.legend(frameon=False,fontsize=8)
  for y,d in [(1,q.delta),(0,data['leave_one_out_delta'])]:ax.text(d,y,f' {d:.1f}',va='center',fontsize=10)
  ax.margins(x=.25)
 for ax in axs.ravel():ax.spines[['top','right']].set_visible(False);ax.grid(axis='x',alpha=.12)
 fig.subplots_adjust(left=.12,right=.95,top=.86,bottom=.11,hspace=.65,wspace=.5);fig.savefig(ROOT/'04_results/Flagged_Control_Diagnostics.png',dpi=200);plt.close(fig)
