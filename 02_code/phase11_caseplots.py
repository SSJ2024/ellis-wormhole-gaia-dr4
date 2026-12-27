"""Posthoc, truth-known nuisance survival illustrations; not a new gate."""
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import phase11_simulate as S
from phase11_report import read
ROOT=S.ROOT;V=S.V;O=ROOT/'04_results'
def plot_case(r,index):
    sid=r.source_id;dat=ROOT/r.data_dir;S.F.D=dat;s=S.F.Search(sid,1.,1.);c=S.P8.ccd_data(s,dat,sid)
    with np.load(ROOT/r.injection_path,allow_pickle=False) as ar:ratio=ar['ratio'];f=ar['G_flux'];w=ar['AL'];ald=ar['al_shift']
    e=V/'evidence'/r.cohort/f'{sid}_{r.trial}';pred=pd.read_csv(e/'conditional_predictions.csv',dtype={'transit_id':str})
    gain=pred.assign(gain=pred.null_sq_pull-pred.ellis_sq_pull).groupby('visit').agg(gain=('gain','sum'),time=('time','mean')).reset_index()
    fig,ax=plt.subplots(3,1,figsize=(10.8,7.6),gridspec_kw={'height_ratios':[1,1,1.15]})
    ax[0].plot(s.tp,(ratio-1)*100,'.',color='#ca8737',ms=4,label='Known added G perturbation');ax[0].set_ylabel('Added G flux (%)');ax[0].legend(frameon=False,loc='upper left')
    ax[1].scatter(s.ta,ald,c='#5c7798',s=13,label='Known added AL shift');ax[1].set_ylabel('Added AL (mas)');ax[1].legend(frameon=False,loc='upper left')
    cc=np.where(gain.visit==int(r.influence_top_visit),'#c45145',np.where(gain.gain>0,'#178078','#a3adb9'));ax[2].bar(gain.time,gain.gain,width=max(3,(s.ta.max()-s.ta.min())/150),color=cc);ax[2].set_ylabel('Held-out gain / visit');ax[2].set_xlabel('Gaia epoch time (days)');ax[2].axhline(0,c='black',lw=.6)
    lim=(min(s.tp.min(),s.ta.min())-12,max(s.tp.max(),s.ta.max())+12)
    for a in ax:a.set_xlim(lim);a.spines[['top','right']].set_visible(False);a.grid(axis='y',alpha=.18);a.set_axisbelow(True)
    fig.suptitle(f'False-positive case {index} | Added {r.truth.replace("_"," ")} on Gaia cadence {sid}',fontsize=13,weight='bold')
    fig.text(.5,.018,f'P9 gain {r.conditional_null_gap:.2f}; after largest visit (red) removed {r.influence_gain_without_top:.2f} (threshold 9); P10 passes. Simulated, NOT a real candidate.',ha='center',fontsize=9)
    fig.tight_layout(rect=[0,.045,1,.95]);fig.savefig(O/f'Phase11_False_Flag_Case_{index}.png',dpi=170,bbox_inches='tight');plt.close(fig)
def main():
    d=read(V/'non_ellis_conditional_flags.csv')
    chosen=d[d.influence_screened.eq(True)].sort_values(['influence_gain_without_top','source_id','trial'],ascending=[False,True,True]).head(3) if len(d) else d
    chosen.reindex(columns=['cohort','source_id','trial','truth','conditional_null_gap','influence_gain_without_top','influence_refit_delta','influence_refit_improvement']).to_csv(V/'caseplot_selection.csv',index=False)
    for i,r in enumerate(chosen.itertuples(),1):plot_case(r,i)
    print('CASEPLOTS',len(chosen),flush=True)
if __name__=='__main__':main()
