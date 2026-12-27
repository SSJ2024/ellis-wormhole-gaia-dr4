"""Visualize the first independently rejected conditional nuisance case and decision margin."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase10';O=ROOT/'04_results'
def main():
    frames=[]
    for label in ['archive_transfer','fresh']:
        p=V/label/'injection_scores.csv'
        if p.exists():frames.append(pd.read_csv(p,dtype={'source_id':str,'trial':str}))
    x=pd.concat(frames);g=x[(x.truth!='ellis') & x.conditional_predictive & ~x.influence_screened & x.influence_status.eq('evaluated')].sort_values(['cohort','source_id','trial'])
    if g.empty:return
    for c,h in g.groupby('cohort',sort=False):
        plot(h.iloc[0],'Phase10_Nuisance_Case_Study.png' if c=='archive_transfer' else 'Phase10_Fresh_Nuisance_Case_Study.png')
def plot(r,name):
    t=pd.read_csv(V/'evidence'/f"{r.source_id}_{r.trial}_{r.truth}"/'conditional_predictions.csv',dtype={'transit_id':str})
    t['gain']=t.null_sq_pull-t.ellis_sq_pull;z=t.groupby('visit').gain.sum();top=int(r.influence_top_visit)
    fig,(ax,b)=plt.subplots(1,2,figsize=(11.5,4.3),gridspec_kw={'width_ratios':[2,1]})
    cols=['#cf694c' if v==top else '#2c8a79' if val>=0 else '#8d9aab' for v,val in z.items()]
    ax.bar(z.index,z.values,color=cols);ax.axhline(0,color='#4b5563',lw=.8);ax.set(xlabel='Chronological quality-subset visit',ylabel='Held-out null − Ellis squared-pull gain',title='Gain is recomputed across complete visits');ax.grid(axis='y',alpha=.2)
    ax.set_ylim(min(0,z.min()*1.2),max(1,z.max()*1.35));ax.annotate(f'Nominated visit {top}\nGain = {z.loc[top]:.2f}',xy=(top,z.loc[top]),xytext=(top,z.loc[top]*1.26),textcoords='data',arrowprops={'arrowstyle':'->','color':'#cf694c'},fontsize=9,ha='center',va='center')
    vals=[r.conditional_null_gap,r.influence_gain_without_top];bars=b.bar(['All visits','Top visit\nexcluded'],vals,color=['#daa346','#cf694c'],width=.54)
    b.axhline(9,ls='--',color='#111827',label='Locked threshold = 9');b.axhline(0,color='#4b5563',lw=.8);b.bar_label(bars,labels=[f'{v:.2f}' for v in vals],padding=3);b.set(ylabel='Conditional gain',title='Arithmetic ablation');b.legend(frameon=False,fontsize=8);b.set_ylim(min(0,min(vals)-3),max(13,max(vals)*1.2));b.grid(axis='y',alpha=.2)
    fig.suptitle(f'Phase 10 | Rejected non-Ellis injection: {r.truth.replace("_"," ")}',fontsize=14,weight='bold')
    fig.text(.5,.005,f"Gaia cadence {r.source_id} • {r.cohort.replace('_',' ')} • deletion refit Δχ² point−Ellis {r.influence_refit_delta:.2f}, null−Ellis {r.influence_refit_improvement:.2f}",ha='center',fontsize=9,color='#4b5563')
    for a in [ax,b]:a.spines[['top','right']].set_visible(False)
    fig.tight_layout(rect=[0,.045,1,.94]);fig.savefig(O/name,dpi=180,bbox_inches='tight');plt.close(fig)
if __name__=='__main__':main()
