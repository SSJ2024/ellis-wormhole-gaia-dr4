"""Reproducible Phase 13b tables and figures. No retuning."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase13b';R=ROOT/'04_results/phase13b'
R.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(20261228)
COLS=['p12b_screened','p13_screened','p13b_screened','p13b_strict_screened']
def flag(d,col):
    return d[col].fillna(False).map(lambda x:str(x).lower() in ('true','1','1.0')).astype(bool)
def cluster_compare(d,new,old,n_boot=20000):
    e=d[d.truth.eq('ellis')].copy()
    e['delta']=flag(e,new).astype(int)-flag(e,old).astype(int)
    g=e.groupby('source_id').delta.agg(['sum','count']).to_numpy()
    ix=rng.integers(0,len(g),size=(n_boot,len(g)));s=g[ix].sum(1)
    boot=s[:,0]/s[:,1];ci=np.quantile(boot,[.025,.975])
    return dict(n_clusters=len(g),delta_pp=100*e.delta.mean(),ci_low_pp=100*ci[0],ci_high_pp=100*ci[1],p_boot_positive=float(np.mean(boot>0)))
def rates(d,cohort,cols):
    e=d[d.truth.eq('ellis')];n=d[~d.truth.eq('ellis')]
    return [dict(cohort=cohort,detector=c,n_ellis=len(e),ellis_flags=int(flag(e,c).sum()),n_non_ellis=len(n),non_ellis_flags=int(flag(n,c).sum()),n_clusters=d.source_id.nunique()) for c in cols]
def fmt_rate(k,n):return f'{k}/{n} ({100*k/n:.2f}%)' if n else 'not available'
def main():
    d=pd.read_csv(V/'replay_scores.csv',dtype={'source_id':str,'trial':str},low_memory=False)
    sim=d[d.trial.ne('real')].copy();real=d[d.trial.eq('real')].copy()
    assert len(sim)==1694 and len(real)==1054
    rr=[];bc=[]
    for co,g in [('combined',sim),*list(sim.groupby('replay_cohort'))]:
        rr+=rates(g,co,COLS)
        for c in ['p12b_screened','p13_screened']:
            bc.append(dict(cohort=co,new='p13b_screened',old=c,**cluster_compare(g,'p13b_screened',c)))
    trpath=ROOT/'03_validation/phase13b_transfer/sim/injection_scores.csv'
    if trpath.exists():
        tr=pd.read_csv(trpath,dtype={'source_id':str,'trial':str},low_memory=False)
        rr+=rates(tr,'F25-F32-new-injections',['p12b_screened','p13b_screened','p13b_strict_screened'])
        bc.append(dict(cohort='F25-F32-new-injections',new='p13b_screened',old='p12b_screened',**cluster_compare(tr,'p13b_screened','p12b_screened')))
    else:tr=None
    fpath=ROOT/'03_validation/phase13b_fresh/sim/injection_scores.csv'
    if fpath.exists():
        fresh=pd.read_csv(fpath,dtype={'source_id':str,'trial':str},low_memory=False)
        rr+=rates(fresh,'F33-F36-new-fields',['p12b_screened','p13b_screened','p13b_strict_screened'])
        bc.append(dict(cohort='F33-F36-new-fields',new='p13b_screened',old='p12b_screened',**cluster_compare(fresh,'p13b_screened','p12b_screened')))
    else:fresh=None
    ratesdf=pd.DataFrame(rr);ratesdf.to_csv(V/'rates.csv',index=False)
    boot=pd.DataFrame(bc);boot.to_csv(V/'paired_cluster_bootstrap.csv',index=False)
    s=[]
    for co,g in [('all',d),('simulation',sim),('real',real),*list(d.groupby('replay_cohort'))]:
        for status,n in g.p13b_status.value_counts().items():s.append(dict(cohort=co,status=status,n_records=n))
    pd.DataFrame(s).to_csv(V/'status_counts.csv',index=False)
    fam=[]
    for co,g in [('combined',sim),*list(sim.groupby('replay_cohort'))]:
        for truth,gr in g.groupby('truth'):
            for c in COLS:fam.append(dict(cohort=co,truth=truth,detector=c,n=len(gr),flags=int(flag(gr,c).sum())))
    pd.DataFrame(fam).to_csv(V/'family_breakdown.csv',index=False)
    real_summary=[]
    for co,g in [('combined',real),*list(real.groupby('replay_cohort'))]:
        real_summary.append(dict(cohort=co,n=len(g),previous_flags=int(flag(g,'p13_screened').sum()),corrected_flags=int(flag(g,'p13b_screened').sum()),errors=int(g.p13b_status.eq('error').sum()),unevaluable=int(g.p13b_status.eq('unevaluable').sum())))
    pd.DataFrame(real_summary).to_csv(V/'real_summary.csv',index=False)
    changed=sim[flag(sim,'p13_screened')!=flag(sim,'p13b_screened')]
    changed.to_csv(V/'changed_flags.csv',index=False)
    eligible=d[d.method.eq('corrected_cv')]
    stats={'n_archival_replay':len(d),'n_sim':len(sim),'n_real':len(real),'n_eligible':len(eligible),'n_carried':sum(d.method.eq('cached_upstream')),
      'n_errors':sum(d.p13b_status.eq('error')),'n_unevaluable':sum(d.p13b_status.eq('unevaluable')),
      'n_changed_flags':len(changed),'n_recovered':int((~flag(sim,'p13_screened')&flag(sim,'p13b_screened')).sum()),
      'n_lost':int((flag(sim,'p13_screened')&~flag(sim,'p13b_screened')).sum()),
      'n_nonellis_clusters':sim[sim.truth.ne('ellis')].source_id.nunique(),
      'event_zero_upper95_pct':100*(1-0.05**(1/sum(sim.truth.ne('ellis')))),
      'cluster_zero_upper95_pct':100*(1-0.05**(1/sim[sim.truth.ne('ellis')].source_id.nunique())),
      'new_transfer_n':0 if tr is None else len(tr),'new_fresh_n':0 if fresh is None else len(fresh)}
    (V/'summary.json').write_text(json.dumps(stats,indent=2,default=lambda x:int(x) if isinstance(x,np.integer) else float(x))+'\n')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','savefig.dpi':180})
    names={'p12b_screened':'P12b','p13_screened':'P13','p13b_screened':'P13b','p13b_strict_screened':'P13b strict'}
    colors=['#8595ac','#d97a32','#087c83','#246651']
    fig,ax=plt.subplots(figsize=(9,4.5))
    co=['combined','F13-F18','F19-F24'];positions=np.arange(3);width=.18
    for j,col in enumerate(COLS):
        g=ratesdf[ratesdf.detector.eq(col)].set_index('cohort').loc[co]
        y=100*g.ellis_flags/g.n_ellis
        x=positions+(j-1.5)*width
        bars=ax.bar(x,y,width,color=colors[j],label=names[col])
        ax.bar_label(bars,labels=[f'{k}/{n}' for k,n in zip(g.ellis_flags,g.n_ellis)],padding=3,fontsize=8)
    ax.set_xticks(positions,['Combined retrospective','F13–F18','F19–F24']);ax.set_ylabel('Ellis recovery (%)');ax.set_ylim(0, max(33,ax.get_ylim()[1]+3));ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,1.12),frameon=False);ax.grid(axis='y',alpha=.2)
    fig.tight_layout();fig.savefig(R/'Phase13b_Recovery.png');plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(10,4.5))
    for ax,col,threshold in [(axs[0],'null_gap',9),(axs[1],'point_gap',-9)]:
        xy=eligible.dropna(subset=[f'p13_cv_{col}',f'p13b_cv_{col}'])
        for label,gr in xy.groupby(xy.truth.eq('ellis')):
            ax.scatter(gr[f'p13_cv_{col}'],gr[f'p13b_cv_{col}'],label='Ellis' if label else 'Nuisance or real',c='#087c83' if label else '#d97a32',s=14,alpha=.7)
        points=np.r_[xy[f'p13_cv_{col}'],xy[f'p13b_cv_{col}']]
        mn,mx=points.min(),points.max();ax.plot([mn,mx],[mn,mx],c='gray',lw=1,ls=':');ax.axvline(threshold,ls='--',lw=1,c='#335');ax.axhline(threshold,ls='--',lw=1,c='#335');ax.set_xscale('symlog',linthresh=10);ax.set_yscale('symlog',linthresh=10);ax.set_xlabel('Phase 13 gap');ax.set_ylabel('Phase 13b gap');ax.set_title(('Null' if col=='null_gap' else 'Point')+' vs Ellis held-out AL');ax.grid(alpha=.15)
    axs[0].legend(frameon=False,fontsize=8);fig.tight_layout();fig.savefig(R/'Phase13b_CV_Comparison.png');plt.close(fig)
    # All records and gate-stage outcome of those actually refitted.
    fig,ax=plt.subplots(figsize=(8,4.5))
    counts=eligible.p13b_status.value_counts().sort_values()
    ax.barh(counts.index,counts.values,color='#087c83');ax.bar_label(ax.containers[0],padding=4);ax.set_xlabel('Eligible records refitted');ax.set_title('Corrected cascade outcomes (all eligible records)');ax.set_xlim(0,counts.max()*1.15);ax.grid(axis='x',alpha=.2)
    fig.tight_layout();fig.savefig(R/'Phase13b_Gate_Attrition.png');plt.close(fig)
    # Witness results
    rows=[json.loads(x[x.index('{'):]) for x in (V/'tests.log').read_text().splitlines() if 'old_max_change_mas' in x]
    if rows:
        w=rows[0];fig,ax=plt.subplots(figsize=(7,4));x=np.arange(2)
        a=ax.bar(x-.18,[w['old_max_change_mas'][k] for k in ['point','ellis']],.36,label='P13',color='#d97a32')
        b=ax.bar(x+.18,[w['new_max_change_mas'][k] for k in ['point','ellis']],.36,label='P13b',color='#087c83')
        ax.bar_label(a,fmt='%.3f');ax.bar_label(b,fmt='%.3f');ax.set_xticks(x,['Point lens','Ellis wormhole']);ax.set_ylabel('Maximum prediction change (mas)');ax.set_title('Excluded-AL perturbation regression test');ax.legend(frameon=False);ax.set_ylim(0,5)
        fig.tight_layout();fig.savefig(R/'Phase13b_Leakage_Test.png');plt.close(fig)
    print(ratesdf.to_string(index=False));print(boot.to_string(index=False));print(stats)
if __name__=='__main__':main()
