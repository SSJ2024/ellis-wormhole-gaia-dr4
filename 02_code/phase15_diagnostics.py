"""Plot conventional survivors using frozen fitted predictions; visualization only."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import dev_fit as F
import phase8_detector as P8
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase15';D=ROOT/'01_data/phase13_hunt'
def plot_one(r):
    sid,trial=r['source_id'],r['trial'];F.D=D;s=F.Search(sid,1.,1.)
    ep=V/'evidence'/f'{sid}_{trial}';label=r['p15r_best_competitor']
    with np.load(ROOT/r['injection_path'],allow_pickle=False) as z:f=z['G_flux'];w=z['AL']
    q={k.removeprefix('p13b_uw_'):v for k,v in r.items() if k.startswith('p13b_uw_')}
    x=np.array([q['ellis_t0'],np.log(q['ellis_tE']),np.log(abs(q['ellis_u0'])),q['ellis_phi'],q['ellis_piE']]);_,_,u=F.track(s.tp,s.e,s.n,x,np.sign(q['ellis_u0']))
    mag,_=F.MODELS['ellis'](u);eg=q['ellis_base_flux']*(1+q['ellis_frac']*(mag-1))
    shift=P8.model_shift(s,q,'ellis');base=s.X@np.linalg.lstsq(s.Xw,w/s.sw,rcond=None)[0]
    ea=s.X@np.linalg.lstsq(s.Xw,(w-shift)/s.sw,rcond=None)[0]+shift
    chi=((f-eg)/s.sf)@((f-eg)/s.sf)+((w-ea)/s.sw)@((w-ea)/s.sw)
    np.testing.assert_allclose(chi,r['p13b_uw_ellis_chi2'],rtol=1e-6,atol=1e-6)
    cg=pd.read_csv(ep/(label+'_G.csv')).G_pred.to_numpy();ca=pd.read_csv(ep/(label+'_AL.csv')).AL_pred.to_numpy()
    fig,axs=plt.subplots(2,1,figsize=(9,6),sharex=True,layout='constrained')
    t0=min(s.tp.min(),s.ta.min());colors=['#2663a5','#b34f45']
    for ax,t,o,err,a,b,title,y in [
        (axs[0],s.tp,(f/s.fbase-1)*100,s.sf/s.fbase*100,(eg/s.fbase-1)*100,(cg/s.fbase-1)*100,'Injected photometry','Flux relative to base (%)'),
        (axs[1],s.ta,w-base,s.sw,ea-base,ca-base,'Along-scan astrometry (relative to common null fit)','AL residual (mas)')]:
        ii=np.argsort(t);ax.errorbar(t-t0,o,yerr=err,fmt='.',ms=4,color='#a3a3a3',alpha=.6,label='Synthetic observations')
        ax.plot(t[ii]-t0,a[ii],'o-',ms=3,color=colors[0],linewidth=1,label='Ellis fit')
        ax.plot(t[ii]-t0,b[ii],'o-',ms=3,color=colors[1],linewidth=1,label=label)
        ax.set_ylabel(y);ax.set_title(title,loc='left',fontsize=10);ax.grid(alpha=.15)
    axs[0].legend(loc='best',fontsize=8,ncols=3);axs[1].set_xlabel('Days from first observed epoch')
    fig.suptitle(f"Synthetic conventional survivor: {trial}\nGaia source {sid} | BIC conventional – Ellis = {r['p15r_bic_gap']:.2f}",fontsize=12)
    dest=V/f'FalseFlag_{sid}_{trial}.png';fig.savefig(dest,dpi=180);plt.close(fig);print(dest.name)
def main():
    d=pd.read_csv(V/'scores.csv',dtype={'source_id':str},low_memory=False)
    for r in d[d.truth.ne('ellis')&d.p15r_screened.eq(True)].to_dict('records'):plot_one(r)
if __name__=='__main__':main()
