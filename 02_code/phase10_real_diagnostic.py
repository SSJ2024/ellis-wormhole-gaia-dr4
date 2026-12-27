"""Descriptive posthoc diagnostics for original-only or expanded real-source flags.
No classification changes; models and score gates are inherited unchanged.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import dev_fit as F
from phase6_wide import wide_evidence
from phase6_orbit import Orbit
ROOT=F.ROOT;D=ROOT/'01_data/phase10';V=ROOT/'03_validation/phase10';O=ROOT/'04_results'
def main():
    z=pd.read_csv(V/'real/scores.csv',dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str})
    meta=pd.read_csv(D/'sample.csv',dtype={'source_id':str})
    rows=[]
    for r in z[z.old_final_flag|z.wide_after_orbit].to_dict('records'):
        sid=r['source_id'];F.D=D;s=F.Search(sid,1.,1.);dat=V/'real'/sid;dat.mkdir(exist_ok=True)
        q={k[5:]:v for k,v in r.items() if k.startswith('wide_')};e=wide_evidence(s,s.ft,s.wa,q)
        e.to_csv(dat/'posthoc_wide_evidence.csv',index=False)
        null=s.X @ np.linalg.lstsq(s.Xw,s.wa/s.sw,rcond=None)[0];phot={};ast={}
        for name,m in F.MODELS.items():
            x=np.array([q[name+'_t0'],np.log(q[name+'_tE']),np.log(abs(q[name+'_u0'])),q[name+'_phi'],q[name+'_piE']]);sgn=np.sign(q[name+'_u0']);frac=q[name+'_frac']
            _,_,u=F.track(s.tp,s.e,s.n,x,sgn);ma,_=m(u);ff=q[name+'_base_flux']*(1+frac*(ma-1))
            ue,un,u=F.track(s.ta,s.ae,s.an,x,sgn);ma,sc=m(u);weight=frac*ma/(1-frac+frac*ma);shift=q[name+'_thetaE']*sc*(ue*s.s+un*s.c)*weight
            ww=s.X@np.linalg.lstsq(s.Xw,(s.wa-shift)/s.sw,rcond=None)[0]+shift
            phot[name]=ff;ast[name]=ww
        orb=Orbit(s);replay=orb.fit(s.ft,s.wa);np.testing.assert_allclose(replay['orbit_chi2'],r['orbit_chi2'],rtol=1e-7,atol=1e-7)
        f=1/replay['orbit_period_days'];tp=s.tp-orb.tref;ta=s.ta-orb.tref
        G=np.column_stack([np.ones(len(tp)),np.cos(2*np.pi*f*tp),np.sin(2*np.pi*f*tp)])
        B=np.column_stack([np.cos(2*np.pi*f*ta)*s.s,np.sin(2*np.pi*f*ta)*s.s,np.cos(2*np.pi*f*ta)*s.c,np.sin(2*np.pi*f*ta)*s.c])
        phot['orbit']=G@np.linalg.lstsq(G/s.sf[:,None],s.ft/s.sf,rcond=None)[0]
        M=np.column_stack([s.X,B]);ast['orbit']=M@np.linalg.lstsq(M/s.sw[:,None],s.wa/s.sw,rcond=None)[0]
        np.testing.assert_allclose(np.sum(((s.ft-phot['orbit'])/s.sf)**2)+np.sum(((s.wa-ast['orbit'])/s.sw)**2),replay['orbit_chi2'],rtol=1e-7,atol=1e-7)
        pd.DataFrame(dict(transit_id=s.p.transit_id,time=s.tp,flux=s.ft,error=s.sf,**phot)).to_csv(dat/'posthoc_photometry_fits.csv',index=False)
        pd.DataFrame(dict(transit_id=s.a.transit_id,time=s.ta,al=s.wa,error=s.sw,null=null,**ast)).to_csv(dat/'posthoc_astrometry_fits.csv',index=False)
        src=meta[meta.source_id==sid].iloc[0]
        row=dict(source_id=sid,field=src.field,group=src.group,ruwe=float(src.ruwe),n_matched=len(s.p),original_delta=r['old_delta'],wide_delta=r['wide_delta'],old_ellis_chi2=r['old_ellis_chi2'],wide_point_chi2=r['wide_point_chi2'],wide_ellis_chi2=r['wide_ellis_chi2'],wide_ellis_at_bound=bool(r['wide_ellis_at_bound']),wide_ellis_thetaE=r['wide_ellis_thetaE'],**replay,orbit_minus_wide_ellis=replay['orbit_chi2']-r['wide_ellis_chi2'],classification='original_only_rejected_by_wide' if not r['wide_after_orbit'] else 'reference_flag')
        rows.append(row)
        fig,ax=plt.subplots(2,1,figsize=(11,6.7),sharex=True);scale=np.median(s.ft)
        ax[0].errorbar(s.tp,s.ft/scale,s.sf/scale,fmt='.',color='#526477',alpha=.75,label='Gaia G')
        ax[1].errorbar(s.ta,s.wa-null,s.sw,fmt='.',color='#526477',alpha=.75,label='Observed minus astrometric null')
        for name,color,marker in [('point','#c38a37','+'),('ellis','#276bb4','x'),('orbit','#168775','1')]:
            lab={'point':'Expanded point lens','ellis':'Expanded Ellis lens','orbit':'Periodic orbital-motion competitor'}[name]
            ax[0].scatter(s.tp,phot[name]/scale,color=color,marker=marker,s=20,label=lab)
            ax[1].scatter(s.ta,ast[name]-null,color=color,marker=marker,s=20,label=lab)
        ax[0].set_ylabel('G flux / median');ax[1].set_ylabel('AL minus null (mas)');ax[1].set_xlabel('Gaia epoch time (days)')
        for a in ax:a.grid(alpha=.18);a.spines[['top','right']].set_visible(False);a.legend(frameon=False,ncol=2,fontsize=8)
        fig.suptitle(f'Phase 10 | Original-only flag: Gaia {sid}',fontsize=14,weight='bold');fig.text(.5,.015,f"Expanded Δχ² = {r['wide_delta']:.2f} (required 15) • Ellis χ² = {r['wide_ellis_chi2']:.2f} • orbit χ² = {replay['orbit_chi2']:.2f} • descriptive, not a confirmed binary or wormhole",ha='center',fontsize=9)
        fig.tight_layout(rect=[0,.04,1,.96]);fig.savefig(O/f'Phase10_Real_Diagnostic_{sid}.png',dpi=180,bbox_inches='tight');plt.close(fig)
    pd.DataFrame(rows).to_csv(V/'real'/'posthoc_original_flags.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
if __name__=='__main__':main()
