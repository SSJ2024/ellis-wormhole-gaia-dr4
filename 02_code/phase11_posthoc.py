"""Draw post-hoc diagnostics, then query counterparts for tier >=3, never change ranking."""
import concurrent.futures as cf, json, urllib.parse, urllib.request, hashlib, io
from pathlib import Path
import pandas as pd
import numpy as np
import phase10_real_diagnostic as P
from dev_fit import ROOT
V=ROOT/'03_validation/phase11';D=ROOT/'01_data/phase11'
# phase10 diagnostic plot filenames are hardcoded; direct output into phase11 temp
# to prevent overwriting any previous results, then relabel.
O=V/'real/diagnostic_figures';O.mkdir(exist_ok=True)
P.D=D;P.V=V;P.O=O
def query(r,label,url,q):
    st=V/'real'/str(r.source_id)/'external';st.mkdir(parents=True,exist_ok=True);p=st/(label+'.csv')
    u=url+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    log=dict(source_id=str(r.source_id),label=label,url=u,query=q)
    try:
        with urllib.request.urlopen(u,timeout=60) as f:raw=f.read();log['http']=f.status
        d=pd.read_csv(io.BytesIO(raw),dtype=str);assert len(d.columns)>1;p.write_bytes(raw)
        log.update(status='ok',n=len(d),path=str(p.relative_to(ROOT)),sha256=hashlib.sha256(raw).hexdigest())
    except Exception as e:log.update(status='failed',error=repr(e))
    print('EXTERNAL',r.source_id,label,log['status'],log.get('n'),flush=True);return log
def main():
    ranks=pd.read_csv(V/'real/candidate_ranking.csv',dtype={'source_id':str})
    # Existing function recreates orbit fit; all scientifically meaningful flags must have an orbit result.
    # For each flagged source, compute model fit comparison independently without hardcoded classification labels.
    import dev_fit as F
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from phase6_wide import wide_evidence
    from phase6_orbit import Orbit
    scores=pd.read_csv(V/'real/scores.csv',dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str},low_memory=False).set_index('source_id')
    rows=[];errors=[]
    for rec in ranks[ranks.tier.ge(1)].itertuples():
        sid=rec.source_id;r=scores.loc[sid].to_dict();F.D=D;s=F.Search(sid,1.,1.);dat=V/'real'/sid;dat.mkdir(exist_ok=True)
        try:
            q={k[5:]:v for k,v in r.items() if k.startswith('wide_')};e=wide_evidence(s,s.ft,s.wa,q);e.to_csv(dat/'posthoc_wide_evidence.csv',index=False)
            null=s.X@np.linalg.lstsq(s.Xw,s.wa/s.sw,rcond=None)[0];phot={};ast={}
            for name,m in F.MODELS.items():
                x=np.array([q[name+'_t0'],np.log(q[name+'_tE']),np.log(abs(q[name+'_u0'])),q[name+'_phi'],q[name+'_piE']]);sgn=np.sign(q[name+'_u0']);frac=q[name+'_frac']
                _,_,u=F.track(s.tp,s.e,s.n,x,sgn);ma,_=m(u);phot[name]=q[name+'_base_flux']*(1+frac*(ma-1))
                ue,un,u=F.track(s.ta,s.ae,s.an,x,sgn);ma,sc=m(u);weight=frac*ma/(1-frac+frac*ma);shift=q[name+'_thetaE']*sc*(ue*s.s+un*s.c)*weight
                ast[name]=s.X@np.linalg.lstsq(s.Xw,(s.wa-shift)/s.sw,rcond=None)[0]+shift
            orb=Orbit(s);replay=orb.fit(s.ft,s.wa);np.testing.assert_allclose(replay['orbit_chi2'],r['orbit_chi2'],rtol=1e-7,atol=1e-7)
            f=1/replay['orbit_period_days'];tp=s.tp-orb.tref;ta=s.ta-orb.tref
            G=np.column_stack([np.ones(len(tp)),np.cos(2*np.pi*f*tp),np.sin(2*np.pi*f*tp)])
            B=np.column_stack([np.cos(2*np.pi*f*ta)*s.s,np.sin(2*np.pi*f*ta)*s.s,np.cos(2*np.pi*f*ta)*s.c,np.sin(2*np.pi*f*ta)*s.c])
            phot['orbit']=G@np.linalg.lstsq(G/s.sf[:,None],s.ft/s.sf,rcond=None)[0];M=np.column_stack([s.X,B]);ast['orbit']=M@np.linalg.lstsq(M/s.sw[:,None],s.wa/s.sw,rcond=None)[0]
            np.testing.assert_allclose(np.sum(((s.ft-phot['orbit'])/s.sf)**2)+np.sum(((s.wa-ast['orbit'])/s.sw)**2),replay['orbit_chi2'],rtol=1e-7,atol=1e-7)
            pd.DataFrame(dict(transit_id=s.p.transit_id,time=s.tp,flux=s.ft,error=s.sf,**phot)).to_csv(dat/'posthoc_photometry_fits.csv',index=False)
            pd.DataFrame(dict(transit_id=s.a.transit_id,time=s.ta,al=s.wa,error=s.sw,null=null,**ast)).to_csv(dat/'posthoc_astrometry_fits.csv',index=False)
            row=dict(source_id=sid,tier=int(rec.tier),field=rec.field,group=rec.group,n_matched=len(s.p),wide_delta=r['wide_delta'],wide_point_chi2=r['wide_point_chi2'],wide_ellis_chi2=r['wide_ellis_chi2'],wide_ellis_at_bound=bool(r['wide_ellis_at_bound']),**replay,orbit_minus_wide_ellis=replay['orbit_chi2']-r['wide_ellis_chi2']);rows.append(row)
            fig,ax=plt.subplots(2,1,figsize=(10,6.2),sharex=True);scale=np.median(s.ft)
            ax[0].errorbar(s.tp,s.ft/scale,s.sf/scale,fmt='.',color='#556b80',alpha=.7,label='Gaia G');ax[1].errorbar(s.ta,s.wa-null,s.sw,fmt='.',color='#556b80',alpha=.7,label='Observed minus astrometric null')
            for name,color,marker in [('point','#ca8e40','+'),('ellis','#2469b2','x'),('orbit','#188575','1')]:
                lab={'point':'Point lens','ellis':'Ellis lens','orbit':'Periodic competitor'}[name];ax[0].scatter(s.tp,phot[name]/scale,color=color,marker=marker,s=20,label=lab);ax[1].scatter(s.ta,ast[name]-null,color=color,marker=marker,s=20,label=lab)
            ax[0].set_ylabel('G flux / median');ax[1].set_ylabel('AL residual (mas)');ax[1].set_xlabel('Gaia epoch time (days)')
            for a in ax:a.grid(alpha=.18);a.spines[['top','right']].set_visible(False);a.legend(frameon=False,ncol=2,fontsize=8)
            fig.suptitle(f'Phase 11 | Gaia {sid} · ranking tier {rec.tier}',weight='bold');fig.text(.5,.015,f"Wide Δχ² {r['wide_delta']:.2f} | Ellis χ² {r['wide_ellis_chi2']:.2f} | orbit χ² {replay['orbit_chi2']:.2f} | descriptive only",ha='center',fontsize=9);fig.tight_layout(rect=[0,.05,1,.95]);fig.savefig(O/f'Phase11_Real_Diagnostic_{sid}.png',dpi=160,bbox_inches='tight');plt.close(fig)
            print('DIAGNOSTIC',sid,rec.tier,flush=True)
        except Exception as exc:errors.append(dict(source_id=sid,error=repr(exc)));print('DIAGNOSTIC ERROR',sid,repr(exc),flush=True)
    pd.DataFrame(rows,columns=list(rows[0]) if rows else ['source_id','tier']).to_csv(V/'real/posthoc_comparison.csv',index=False)
    (V/'real/posthoc_errors.json').write_text(json.dumps(errors,indent=2))
    jobs=[]
    for r in ranks[ranks.tier.ge(3)].itertuples():
        ra,dec,sid=float(r.ra),float(r.dec),str(r.source_id);rd=10/3600
        esa='https://gea.esac.esa.int/tap-server/tap/sync?';sim='https://simbad.cds.unistra.fr/simbad/sim-tap/sync?'
        jobs += [(r,'gaia_source',esa,f'SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,astrometric_excess_noise,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ipd_frac_multi_peak,ipd_frac_odd_win,matched_obs_with_multi_peak,matched_obs_with_blended_peaks,phot_variable_flag,phot_variable_best_class FROM gaiadr4.gaia_source WHERE source_id={sid}'),(r,'gaia_neighbours',esa,f"SELECT TOP 40 source_id,ra,dec,phot_g_mean_mag,ruwe,phot_variable_flag,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS separation_arcsec FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{rd})) ORDER BY separation_arcsec"),(r,'simbad',sim,f"SELECT TOP 30 main_id,otype,ra,dec,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS separation_arcsec FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{rd})) ORDER BY separation_arcsec")]
    logs=[]
    with cf.ThreadPoolExecutor(max_workers=3) as ex:
        for fut in cf.as_completed([ex.submit(query,*j) for j in jobs]):logs.append(fut.result())
    (V/'real/external_manifest.json').write_text(json.dumps(logs,indent=2));print('VETTING_DONE',len(rows),len(logs),flush=True)
if __name__=='__main__':main()
