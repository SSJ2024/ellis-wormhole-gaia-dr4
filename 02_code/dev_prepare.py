"""Generalize the Week 1 data ingest to independent Gaia sources."""
import json,traceback
import pandas as pd,numpy as np
from pathlib import Path
from prepare import arr,fit_agis,matrix,DAY_NS,ROOT
D=ROOT/'01_data/development';R=D/'raw';O=D/'derived'
def process(sid):
    path=R/sid; out=O/sid;out.mkdir(parents=True,exist_ok=True)
    aa=pd.read_csv(path/'epoch_astrometry.csv',dtype={'source_id':str,'transit_id':str,'solution_id':str});pp=pd.read_csv(path/'epoch_photometry.csv',dtype={'source_id':str,'transit_id':str,'solution_id':str})
    for tab in [aa,pp]: assert set(tab.source_id)=={sid} and not tab.transit_id.duplicated().any()
    rows=[]
    for r in aa.itertuples(index=False):
        t=arr(r.obs_time_tcb)/DAY_NS;tb=t+r.obs_time_bary_corr/DAY_NS
        phi=np.deg2rad(arr(r.scan_pos_angle));w=arr(r.centroid_pos_al);sig=arr(r.centroid_pos_error_al);flag=arr(r.ccd_proc_flags);agis=arr(r.used_by_agis_al,bool)
        tf=int(r.transit_proc_flags)&65535
        clean_transit=not(bool(tf&32768) or (tf>>4&7)==0 or not np.isfinite(r.obs_time_bary_corr) or r.multipeak or r.blended)
        for i in range(10):
            cf=int(flag[i])&65535 if np.isfinite(flag[i]) else 65535
            clean=clean_transit and i>0 and (cf&15) in (0,4,9) and not(cf&(32|1024)) and np.isfinite([tb[i],phi[i],w[i],sig[i],r.parallax_factor_al,r.parallax_factor_ac]).all() and sig[i]>0 and abs(w[i])<1e5
            rows.append(dict(transit_id=r.transit_id,ccd=i,t_native=t[i],t=tb[i],w=w[i],sigma=sig[i],sin=np.sin(phi[i]),cos=np.cos(phi[i]),scan_deg=np.rad2deg(phi[i]),parallax_factor_al=r.parallax_factor_al,parallax_factor_ac=r.parallax_factor_ac,excess_noise=r.agis_source_excess_noise,agis=agis[i],transit_flag=tf,ccd_flag=cf,clean=clean))
    a=pd.DataFrame(rows);coef,n=fit_agis(a)
    clean=a[a.clean].copy();assert n>5 and len(clean)>5
    residual=clean.w.to_numpy()-matrix(clean)@coef;scatter=np.std(residual,ddof=1);clean=clean.loc[np.abs(residual-np.median(residual))<=5*scatter].copy();a['selected']=a.index.isin(clean.index)
    a.to_csv(out/'astrometry_ccd.csv',index=False)
    transit=[]
    for tr,g in clean.groupby('transit_id'):
        wt=1/g.sigma.to_numpy()**2;wt/=wt.sum();row={k:np.dot(wt,g[k]) for k in ['t','t_native','w','sin','cos','parallax_factor_al','parallax_factor_ac']};row['sigma']=1/np.sqrt(np.sum(1/g.sigma**2));row['n_ccd']=len(g);row['transit_id']=tr;row['scan_deg']=np.rad2deg(np.arctan2(row['sin'],row['cos']));row['p_e']=row['parallax_factor_al']*row['sin']-row['parallax_factor_ac']*row['cos'];row['p_n']=row['parallax_factor_al']*row['cos']+row['parallax_factor_ac']*row['sin'];transit.append(row)
    atrans=pd.DataFrame(transit).sort_values('t'); p=pp.merge(atrans[['transit_id','t','p_e','p_n']],on='transit_id',validate='one_to_one');p['time_diff_s']=(p.g_obs_time-p.t)*86400
    p=p[np.isfinite(p.g_obs_time)&np.isfinite(p.g_flux)&np.isfinite(p.g_flux_error)&(p.g_flux>0)&(p.g_flux_error>0)&(p.g_n_obs>0)&(p.time_diff_s.abs()<90)].sort_values('g_obs_time').copy()
    # Both channels get identical matched-transit selection so no quality filter uses fitted lens shape.
    atrans=atrans[atrans.transit_id.isin(p.transit_id)].copy();assert len(atrans)==len(p)
    atrans.to_csv(out/'astrometry_transit.csv',index=False);p.to_csv(out/'photometry_transit.csv',index=False)
    return dict(source_id=sid,status='ok' if len(p)>=25 else 'too_few_transits',raw_photometry=len(pp),raw_astrometry=len(aa),matched_transits=len(p),selected_ccds=int(atrans.n_ccd.sum()),max_time_difference_seconds=float(p.time_diff_s.abs().max()),agis_ccds=n)
def main():
    sample=pd.read_csv(D/'sample.csv',dtype={'source_id':str});rows=[]
    for sid in sample.source_id:
        try: stats=process(sid)
        except Exception as e: stats=dict(source_id=sid,status='failure',error=repr(e))
        rows.append(stats);print(stats,flush=True)
    pd.DataFrame(rows).to_csv(D/'ingest_summary.csv',index=False)
if __name__=='__main__':main()
