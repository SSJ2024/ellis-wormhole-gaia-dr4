"""Read the original Gaia DR4 DATAMODEL_GAIA CSVs and keep flags/IDs."""
from pathlib import Path
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
SID='4511290951726598656'
DAY_NS=86400*10**9
TREF=7.5*365.25
RAW=ROOT/'01_data/raw'; OUT=ROOT/'01_data/derived'

def read(name):
    df=pd.read_csv(RAW/name,dtype={'source_id':str,'transit_id':str,'solution_id':str})
    assert set(df.source_id)=={SID}
    if 'transit_id' in df: assert not df.transit_id.duplicated().any()
    return df

def arr(s,typ=float):
    if pd.isna(s): return np.full(10,np.nan) if typ==float else np.zeros(10,dtype=bool)
    vals=s.strip('()[]').split(',')
    if len(vals)!=10: raise ValueError(s)
    if typ==bool: return np.array([v.strip().lower()=='true' for v in vals])
    return np.array([float(v.strip()) if v.strip().lower() not in ('','null','none') else np.nan for v in vals])

def matrix(a):
    x=(a.t_native.to_numpy()-TREF)/365.25
    return np.column_stack([a.sin,a.cos,x*a.sin,x*a.cos,a.parallax_factor_al])

def fit_agis(a):
    m=a.agis & (a.ccd>0) & np.isfinite(a.w)&np.isfinite(a.sigma)&(a.sigma>0)&np.isfinite(a.t_native)&np.isfinite(a.sin)&np.isfinite(a.cos)&np.isfinite(a.parallax_factor_al)
    b=a.loc[m]; X=matrix(b); err=np.hypot(b.sigma,b.excess_noise); coef=np.linalg.lstsq(X/err.to_numpy()[:,None],b.w/err,rcond=None)[0]
    return coef, len(b)

def main():
    aa=read('epoch_astrometry.csv'); pp=read('epoch_photometry.csv'); src=read('source.csv').iloc[0]
    rows=[]
    for r in aa.itertuples(index=False):
        t=arr(r.obs_time_tcb)/DAY_NS; tb=t+r.obs_time_bary_corr/DAY_NS
        phi=np.deg2rad(arr(r.scan_pos_angle)); w=arr(r.centroid_pos_al); sig=arr(r.centroid_pos_error_al); flag=arr(r.ccd_proc_flags); agis=arr(r.used_by_agis_al,bool)
        tf=int(r.transit_proc_flags)&65535
        clean_transit=not(bool(tf&32768) or (tf>>4&7)==0 or not np.isfinite(r.obs_time_bary_corr) or r.multipeak or r.blended)
        for i in range(10):
            cf=int(flag[i])&65535 if np.isfinite(flag[i]) else 65535
            clean=clean_transit and i>0 and (cf&15) in (0,4,9) and not(cf&(32|1024)) and np.isfinite([tb[i],phi[i],w[i],sig[i],r.parallax_factor_al,r.parallax_factor_ac]).all() and sig[i]>0 and abs(w[i])<1e5
            rows.append(dict(transit_id=r.transit_id,ccd=i,t_native=t[i],t=tb[i],w=w[i],sigma=sig[i],sin=np.sin(phi[i]),cos=np.cos(phi[i]),scan_deg=np.rad2deg(phi[i]),parallax_factor_al=r.parallax_factor_al,parallax_factor_ac=r.parallax_factor_ac,excess_noise=r.agis_source_excess_noise,agis=agis[i],transit_flag=tf,ccd_flag=cf,clean=clean))
    a=pd.DataFrame(rows); coef,n=fit_agis(a)
    clean=a[a.clean].copy()
    # 5 sigma raw AL residual clipping (paper-like; no AGIS mask for lensing)
    residual=clean.w.to_numpy()-matrix(clean)@coef
    scatter=np.std(residual,ddof=1); clean=clean.loc[np.abs(residual-np.median(residual))<=5*scatter].copy()
    a['selected']=a.index.isin(clean.index)
    a.to_csv(OUT/'astrometry_ccd.csv',index=False)
    transit=[]
    for tr,g in clean.groupby('transit_id'):
        wt=1/g.sigma.to_numpy()**2; wt/=wt.sum(); row={k:np.dot(wt,g[k]) for k in ['t','t_native','w','sin','cos','parallax_factor_al','parallax_factor_ac']}; row['sigma']=1/np.sqrt(np.sum(1/g.sigma**2));row['n_ccd']=len(g);row['transit_id']=tr;row['scan_deg']=np.rad2deg(np.arctan2(row['sin'],row['cos']));row['p_e']=row['parallax_factor_al']*row['sin']-row['parallax_factor_ac']*row['cos'];row['p_n']=row['parallax_factor_al']*row['cos']+row['parallax_factor_ac']*row['sin'];transit.append(row)
    atrans=pd.DataFrame(transit).sort_values('t');atrans.to_csv(OUT/'astrometry_transit.csv',index=False)
    p=pp.merge(atrans[['transit_id','t','p_e','p_n']],on='transit_id',how='inner',validate='one_to_one')
    p['time_diff_s']=(p.g_obs_time-p.t)*86400
    p=p[np.isfinite(p.g_obs_time)&np.isfinite(p.g_flux)&np.isfinite(p.g_flux_error)&(p.g_flux>0)&(p.g_flux_error>0)&(p.g_n_obs>0)].copy()
    assert p.time_diff_s.abs().max()<90, p.time_diff_s.describe()
    p.to_csv(OUT/'photometry_transit.csv',index=False)
    # Independent CCD-photometry reconstruction using the selected astrometric AF mask.
    pc=read('epoch_photometry_ccd.csv')
    rec=[]
    for r in pc.itertuples(index=False):
        sel=clean.loc[clean.transit_id==r.transit_id,'ccd'].to_numpy(dtype=int)-1
        vals=[np.array([float(v) if v.strip().lower() not in ('null','none','') else np.nan for v in str(getattr(r,k)).strip('()[]').split(',')]) for k in ['af_obs_time','af_flux','af_flux_error']]
        if any(len(x)!=9 for x in vals): raise ValueError('Unexpected AF array length')
        t,f,e=[x[sel] for x in vals]; keep=np.isfinite(t)&np.isfinite(f)&np.isfinite(e)&(f>0)&(e>0)
        if keep.any():
            t,f,e=t[keep],f[keep],e[keep]; w=1/e**2
            rec.append(dict(transit_id=r.transit_id,g_obs_time=np.average(t,weights=w),g_flux=np.average(f,weights=w),g_flux_error=1/np.sqrt(w.sum()),g_n_obs=len(t)))
    pccd=pd.DataFrame(rec).merge(atrans[['transit_id','t','p_e','p_n']],on='transit_id',validate='one_to_one')
    pccd['time_diff_s']=(pccd.g_obs_time-pccd.t)*86400
    assert pccd.time_diff_s.abs().max()<90
    pccd.to_csv(OUT/'photometry_ccd_transit.csv',index=False)
    import json
    stats=dict(ccd_photometry_transits=len(pccd),ccd_photometry_measurements=int(pccd.g_n_obs.sum()),raw_photometry=len(pp),raw_astrometry=len(aa),retained_photometry=len(p),retained_astrometry=len(atrans),retained_ccds=len(clean),raw_matched_transits=len(set(pp.transit_id)&set(aa.transit_id)),max_matched_time_diff_seconds=float(p.time_diff_s.abs().max()),agis_ccds=n,agis_baseline_fit=dict(zip(['east_offset_mas','north_offset_mas','pmra_masyr','pmdec_masyr','parallax_mas'],coef.tolist())),catalogue={k:float(src[k]) for k in ['ra','dec','pmra','pmdec','parallax','ruwe','phot_g_mean_mag','astrometric_matched_transits','astrometric_n_good_obs_al']})
    (ROOT/'03_validation'/'ingest_summary.json').write_text(json.dumps(stats,indent=2));print(json.dumps(stats,indent=2))
if __name__=='__main__': main()
