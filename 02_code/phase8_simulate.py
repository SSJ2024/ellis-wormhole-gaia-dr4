"""Fresh finite-source CCD-aware matched injections on all 21 Phase7 stable cadences."""
import argparse,concurrent.futures as cf,hashlib,json,time
import numpy as np,pandas as pd
import dev_fit as F
from finite_source import disk
from phase4_physics import theta_mas,MAS,PC,RSUN
from phase6_develop import draw_until
from phase6_wide import Wide
from phase8_detector import ROOT,V,ccd_data,quality_tables,convert_shift,reference,screen,visits,match
DAT=ROOT/'01_data/phase7';SEED=826261226
def draw():
    F.D=DAT
    d=pd.read_csv(DAT/'sample.csv',dtype={'source_id':str});scores=pd.read_csv(ROOT/'03_validation/phase7/scores.csv',dtype={'source_id':str})
    d=d[(d.group=='stable')&d.source_id.isin(scores.source_id)].sort_values('source_id').reset_index(drop=True)
    assert len(d)==21 and d.source_id.is_unique
    draws=[];nuis=[]
    for i,row in enumerate(d.itertuples(index=False)):
        sid=row.source_id;p,a=F.load(sid);rng=np.random.default_rng(SEED+i)
        for k in [5,6]:
            rad=10**rng.uniform(k,k+1);ds=draw_until(rng,lambda:rng.gamma(3,2),.5,12);dl=ds*draw_until(rng,lambda:rng.beta(2,2),.1,.9)
            speed=draw_until(rng,lambda:rng.rayleigh(100),10,400);giant=rng.random()<.25;rr=10**rng.uniform(*np.log10([3,30] if giant else [.6,2]))
            theta=theta_mas(rad,dl,ds);te=theta*MAS*dl*1000*PC/(speed*1000*86400);pie=(1/dl-1/ds)/theta;rho=rr*RSUN/(ds*1000*PC)/(theta*MAS)
            draws.append(dict(source_id=sid,field=row.field,trial=str(k),log10_radius_lower=k,radius_km=rad,Ds_kpc=ds,Dl_kpc=dl,speed_kms=speed,stellar_radius_rsun=rr,rho=rho,source_fraction=rng.uniform(.35,1),true_t0=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),true_tE=te,true_thetaE=theta,true_piE=pie,true_u0=rng.choice([-1,1])*rng.uniform(.05,2),true_phi=rng.uniform(-np.pi,np.pi),old_in_bounds=10<=te<=500 and pie<=1 and theta<=20,wide_in_bounds=5<=te<=1000 and pie<=3 and theta<=40))
        vs=visits(a);v=int(rng.choice(np.unique(vs)))
        nuis.append(dict(source_id=sid,field=row.field,trial='visit',truth='visit_artifact',visit=v,offset_mas=rng.choice([-1,1])*rng.uniform(1,6),flux_fraction=rng.uniform(.03,.20)))
        nuis.append(dict(source_id=sid,field=row.field,trial='blend',truth='aperiodic_blend',t1=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),t2=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),duration1=rng.uniform(20,130),duration2=rng.uniform(20,130),amp1=rng.uniform(-.25,.25),amp2=rng.uniform(-.25,.25),blend_frac=rng.uniform(.4,.8),separation_mas=rng.uniform(5,40),orientation=rng.uniform(-np.pi,np.pi)))
    return pd.DataFrame(draws),pd.DataFrame(nuis),d
def signals(s,c,rec):
    truth=rec['truth']
    if truth in F.MODELS:
        x=np.array([rec['true_t0'],np.log(rec['true_tE']),np.log(abs(rec['true_u0'])),rec['true_phi'],rec['true_piE']]);sgn=np.sign(rec['true_u0']);frac=rec['source_fraction'];model=F.MODELS[truth]
        _,_,u=F.track(s.tp,s.e,s.n,x,sgn);mag,_=disk(u,rec['rho'],model);ratio=1+frac*(mag-1)
        ue,un,u=F.track(c.t.to_numpy(),c.p_e.to_numpy(),c.p_n.to_numpy(),x,sgn);ma,sc=disk(u,rec['rho'],model);weight=frac*ma/(1-frac+frac*ma);shift=rec['true_thetaE']*sc*(ue*c.sin.to_numpy()+un*c.cos.to_numpy())*weight
    elif truth=='visit_artifact':
        group=visits(s.a);ids=set(s.a.transit_id[group==rec['visit']]);ratio=np.where(s.p.transit_id.isin(ids),1+rec['flux_fraction'],1.)
        shift=np.where(c.transit_id.isin(ids),rec['offset_mas']*np.where(c.agis,1.,2.),0.)
    else:
        def var(t):return rec['amp1']*np.exp(-.5*((t-rec['t1'])/rec['duration1'])**2)+rec['amp2']*np.exp(-.5*((t-rec['t2'])/rec['duration2'])**2)
        frac=rec['blend_frac'];ratio=1+frac*var(s.tp);v=var(c.t.to_numpy());off=(frac*(1+v)/(1+frac*v)-frac)*rec['separation_mas'];shift=off*(np.cos(rec['orientation'])*c.sin.to_numpy()+np.sin(rec['orientation'])*c.cos.to_numpy())
    assert np.isfinite(ratio).all() and (ratio>0).all() and np.isfinite(shift).all()
    return ratio,np.asarray(shift)
def worker(job):
    sid,rec,nuis=job;F.D=DAT;s=F.Search(sid,1.,1.);c=ccd_data(s,DAT,sid);W=Wide(s);pq,aq=quality_tables(s,c)
    out=[]
    for r in [dict(**z,truth=truth) for z in rec for truth in F.MODELS]+nuis:
        ratio,shift=signals(s,c,r);f=s.ft+s.fbase*(ratio-1);alshift=convert_shift(c,shift,s.a.transit_id);w=s.wa+alshift
        stem=V/'injections'/f"{sid}_{r['trial']}_{r['truth']}"
        pd.DataFrame(dict(transit_id=s.p.transit_id,time=s.tp,flux=f,error=s.sf,ratio=ratio)).to_csv(str(stem)+'_phot.csv',index=False)
        pd.DataFrame(dict(transit_id=s.a.transit_id,time=s.ta,al=w,error=s.sw,shift=alshift)).to_csv(str(stem)+'_ast.csv',index=False)
        # Keep actual flags and all selected CCD contributions for exact replay.
        pd.DataFrame(dict(transit_id=c.transit_id,ccd=c.ccd,agis=c.agis,shift=shift)).to_csv(str(stem)+'_ccd_shift.csv',index=False)
        res,q=reference(s,sid,f,w,DAT,W)
        z=screen(s,sid,f,w,c,shift,q,res,DAT,V/'evidence'/f"{sid}_{r['trial']}_{r['truth']}")
        row=dict(**r,n_transits=len(s.p),n_agis_transits=len(aq),agis_ccd_fraction=float(c.agis.mean()),min_ratio=float(ratio.min()),max_shift_mas=float(np.max(abs(alshift))),**res,**z)
        out.append(row)
    return out
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=5);args=ap.parse_args()
    d,n,cohort=draw()
    for frame,path in [(d,V/'draws.csv'),(n,V/'nuisance_draws.csv'),(cohort,V/'simulation_cadences.csv')]:
        if path.exists():pd.testing.assert_frame_equal(frame,pd.read_csv(path,dtype={'source_id':str,'trial':str,'phot_variable_best_class':object}),check_exact=False,rtol=1e-12,atol=1e-12)
        else:frame.to_csv(path,index=False)
    (V/'draws_manifest.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [V/'draws.csv',V/'nuisance_draws.csv',V/'simulation_cadences.csv']},indent=2))
    assert len(d)==42 and len(n)==42
    path=V/'injection_scores.csv';rows=pd.read_csv(path,dtype={'source_id':str,'trial':str,'old_drop_transit':str,'wide_drop_transit':str}).to_dict('records') if path.exists() else [];done={r['source_id'] for r in rows}
    assert len(rows)==len(done)*6
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        fs=[pool.submit(worker,(sid,g.to_dict('records'),n[n.source_id==sid].to_dict('records'))) for sid,g in d.groupby('source_id') if sid not in done]
        for fut in cf.as_completed(fs):
            r=fut.result();rows.extend(r);tmp=path.with_suffix('.tmp');pd.DataFrame(rows).to_csv(tmp,index=False);tmp.replace(path)
            print('INJECTIONS',len(rows),r[0]['source_id'],[(x['truth'],x['wide_after_orbit'],x['quality_screened'],x['predictive_screened']) for x in r],flush=True)
    assert len(rows)==126
if __name__=='__main__':main()
