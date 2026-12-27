"""Phase 10 predeclared independent-cadence matched physical and confound injections."""
import argparse, concurrent.futures as cf, hashlib,json, traceback
from pathlib import Path
import numpy as np,pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase9_detector as P9
import phase9_simulate as S9
import phase10_influence as P10
from phase4_physics import theta_mas,MAS,PC,RSUN
from phase6_develop import draw_until
from phase6_wide import Wide
ROOT=F.ROOT; V=ROOT/'03_validation/phase10'; DATA=ROOT/'01_data'
N_PER=13
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def prior_injections():
    ids=set()
    for p in (ROOT/'03_validation').rglob('*.csv'):
        if V in p.parents:continue
        if ('injections' in p.parts or 'injection' in p.name) and p.name.endswith('_phot.csv'):
            import re
            m=re.match(r'(\d{15,20})_',p.name)
            if m: ids.add(m[1])
        if any(x in p.name for x in ['draw','injection_scores','simulation_cadences','synthetic_confound_scores','blend_stress_scores','dev_scores','development_scores']) and 'predictions' not in p.name:
            try:ids.update(pd.read_csv(p,usecols=['source_id'],dtype={'source_id':str}).source_id.dropna())
            except (ValueError,KeyError):pass
    return ids

def complete(dat,sid):
    return all((dat/'raw'/sid/(x+'.csv')).is_file() for x in ['epoch_photometry','epoch_astrometry']) and all((dat/'derived'/sid/(x+'.csv')).is_file() for x in ['astrometry_ccd','astrometry_transit','photometry_transit'])
def cohort(which):
    prior=prior_injections()
    if which=='archive_transfer':
        d=pd.read_csv(DATA/'pilot/sample.csv',dtype={'source_id':str})
        d=d[d.group=='stable_control'].sort_values('source_id')
        sources=[]
        for r in d.to_dict('records'):
            sid=r['source_id']
            if sid in prior:continue
            dat=next((DATA/k for k in ['pilot','phase7_followup'] if complete(DATA/k,sid)),None)
            if dat is None:continue
            sources.append(dict(**r,cohort=which,data_dir=str(dat.relative_to(ROOT))))
    else:
        d=pd.read_csv(DATA/'phase10/sample.csv',dtype={'source_id':str})
        d=d[d.group.isin(['stable_standard','stable_challenge']) & ~d.previously_seen.astype(bool)].sort_values('source_id')
        ing=pd.read_csv(V/'real/ingest.csv',dtype={'source_id':str});eligible=set(ing.loc[ing.status=='ok','source_id'])
        sources=[dict(**r,cohort=which,data_dir='01_data/phase10') for r in d.to_dict('records') if r['source_id'] in eligible and r['source_id'] not in prior and complete(DATA/'phase10',r['source_id'])]
    frame=pd.DataFrame(sources)
    if len(frame):
        assert frame.source_id.is_unique and not set(frame.source_id)&prior
        for name in ['phot_variable_best_class']:
            if name in frame:frame[name]=frame[name].astype(object)
    return frame

def rng_for(sid):
    seed=int.from_bytes(hashlib.sha256(('phase10-fixed-seed-20261227:'+sid).encode()).digest()[:8],'big')
    return np.random.default_rng(seed)

def draws(coh):
    physical=[]; nuis=[]
    for row in coh.itertuples(index=False):
        sid=row.source_id;F.D=ROOT/row.data_dir;p,a=F.load(sid);rng=rng_for(sid);meta=dict(source_id=sid,cohort=row.cohort,data_dir=row.data_dir)
        for k in [5,6]:
          for rep in range(2):
            rad=10**rng.uniform(k,k+1);ds=draw_until(rng,lambda:rng.gamma(3,2),.5,12);dl=ds*draw_until(rng,lambda:rng.beta(2,2),.1,.9)
            speed=draw_until(rng,lambda:rng.rayleigh(100),10,400);giant=rng.random()<.25;rr=10**rng.uniform(*np.log10([3,30] if giant else [.6,2]))
            theta=theta_mas(rad,dl,ds);te=theta*MAS*dl*1000*PC/(speed*1000*86400);pie=(1/dl-1/ds)/theta;rho=rr*RSUN/(ds*1000*PC)/(theta*MAS)
            physical.append(dict(**meta,trial=f'r{k}_{rep}',log10_radius_lower=k,radius_km=rad,Ds_kpc=ds,Dl_kpc=dl,speed_kms=speed,stellar_radius_rsun=rr,rho=rho,source_fraction=rng.uniform(.35,1),true_t0=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),true_tE=te,true_thetaE=theta,true_piE=pie,true_u0=rng.choice([-1,1])*rng.uniform(.05,2),true_phi=rng.uniform(-np.pi,np.pi),old_in_bounds=10<=te<=500 and pie<=1 and theta<=20,wide_in_bounds=5<=te<=1000 and pie<=3 and theta<=40))
        vs=P8.visits(a);v=int(rng.choice(np.unique(vs)))
        nuis.append(dict(**meta,trial='visit',truth='visit_artifact',visit=v,offset_mas=rng.choice([-1,1])*rng.uniform(1,6),flux_fraction=rng.uniform(.03,.20)))
        nuis.append(dict(**meta,trial='blend',truth='aperiodic_blend',t1=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),t2=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),duration1=rng.uniform(20,130),duration2=rng.uniform(20,130),amp1=rng.uniform(-.25,.25),amp2=rng.uniform(-.25,.25),blend_frac=rng.uniform(.4,.8),separation_mas=rng.uniform(5,40),orientation=rng.uniform(-np.pi,np.pi)))
        width=rng.uniform(15,120);nuis.append(dict(**meta,trial='smooth',truth='multivisit_confound',t0=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),width=width,central_amp=rng.uniform(.02,.20),dip_depth=rng.uniform(.01,.06),offset_amp_mas=rng.uniform(.3,4),orientation=rng.uniform(-np.pi,np.pi),al_offset=rng.uniform(-width,width)))
        v1,v2=rng.choice(np.unique(vs),size=2,replace=False)
        nuis.append(dict(**meta,trial='double',truth='double_visit_artifact',visit1=int(v1),visit2=int(v2),offset1_mas=rng.choice([-1,1])*rng.uniform(1,6),offset2_mas=rng.choice([-1,1])*rng.uniform(1,6),flux1=rng.uniform(-.12,.20),flux2=rng.uniform(-.12,.20)))
        nuis.append(dict(**meta,trial='eclipse',truth='eclipse_blend',period_days=np.exp(rng.uniform(np.log(15),np.log(180))),phase=rng.uniform(0,1),duty=rng.uniform(.04,.18),depth=rng.uniform(.08,.50),blend_frac=rng.uniform(.4,.8),separation_mas=rng.uniform(5,40),orientation=rng.uniform(-np.pi,np.pi),epoch=float(p.g_obs_time.min())))
    return pd.DataFrame(physical),pd.DataFrame(nuis)

def signals(s,c,r):
    truth=r['truth']
    if truth=='double_visit_artifact':
        group=P8.visits(s.a);ratio=np.ones(len(s.p));shift=np.zeros(len(c))
        for k in [1,2]:
            ids=set(s.a.transit_id[group==int(r[f'visit{k}'])])
            ratio[s.p.transit_id.isin(ids)]+=r[f'flux{k}']
            shift+=np.where(c.transit_id.isin(ids),r[f'offset{k}_mas']*np.where(c.agis,1.,2.),0.)
    elif truth=='eclipse_blend':
        def var(t):
            phase=((t-r['epoch'])/r['period_days']-r['phase']+.5)%1-.5
            return -r['depth']*np.exp(-.5*(phase/r['duty'])**2)
        fr=r['blend_frac'];ratio=1+fr*var(s.tp);v=var(c.t.to_numpy())
        off=(fr*(1+v)/(1+fr*v)-fr)*r['separation_mas']
        shift=off*(np.cos(r['orientation'])*c.sin.to_numpy()+np.sin(r['orientation'])*c.cos.to_numpy())
    else:return S9.signals(s,c,r)
    assert np.isfinite(ratio).all() and (ratio>0).all() and np.isfinite(shift).all()
    return ratio,np.asarray(shift)

def oracle(s,c,r,z):
    if r['truth'] not in ['visit_artifact','double_visit_artifact'] or 'influence_top_visit' not in z:return {}
    group=P8.visits(s.a);idx=[int(r['visit'])] if r['truth']=='visit_artifact' else [int(r['visit1']),int(r['visit2'])]
    corrupted=set(s.a.transit_id[np.isin(group,idx)])
    _,a=P8.quality_tables(s,c);qgroup=P8.visits(a);qv=set(qgroup[a.transit_id.isin(corrupted)])
    return dict(oracle_corrupted_quality_visits=';'.join(map(str,sorted(qv))),oracle_top_hits_corrupted=bool(int(z['influence_top_visit']) in qv))

def worker(job):
    sid,dat,phys,nuis=job;dat=ROOT/dat;F.D=dat;s=F.Search(sid,1.,1.);c=P8.ccd_data(s,dat,sid);W=Wide(s);_,aq=P8.quality_tables(s,c)
    out=[]
    for r in [dict(**q,truth=t) for q in phys for t in F.MODELS]+nuis:
        ev=V/'evidence'/f"{sid}_{r['trial']}_{r['truth']}"
        stem=V/'injections'/f"{sid}_{r['trial']}_{r['truth']}"
        ratio,shift=signals(s,c,r); f=s.ft+s.fbase*(ratio-1);alshift=P8.convert_shift(c,shift,s.a.transit_id); w=s.wa+alshift
        pd.DataFrame(dict(transit_id=s.p.transit_id,time=s.tp,flux=f,error=s.sf,ratio=ratio)).to_csv(str(stem)+'_phot.csv',index=False)
        pd.DataFrame(dict(transit_id=s.a.transit_id,time=s.ta,al=w,error=s.sw,shift=alshift)).to_csv(str(stem)+'_ast.csv',index=False)
        pd.DataFrame(dict(transit_id=c.transit_id,ccd=c.ccd,agis=c.agis,shift=shift)).to_csv(str(stem)+'_ccd_shift.csv',index=False)
        ref,q=P8.reference(s,sid,f,w,dat,W)
        z=P8.screen(s,sid,f,w,c,shift,q,ref,dat,ev)
        z9=P9.screen(s,sid,f,w,c,shift,q,ref,dat,z,ev)
        z10=P10.screen(s,sid,f,c,shift,dat,z9,ev)
        out.append(dict(**r,n_transits=len(s.p),n_agis_transits=len(aq),agis_ccd_fraction=float(c.agis.mean()),min_ratio=float(ratio.min()),max_shift_mas=float(np.max(np.abs(alshift))),**ref,**z,**z9,**z10,**oracle(s,c,r,z10)))
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--cohort',choices=['archive_transfer','fresh'],required=True);ap.add_argument('--workers',type=int,default=6);args=ap.parse_args()
    which=args.cohort;dest=V/which;dest.mkdir(exist_ok=True)
    d=cohort(which)
    if d.empty:
        (dest/'status.json').write_text(json.dumps({'cohort':which,'eligible_cadences':0,'status':'no_eligible_cadences'}));print('NO CADENCES',which,flush=True);return
    ph,nu=draws(d)
    assert len(ph)==4*len(d) and len(nu)==5*len(d)
    for frame,name in [(d,'simulation_cadences.csv'),(ph,'draws.csv'),(nu,'nuisance_draws.csv')]:
        path=dest/name
        if path.exists():
            pd.testing.assert_frame_equal(frame,pd.read_csv(path,dtype={'source_id':str,'trial':str,'phot_variable_best_class':object}),check_exact=False,rtol=1e-12,atol=1e-12)
        else:frame.to_csv(path,index=False)
    (dest/'draws_manifest.json').write_text(json.dumps({name:sha(dest/name) for name in ['simulation_cadences.csv','draws.csv','nuisance_draws.csv']},indent=2))
    print('LOCKED DRAWS',which,len(d),'cadences',len(d)*N_PER,'events',flush=True)
    path=dest/'injection_scores.csv';rows=pd.read_csv(path,dtype={'source_id':str,'trial':str,'old_drop_transit':str,'wide_drop_transit':str}).to_dict('records') if path.exists() else [];done={r['source_id'] for r in rows}
    assert len(rows)==len(done)*N_PER
    errors=[]
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs={pool.submit(worker,(sid,g.data_dir.iloc[0],g.to_dict('records'),nu[nu.source_id==sid].to_dict('records'))):sid for sid,g in ph.groupby('source_id') if sid not in done}
        for fut in cf.as_completed(jobs):
            try:r=fut.result();assert len(r)==N_PER;rows.extend(r);tmp=path.with_suffix('.tmp');pd.DataFrame(rows).to_csv(tmp,index=False);tmp.replace(path)
            except Exception as e:errors.append({'source_id':jobs[fut],'error':repr(e),'traceback':traceback.format_exc()});(dest/'errors.json').write_text(json.dumps(errors,indent=2));print('ERROR',jobs[fut],repr(e),flush=True);continue
            print('INJECTIONS',which,len(rows),'/',len(d)*N_PER,jobs[fut], 'P9',sum(z['conditional_predictive'] for z in r),'P10',sum(z['influence_screened'] for z in r),flush=True)
    (dest/'status.json').write_text(json.dumps({'cohort':which,'eligible_cadences':len(d),'planned_events':len(d)*N_PER,'scored_events':len(rows),'failed_source_ids':[r['source_id'] for r in errors],'status':'complete' if len(rows)==len(d)*N_PER else 'incomplete'},indent=2))
    print('FINISHED',which,len(rows),'/',len(d)*N_PER,flush=True)
if __name__=='__main__':main()
