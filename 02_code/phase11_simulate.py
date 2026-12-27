"""Phase11: locked new draws, eight nuisance families, frozen detectors, resumable shards."""
import argparse, concurrent.futures as cf, hashlib, json, time, traceback, os
from pathlib import Path
import numpy as np, pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase9_detector as P9
import phase10_influence as P10
import phase10_simulate as S10
from finite_source import disk
from phase4_physics import theta_mas,MAS,PC,RSUN
from phase6_develop import draw_until
from phase6_wide import Wide
ROOT=F.ROOT;V=ROOT/'03_validation/phase11';DATA=ROOT/'01_data'
FAM=['visit_artifact','aperiodic_blend','multivisit_confound','double_visit_artifact','eclipse_blend','scan_correlated','eccentric_binary','variable_blend_point']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,d):
    t=p.with_suffix('.tmp');t.write_text(json.dumps(d,indent=2,allow_nan=False));t.replace(p)
def table(p,d):
    t=p.with_suffix('.tmp');d.to_csv(t,index=False);t.replace(p)
def rng_for(sid,family,rep):
    key=f'phase11-locked-20261227:{sid}:{family}:{rep}'
    return np.random.default_rng(int.from_bytes(hashlib.sha256(key.encode()).digest()[:8],'big'))
def logu(rng,a,b):return np.exp(rng.uniform(np.log(a),np.log(b)))
def physical(rng,p,k):
    rad=10**rng.uniform(k,k+1);ds=draw_until(rng,lambda:rng.gamma(3,2),.5,12);dl=ds*draw_until(rng,lambda:rng.beta(2,2),.1,.9)
    speed=draw_until(rng,lambda:rng.rayleigh(100),10,400);giant=rng.random()<.25;rr=10**rng.uniform(*np.log10([3,30] if giant else [.6,2]))
    theta=theta_mas(rad,dl,ds);te=theta*MAS*dl*1000*PC/(speed*1000*86400);pie=(1/dl-1/ds)/theta;rho=rr*RSUN/(ds*1000*PC)/(theta*MAS)
    return dict(log10_radius_lower=k,radius_km=rad,Ds_kpc=ds,Dl_kpc=dl,speed_kms=speed,stellar_radius_rsun=rr,rho=rho,source_fraction=rng.uniform(.35,1),true_t0=rng.uniform(p.g_obs_time.min(),p.g_obs_time.max()),true_tE=te,true_thetaE=theta,true_piE=pie,true_u0=rng.choice([-1,1])*rng.uniform(.05,2),true_phi=rng.uniform(-np.pi,np.pi),old_in_bounds=10<=te<=500 and pie<=1 and theta<=20,wide_in_bounds=5<=te<=1000 and pie<=3 and theta<=40)
def nuisance(rng,p,a,truth):
    lo,hi=p.g_obs_time.min(),p.g_obs_time.max(); vs=P8.visits(a)
    if truth=='visit_artifact':
        return dict(visit=int(rng.choice(np.unique(vs))),offset_mas=rng.choice([-1,1])*rng.uniform(1,6),flux_fraction=rng.uniform(.03,.20))
    if truth=='aperiodic_blend':
        return dict(t1=rng.uniform(lo,hi),t2=rng.uniform(lo,hi),duration1=rng.uniform(20,130),duration2=rng.uniform(20,130),amp1=rng.uniform(-.25,.25),amp2=rng.uniform(-.25,.25),blend_frac=rng.uniform(.4,.8),separation_mas=rng.uniform(5,40),orientation=rng.uniform(-np.pi,np.pi))
    if truth=='multivisit_confound':
        width=rng.uniform(15,120);return dict(t0=rng.uniform(lo,hi),width=width,central_amp=rng.uniform(.02,.20),dip_depth=rng.uniform(.01,.06),offset_amp_mas=rng.uniform(.3,4),orientation=rng.uniform(-np.pi,np.pi),al_offset=rng.uniform(-width,width))
    if truth=='double_visit_artifact':
        v1,v2=rng.choice(np.unique(vs),2,replace=False);return dict(visit1=int(v1),visit2=int(v2),offset1_mas=rng.choice([-1,1])*rng.uniform(1,6),offset2_mas=rng.choice([-1,1])*rng.uniform(1,6),flux1=rng.uniform(-.12,.20),flux2=rng.uniform(-.12,.20))
    if truth=='eclipse_blend':
        return dict(period_days=logu(rng,15,180),phase=rng.uniform(0,1),duty=rng.uniform(.04,.18),depth=rng.uniform(.08,.50),blend_frac=rng.uniform(.4,.8),separation_mas=rng.uniform(5,40),orientation=rng.uniform(-np.pi,np.pi),epoch=float(lo))
    if truth=='scan_correlated':
        return dict(t0=rng.uniform(lo,hi),width=rng.uniform(30,300),offset_amp_mas=rng.choice([-1,1])*rng.uniform(.3,4),orientation=rng.uniform(-np.pi,np.pi),flux_amp=rng.uniform(.01,.12))
    if truth=='eccentric_binary':
        return dict(period_days=logu(rng,30,1200),ecc=rng.uniform(0,.75),phase=rng.uniform(0,1),orientation=rng.uniform(-np.pi,np.pi),peri=rng.uniform(-np.pi,np.pi),cos_i=rng.uniform(-1,1),separation_mas=logu(rng,.5,25),mass_frac=rng.uniform(.15,.85),light_frac=rng.uniform(.15,.85),flux_amp=rng.uniform(.03,.35),var_phase=rng.uniform(0,1),var_multiplier=int(rng.choice([1,2])),epoch=float(lo))
    if truth=='variable_blend_point':
        return dict(**physical(rng,p,int(rng.choice([5,6]))),period_days=logu(rng,20,400),var_phase=rng.uniform(0,1),flux_amp=rng.uniform(.05,.35),separation_mas=rng.uniform(1,30),orientation=rng.uniform(-np.pi,np.pi),epoch=float(lo))
    raise ValueError(truth)
def cohort(which):
    if which=='calibration':
        f=[]
        for origin in ['archive_transfer','fresh']:
            t=pd.read_csv(ROOT/f'03_validation/phase10/{origin}/simulation_cadences.csv',dtype={'source_id':str})
            t['origin']=origin;f.append(t)
        d=pd.concat(f,ignore_index=True)
        assert len(d)==64 and d.source_id.is_unique
        d['cohort']='calibration'
    else:
        t=pd.read_csv(DATA/'phase11/sample.csv',dtype={'source_id':str})
        g=pd.read_csv(V/'real/ingest.csv',dtype={'source_id':str})
        d=t[t.group.eq('stable')&t.previously_seen.eq(False)&t.source_id.isin(g.loc[g.status.eq('ok'),'source_id'])].copy()
        d['origin']='fresh_prospective';d['cohort']='transfer';d['data_dir']='01_data/phase11'
        assert d.source_id.is_unique and len(d)<=64
    return d[['source_id','cohort','origin','data_dir','field','group']].sort_values('source_id').reset_index(drop=True)
def draw(which,d):
    rows=[]
    for z in d.to_dict('records'):
        sid=z['source_id'];F.D=ROOT/z['data_dir'];p,a=F.load(sid)
        for k in [5,6]:
            for j in range(2 if which=='calibration' else 1):
                rec=physical(rng_for(sid,f'{which}_physical_{k}',j),p,k)
                for truth in ['ellis','point']:rows.append(dict(**z,trial=f'r{k}_{j}_{truth}',truth=truth,**rec))
        for truth in FAM if which=='calibration' else ['multivisit_confound','scan_correlated','eccentric_binary','variable_blend_point']:
            for j in range(3 if which=='calibration' else 1):
                rows.append(dict(**z,truth=truth,trial=f'{truth}_{j}',**nuisance(rng_for(sid,f'{which}_{truth}',j),p,a,truth)))
    return pd.DataFrame(rows)
def modsin(t,r):
    return r['flux_amp']*np.sin(2*np.pi*((t-r['epoch'])/r['period_days']+r['var_phase']))
def signals(s,c,r):
    truth=r['truth']
    if truth=='scan_correlated':
        ang=np.arctan2(c.sin.to_numpy(),c.cos.to_numpy())-r['orientation']
        ap=P8.match(np.arctan2(s.s,s.c),s.a.transit_id,s.p.transit_id)-r['orientation']
        envelope=lambda t:np.exp(-.5*((t-r['t0'])/r['width'])**2)
        ratio=1+r['flux_amp']*np.cos(2*ap)*envelope(s.tp)
        shift=r['offset_amp_mas']*np.cos(2*ang)*envelope(c.t.to_numpy())*np.where(c.agis,1,1.75)
    elif truth=='eccentric_binary':
        def var(t):return r['flux_amp']*np.sin(2*np.pi*(r['var_multiplier']*(t-r['epoch'])/r['period_days']+r['var_phase']))
        frac=r['light_frac'];ratio=1+frac*var(s.tp)
        t=c.t.to_numpy();m=(2*np.pi*((t-r['epoch'])/r['period_days']+r['phase'])+np.pi)%(2*np.pi)-np.pi
        E=m.copy()
        for _ in range(32):E-= (E-r['ecc']*np.sin(E)-m)/(1-r['ecc']*np.cos(E))
        np.testing.assert_allclose(E-r['ecc']*np.sin(E),m,atol=1e-10)
        x=np.cos(E)-r['ecc'];y=np.sqrt(1-r['ecc']**2)*np.sin(E)
        xp=x*np.cos(r['peri'])-y*np.sin(r['peri']);yp=(x*np.sin(r['peri'])+y*np.cos(r['peri']))*r['cos_i']
        east=r['separation_mas']*(xp*np.cos(r['orientation'])-yp*np.sin(r['orientation']))
        north=r['separation_mas']*(xp*np.sin(r['orientation'])+yp*np.cos(r['orientation']))
        v=var(t);df=frac*(1+v)/(1+frac*v)-r['mass_frac'];shift=df*(east*c.sin.to_numpy()+north*c.cos.to_numpy())
    elif truth=='variable_blend_point':
        x=np.array([r['true_t0'],np.log(r['true_tE']),np.log(abs(r['true_u0'])),r['true_phi'],r['true_piE']]);sign=np.sign(r['true_u0']);fr=r['source_fraction'];model=F.MODELS['point']
        _,_,u=F.track(s.tp,s.e,s.n,x,sign);mag,_=disk(u,r['rho'],model);ratio=fr*mag+(1-fr)*(1+modsin(s.tp,r))
        t=c.t.to_numpy()
        ue,un,u=F.track(t,c.p_e.to_numpy(),c.p_n.to_numpy(),x,sign);ma,sc=disk(u,r['rho'],model)
        companion=(1-fr)*(1+modsin(t,r));total=fr*ma+companion
        ang=np.cos(r['orientation'])*c.sin.to_numpy()+np.sin(r['orientation'])*c.cos.to_numpy()
        lens=r['true_thetaE']*sc*(ue*c.sin.to_numpy()+un*c.cos.to_numpy())*fr*ma/total
        shift=lens+(companion/total-(1-fr))*r['separation_mas']*ang
    else:return S10.signals(s,c,r)
    assert np.isfinite(ratio).all() and (ratio>0).all() and np.isfinite(shift).all()
    return ratio,np.asarray(shift)
def score(s,c,W,sid,dat,r):
    ep=V/'evidence'/r['cohort']/f"{sid}_{r['trial']}"
    ratio,shift=signals(s,c,r);f=s.ft+s.fbase*(ratio-1);alshift=P8.convert_shift(c,shift,s.a.transit_id);w=s.wa+alshift
    out=V/'injections'/r['cohort'];out.mkdir(exist_ok=True)
    path=out/f"{sid}_{r['trial']}.npz"; tmp=path.with_suffix('.tmp')
    with tmp.open('wb') as of:np.savez_compressed(of,ratio=ratio,ccd_shift=shift,G_flux=f,AL=w,al_shift=alshift)
    tmp.replace(path)
    ref,q=P8.reference(s,sid,f,w,dat,W); z=P8.screen(s,sid,f,w,c,shift,q,ref,dat,ep)
    z9=P9.screen(s,sid,f,w,c,shift,q,ref,dat,z,ep);z10=P10.screen(s,sid,f,c,shift,dat,z9,ep)
    return dict(**r,**ref,**z,**z9,**z10,injection_sha256=sha(path),injection_path=str(path.relative_to(ROOT)),min_ratio=float(ratio.min()),max_shift_mas=float(np.max(abs(alshift))))
def work(job):
    sid,which,records=job;dat=ROOT/records[0]['data_dir'];F.D=dat;S=F.Search(sid,1.,1.);c=P8.ccd_data(S,dat,sid);W=Wide(S);_,aq=P8.quality_tables(S,c)
    path=V/which/'shards'/f'{sid}.csv';rows=pd.read_csv(path,dtype={'source_id':str,'trial':str,'old_drop_transit':str,'wide_drop_transit':str}).to_dict('records') if path.exists() else []
    done={r['trial'] for r in rows};errors=[]
    for r in records:
        if r['trial'] in done:continue
        try:
            z=score(S,c,W,sid,dat,r);z.update(n_transits=len(S.p),n_agis_transits=len(aq),agis_ccd_fraction=float(c.agis.mean()));rows.append(z)
            table(path,pd.DataFrame(rows));print('EVENT',which,sid,r['trial'],int(z['conditional_predictive']),int(z['influence_screened']),flush=True)
        except Exception as e:
            errors.append(dict(source_id=sid,trial=r['trial'],error=repr(e),traceback=traceback.format_exc()));dump(V/which/'shards'/f'{sid}_errors.json',errors);print('ERROR',which,sid,r['trial'],repr(e),flush=True)
        finally:F.D=dat
    return len(rows),len(errors)
def combine(which):
    dest=V/which
    parts=[pd.read_csv(p,dtype={'source_id':str,'trial':str,'old_drop_transit':str,'wide_drop_transit':str},low_memory=False) for p in sorted((dest/'shards').glob('*.csv'))]
    rows=pd.concat(parts,ignore_index=True) if parts else pd.DataFrame(columns=['source_id','trial','truth'])
    table(dest/'injection_scores.csv',rows)
    planned=len(pd.read_csv(dest/'draws.csv',dtype={'source_id':str}))
    assert not rows.duplicated(['source_id','trial']).any()
    dump(dest/'status.json',dict(planned=planned,scored=len(rows),source_clusters=rows.source_id.nunique(),status='complete' if planned==len(rows) else 'incomplete'))
    return rows
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--cohort',choices=['calibration','transfer'],required=True);ap.add_argument('--workers',type=int,default=8);ap.add_argument('--draw-only',action='store_true');args=ap.parse_args()
    which=args.cohort;dest=V/which;(dest/'shards').mkdir(exist_ok=True)
    d=cohort(which);z=draw(which,d)
    if not len(d):
        # avoid a CSV without columns
        z=pd.DataFrame(columns=['source_id','trial','truth','cohort','origin','data_dir'])
    assert len(z)==len(d)*(32 if which=='calibration' else 8)
    if (dest/'draws.csv').exists():
        # Original lock accepted, verify exact deterministic regenerated bytes, then use frozen inputs.
        assert z.to_csv(index=False)==(dest/'draws.csv').read_text()
        assert d.to_csv(index=False)==(dest/'cadences.csv').read_text()
    else:table(dest/'cadences.csv',d);table(dest/'draws.csv',z)
    dump(dest/'draws_manifest.json',{n:sha(dest/n) for n in ['cadences.csv','draws.csv']})
    print('LOCKED',which,len(d),'SOURCES',len(z),'TRIALS',flush=True)
    if args.draw_only:return
    jobs=[(sid,which,[{k:v for k,v in r.items() if not pd.isna(v)} for r in g.to_dict('records')]) for sid,g in z.groupby('source_id')]
    if not jobs:combine(which);return
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for fut in cf.as_completed({pool.submit(work,j):j[0] for j in jobs}):
            try: print('SOURCE_DONE',which,*fut.result(),flush=True)
            except Exception as e:print('SOURCE_ERROR',which,repr(e),traceback.format_exc(),flush=True)
    rows=combine(which);print('FINISHED',which,len(rows),'/',len(z),flush=True)
if __name__=='__main__':main()
