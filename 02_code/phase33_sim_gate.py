"""Prospective 12-witness/3-band Phase 33 validation on signal-blind timings."""
from __future__ import annotations
import argparse, hashlib, json, os, pathlib, platform, time
from concurrent.futures import ProcessPoolExecutor, as_completed
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
import pandas as pd
import scipy
import phase32_sim_gate as S32
import phase28_stage_b as B28
import phase33_stage_a as A33
import phase33_receipts as V33
NS='phase33-northern-bulk-sim-20261230'
BANDS=('zg','zr','zi')
NEG={'null_pure','alt_point','alt_smooth_bump','alt_compound','alt_single_nonagis_glitch','sanity_ideal_null','sanity_ideal_point'}

def sha(path):return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()
def witnesses(root):
    wb=pd.read_csv(root/'joint_qualified_window_bands.csv',dtype={'gaia_source_id':str,'ztf_oid':str})
    cohort=pd.read_csv(root/'cohort_lock.csv',dtype={'gaia_source_id':str}).set_index('gaia_source_id')
    wb=wb[wb.f_frac_16as>=.8].copy();wb['is_te120']=wb.tE_days.eq(120)
    bands=sorted(BANDS,key=lambda b:(wb[wb.band.eq(b)].gaia_source_id.nunique(),BANDS.index(b)))
    used=set();out=[]
    for band in bands:
        n=0
        def pick(sub):
            nonlocal n
            if sub.empty:return
            r=sub.sort_values(['is_te120','al_outside','f_frac_16as','gaia_g_mag','gaia_source_id','t0_tcb'],ascending=[False,False,False,True,True,True]).iloc[0]
            sid=str(r.gaia_source_id);m=cohort.loc[sid];used.add(sid);n+=1
            out.append(dict(witness_type='real_timing',field=r.field,source_id=sid,ztf_oid=str(r.ztf_oid),ra=float(m.gaia_ra),dec=float(m.gaia_dec),gaia_g_mag=float(m.gaia_g_mag),f_frac_16as=float(r.f_frac_16as),t0_tcb=int(r.t0_tcb),tE_days=int(r.tE_days),band=band,role=f'{band}_band_ztf'))
        for f in list(A33.FIELDS)[:4]:
            pick(wb[wb.band.eq(band)&wb.field.eq(f)&~wb.gaia_source_id.isin(used)])
        while n<4:
            sub=wb[wb.band.eq(band)&~wb.gaia_source_id.isin(used)]
            if sub.empty:break
            pick(sub)
        if n!=4:raise ValueError(f'insufficient distinct {band} witnesses: {n}/4; real search forbidden')
    assert len(out)==len(used)==12
    return out

def setup(root):
    root=pathlib.Path(root);B28.verify_sha_lock(root,'STAGE_A_LOCK.sha256');B28.verify_sha_lock(root,'STAGE_B_LOCK.sha256');V33.verify_raw(root)
    sim=root/'sim_gate';sim.mkdir(exist_ok=True)
    if (sim/'SIM_LOCK.sha256').exists():
        B28.verify_sha_lock(sim,'SIM_LOCK.sha256');return
    try:w=witnesses(root)
    except Exception as e:
        (sim/'summary.json').write_text(json.dumps(dict(gate='BLOCKED_INSUFFICIENT_WITNESSES',error=str(e),real_data_unseal_allowed=False),indent=2)+'\n');raise
    ideal=dict(witness_type='ideal_control',field='ideal',source_id='IDEAL_CTRL_0',role='ideal_control',band='zr',f_frac_16as=1.0,t0_tcb=3200,tE_days=120)
    (sim/'witnesses.json').write_text(json.dumps(w+[ideal],indent=2)+'\n')
    S32.NS=NS
    draws=S32.build_draws(w);assert len(draws)==260
    draws.to_csv(sim/'draws.csv',index=False)
    (sim/'injections').mkdir(exist_ok=True);(sim/'fits').mkdir(exist_ok=True)
    zt=pd.read_csv(root/'ztf_times.csv',usecols=['gaia_source_id','oid','band','mjd','mag_err'],dtype={'gaia_source_id':str,'oid':str})
    cache={}
    for x in w+[ideal]:
        sub=None if x['witness_type']=='ideal_control' else zt[zt.gaia_source_id.eq(x['source_id'])&zt.band.eq(x['band'])&zt.oid.eq(x['ztf_oid'])]
        cache[x['source_id']]=S32.build_synthetic_base_jd_p32(root,x,apply_v5_filter=True,zt_df=sub)
    files=[]
    for r in draws.to_dict('records'):
        jd,e=cache[r['source_id']];syn=S32.synthesize_trial(jd,e,r)
        name=f"injections/{r['source_id']}_{r['trial']}.npz";p=sim/name
        np.savez_compressed(p,wa=syn['wa'],al_shift=syn['al_shift'],f_ZTF=syn['fluxes']['OGLE_I'],ratio_ZTF=syn['ratios']['OGLE_I'],f_Gaia_G=syn['fluxes']['Gaia_G'],ratio_Gaia_G=syn['ratios']['Gaia_G'],glitch_mask=syn['glitch_mask'],glitch_g_idx=syn['glitch_g_idx'])
        files.append(name)
    config={'namespace':NS,'stage_a_lock_sha256':sha(root/'STAGE_A_LOCK.sha256'),'stage_b_lock_sha256':sha(root/'STAGE_B_LOCK.sha256'),'detector_config_sha256':sha(S32.P22_CFG),'detector_code_sha256':sha(pathlib.Path(__file__).with_name('phase30_detector.py')),'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'OPENBLAS_NUM_THREADS':os.environ['OPENBLAS_NUM_THREADS'],'OMP_NUM_THREADS':os.environ['OMP_NUM_THREADS']}
    (sim/'input_manifest.json').write_text(json.dumps(config,indent=2)+'\n')
    (sim/'SIM_LOCK.sha256').write_text(''.join(f'{sha(sim/n)}  {n}\n' for n in files+['draws.csv','witnesses.json','input_manifest.json']))
    print('LOCKED',len(draws),'fresh synthetic arrays on 12 distinct witnesses',flush=True)

def count(d):
    n=len(d);f=int(d.candidate.sum());e=int(d.status.ne('evaluated').sum());return {'n':n,'found_or_flags':f,'missed_or_clean':n-f-e,'errors':e,'rate':f/n if n else None}
def gate_summary(df):
    pos=df[df.field.ne('ideal')];negative=df[df.suite.isin(NEG)]
    def subsets(d):
        bright=d[d.suite.eq('sim_ellis_bright')]
        return dict(bright_th4_th10=count(bright[bright.true_thetaE.isin([4,10])]),bright_theta4=count(bright[bright.true_thetaE.eq(4)]),bright_theta10=count(bright[bright.true_thetaE.eq(10)]),bright_theta1=count(bright[bright.true_thetaE.eq(1)]),bright_theta2=count(bright[bright.true_thetaE.eq(2)]),isolated=count(d[d.suite.eq('sim_ellis_crowded')]),dim_wing=count(d[d.suite.eq('sim_ellis_dim_wing')]),negative=count(d[d.suite.isin(NEG)]))
    agg=subsets(pos);by={b:subsets(pos[pos.band.eq(b)]) for b in BANDS}
    def passes(a):return (a['bright_th4_th10']['rate'] or 0)>=.50 and (a['bright_theta4']['rate'] or 0)>=.30 and (a['isolated']['rate'] or 0)>=.50 and a['negative']['found_or_flags']==0
    ideal=count(df[df.suite.eq('sanity_ideal_ellis')])
    n=count(negative);err=int(df.status.ne('evaluated').sum())
    shape = (len(df)==260 and not df.duplicated(['source_id','trial']).any()
             and pos.source_id.nunique()==12
             and all(pos[pos.band.eq(b)].source_id.nunique()==4 and len(pos[pos.band.eq(b)])==84
                     and by[b]['bright_th4_th10']['n']==16 and by[b]['bright_theta4']['n']==8
                     and by[b]['isolated']['n']==8 and by[b]['negative']['n']==36 for b in BANDS))
    passed=shape and err==0 and n['n']==112 and n['found_or_flags']==0 and ideal['n']==ideal['found_or_flags']==4 and passes(agg) and all(passes(a) for a in by.values())
    return dict(data_domain='SYNTHETIC_ONLY_ON_SEALED_TIMING',shape_valid=bool(shape),trials=len(df),errors=err,negative_controls=n,ideal_ellis=ideal,aggregate=agg,by_band=by,by_suite={s:count(d) for s,d in df.groupby('suite')},gate='PASS' if passed else 'FAIL',real_data_unseal_allowed=bool(passed))

def score(root,workers=8):
    root=pathlib.Path(root);sim=root/'sim_gate'
    B28.verify_sha_lock(root,'STAGE_A_LOCK.sha256');B28.verify_sha_lock(root,'STAGE_B_LOCK.sha256');V33.verify_raw(root);B28.verify_sha_lock(sim,'SIM_LOCK.sha256')
    manifest=json.loads((sim/'input_manifest.json').read_text())
    assert manifest['stage_a_lock_sha256']==sha(root/'STAGE_A_LOCK.sha256') and manifest['stage_b_lock_sha256']==sha(root/'STAGE_B_LOCK.sha256') and manifest['detector_config_sha256']==sha(S32.P22_CFG)
    w=json.loads((sim/'witnesses.json').read_text());draws=pd.read_csv(sim/'draws.csv',dtype={'source_id':str,'ztf_oid':str}).to_dict('records')
    records=sim/'records';records.mkdir(exist_ok=True)
    cand=[];done=[]
    for r in draws:
        name=f"{r['source_id']}_{r['trial']}";p=records/(name+'.json')
        if p.exists():done.append(json.loads(p.read_text()))
        else:cand.append((str(sim),r,{}))
    print('SIM completed',len(done),'remaining',len(cand),flush=True)
    t=time.monotonic()
    with ProcessPoolExecutor(max_workers=workers,initializer=S32._init_worker,initargs=(str(root),w)) as ex:
        fs={ex.submit(S32.score_one,j):j[1] for j in cand}
        for f in as_completed(fs):
            r=fs[f]
            try:x=f.result()
            except Exception as e:x={**r,'candidate':False,'status':'error','reject_stage':str(e)}
            p=records/f"{r['source_id']}_{r['trial']}.json";tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(x)+'\n');tmp.replace(p);done.append(x)
            if len(done)%10==0 or len(done)==len(draws):print('SIM',len(done),'/',len(draws),'elapsed',round(time.monotonic()-t,1),flush=True)
    df=pd.DataFrame(done).sort_values(['field','band','source_id','trial'])
    df.to_csv(sim/'scores.csv',index=False)
    summary=gate_summary(df);(sim/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (sim/'SIM_SCORES_LOCK.sha256').write_text(''.join(f'{sha(sim/n)}  {n}\n' for n in ('scores.csv','summary.json')))
    print(json.dumps(summary,indent=2),flush=True);return summary
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);ap.add_argument('--workers',type=int,default=8);ap.add_argument('--setup-only',action='store_true')
    a=ap.parse_args();setup(a.out)
    if not a.setup_only:score(a.out,a.workers)
