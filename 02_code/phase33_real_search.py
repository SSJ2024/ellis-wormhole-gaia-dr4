"""Checkpointed Stage D on locked northern cohort, only after fresh Stage C PASS."""
from __future__ import annotations
import argparse,collections,hashlib,json,math,os,pathlib,platform
from concurrent.futures import ProcessPoolExecutor,as_completed
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import pandas as pd
import numpy as np
import scipy
import phase28_stage_b as B28
import phase31_binary_diag as BD31
import phase32_real_search as R32
import phase32_common as C32
import phase33_stage_a as A33
import phase33_sim_gate as G33
import phase33_receipts as V33

def authorize(root,gate_root):
    for name in ['STAGE_A_LOCK.sha256','STAGE_B_LOCK.sha256']:B28.verify_sha_lock(root,name)
    V33.verify_raw(root);V33.verify_raw(gate_root)
    sim=gate_root/'sim_gate';B28.verify_sha_lock(sim,'SIM_LOCK.sha256');B28.verify_sha_lock(sim,'SIM_SCORES_LOCK.sha256')
    for name in ['STAGE_A_LOCK.sha256','STAGE_B_LOCK.sha256']:B28.verify_sha_lock(gate_root,name)
    s=json.loads((sim/'summary.json').read_text())
    scores=pd.read_csv(sim/'scores.csv',dtype={'source_id':str})
    draws=pd.read_csv(sim/'draws.csv',dtype={'source_id':str})
    assert set(zip(scores.source_id,scores.trial))==set(zip(draws.source_id,draws.trial))
    recomputed=G33.gate_summary(scores)
    if s!=recomputed or s.get('gate')!='PASS' or s.get('real_data_unseal_allowed') is not True:raise RuntimeError('REFUSED: fresh Stage C gate not passed or inconsistent')
    cfg=json.loads((sim/'input_manifest.json').read_text())
    assert cfg['stage_a_lock_sha256']==G33.sha(gate_root/'STAGE_A_LOCK.sha256') and cfg['stage_b_lock_sha256']==G33.sha(gate_root/'STAGE_B_LOCK.sha256') and cfg['detector_config_sha256']==G33.sha(R32.P22_CFG) and cfg['detector_code_sha256']==G33.sha(pathlib.Path(__file__).with_name('phase30_detector.py'))
    return dict(stage_a_sha=G33.sha(root/'STAGE_A_LOCK.sha256'),stage_b_sha=G33.sha(root/'STAGE_B_LOCK.sha256'),sim_sha=G33.sha(sim/'SIM_LOCK.sha256'),sim_scores_sha=G33.sha(sim/'scores.csv'),config_sha=cfg['detector_config_sha256'])

def job_key(j):
    _,_,mode,field,sid,oid,band,_,_,_,_,_,_,_,t0,te=j
    return f'{field}_{sid}_{oid}_{band}_'+('FULL' if mode=='FULL_BAND_CURVE' else f't0{t0}_tE{te}')
SUPPORTED_BANDS=('zg','zr','zi')

def validate_batch_eligibility(cohort,pairs,wb,root,gate_root):
    assert cohort.index.is_unique and not set(cohort.index)&A33.exclusions()
    if root.resolve()!=gate_root.resolve():
        gate_ids=set(pd.read_csv(gate_root/'cohort_lock.csv',dtype={'gaia_source_id':str})['gaia_source_id'])
        if set(cohort.index)&gate_ids:
            raise RuntimeError('REFUSED: expansion cohort overlaps commissioning cohort')
    if not set(pairs.band)<=set(SUPPORTED_BANDS) or not set(wb.band)<=set(SUPPORTED_BANDS):
        raise RuntimeError('REFUSED: unsupported band outside commissioning gate')
    if set(pairs.gaia_source_id)!=set(wb.gaia_source_id):
        raise RuntimeError('REFUSED: qualified star-band/window-band ID mismatch')
    pair_keys=set(zip(pairs.gaia_source_id,pairs.ztf_oid,pairs.band))
    if not set(zip(wb.gaia_source_id,wb.ztf_oid,wb.band))<=pair_keys:
        raise RuntimeError('REFUSED: window-band OID/band missing from qualified_star_bands')
    assert set(pairs.gaia_source_id)<=set(cohort.index) and set(wb.gaia_source_id)<=set(cohort.index)
    for sid,m in cohort.iterrows():
        if not (float(m.f_frac_16as)>=.8 and int(float(m.n_brighter_16as))==0 and int(float(m.n_nbr_2as))==0
                and 13.5<=float(m.gaia_g_mag)<=16.0 and 40.0<=float(m.gaia_l)<=80.0
                and 13.6<=float(m.gaia_b)<=14.4 and float(m.gaia_dec)>10.0):
            raise RuntimeError(f'REFUSED: source {sid} fails frozen Phase 33 eligibility')

def score(root,gate_root,workers=8):
    root=pathlib.Path(root);gate_root=pathlib.Path(gate_root)
    lock=authorize(root,gate_root)
    cohort=pd.read_csv(root/'cohort_lock.csv',dtype={'gaia_source_id':str}).set_index('gaia_source_id')
    pairs=pd.read_csv(root/'qualified_star_bands.csv',dtype={'gaia_source_id':str,'ztf_oid':str})
    wb=pd.read_csv(root/'joint_qualified_window_bands.csv',dtype={'gaia_source_id':str,'ztf_oid':str})
    if not len(pairs):raise RuntimeError('No qualified real stars; no scores')
    validate_batch_eligibility(cohort,pairs,wb,root,gate_root)
    out=root/'real_search';out.mkdir(exist_ok=True);(out/'fits').mkdir(exist_ok=True);(out/'records').mkdir(exist_ok=True)
    mfile=out/'REAL_INPUT_LOCK.json'
    if mfile.exists():assert json.loads(mfile.read_text())==lock,'real inputs changed; refuse stale record replay'
    else:mfile.write_text(json.dumps(lock,indent=2)+'\n')
    jobs=[]
    for df,mode in [(pairs,'FULL_BAND_CURVE'),(wb,'WINDOW_3TE')]:
        for r in df.itertuples(index=False):
            sid=r.gaia_source_id;m=cohort.loc[sid];assert float(m.f_frac_16as)>=.8 and str(r.field)==str(m.field)
            nss=str(m.nss_multiplicity_flag).lower() in ('true','1')
            t0=int(r.t0_tcb) if mode=='WINDOW_3TE' else None;te=int(r.tE_days) if mode=='WINDOW_3TE' else None
            jobs.append((str(root),str(out),mode,str(r.field),sid,str(r.ztf_oid),str(r.band),float(m.f_frac_16as),float(m.gaia_ra),float(m.gaia_dec),float(m.gaia_g_mag),float(m.gaia_ruwe),float(m.gaia_aen_mas),nss,t0,te))
    assert len(jobs)==len({job_key(j) for j in jobs})
    records=[];todo=[]
    for j in jobs:
        path=out/'records'/(job_key(j)+'.json')
        if path.exists():records.append(json.loads(path.read_text()))
        else:todo.append(j)
    print('REAL jobs cached',len(records),'remaining',len(todo),'total',len(jobs),flush=True)
    with ProcessPoolExecutor(max_workers=workers) as ex:
        fut={ex.submit(R32.score_curve_task_p32,j):j for j in todo}
        for f in as_completed(fut):
            j=fut[f]
            try:r=f.result()
            except Exception as e:r=dict(mode=j[2],field=j[3],gaia_source_id=j[4],ztf_oid=j[5],band=j[6],t0_tcb=j[14],tE_days=j[15],gaia_ruwe=j[11],nss_multiplicity_flag=j[13],status='error',candidate=False,reject_stage=str(e))
            path=out/'records'/(job_key(j)+'.json');tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(r)+'\n');tmp.replace(path);records.append(r)
            if len(records)%50==0 or len(records)==len(jobs):print('REAL',len(records),'/',len(jobs),flush=True)
    assert len(records)==len(jobs)
    df=pd.DataFrame(records).sort_values(['field','gaia_source_id','band','mode','t0_tcb','tE_days'])
    df.to_csv(out/'scores.csv',index=False)
    full=df[df['mode'].eq('FULL_BAND_CURVE')];win=df[df['mode'].eq('WINDOW_3TE')]
    full.to_csv(out/'real_full_band_scores.csv',index=False);win.to_csv(out/'real_window_scores.csv',index=False)
    diag=[]
    for r in full.to_dict('records'):
        v=float(r.get('gaia_ruwe',math.nan))
        d=BD31.classify_astrometric_excess(r) if r['status']=='evaluated' else {'flag_binary_excess_diag':None,'binary_diag_reasons':'NOT_EVALUATED'}
        diag.append(dict(gaia_source_id=r['gaia_source_id'],field=r['field'],band=r['band'],gaia_ruwe=v,flag_ruwe_gt_1p4=v>1.4 if math.isfinite(v) else None,nss_multiplicity_flag=r['nss_multiplicity_flag'],**d))
    dd=pd.DataFrame(diag);dd.to_csv(out/'binary_ruwe_diagnostic.csv',index=False)
    expected=collections.Counter(j[4] for j in jobs)
    evaluated=collections.Counter(df[df.status.eq('evaluated')].gaia_source_id)
    complete={s for s,n in expected.items() if evaluated[s]==n}
    survivors=set(df[df.candidate.eq(True)].gaia_source_id)
    sealed=set(cohort.index)-set(expected)
    assert not set(expected)&sealed
    def tally(x):return dict(jobs=len(x),evaluated=int(x.status.eq('evaluated').sum()),errors=int(x.status.ne('evaluated').sum()),flags=int(x.candidate.sum()))
    n=212+len(complete);combined_null=not survivors
    # A survivor in an incomplete star also blocks zero-survivor upper-bound language.
    summary=dict(data_domain='REAL_SKY_FROZEN_V5',enrolled=len(cohort),qualified_stars=len(expected),complete_searched_stars=len(complete),incomplete_qualified_stars=len(expected)-len(complete),sealed_stars=len(sealed),complete_source_ids=sorted(complete),candidate_stars=len(survivors),candidate_source_ids=sorted(survivors),full=tally(full),windows=tally(win),by_band={b:tally(g) for b,g in df.groupby('band')},combined_baseline=212,combined_unique_complete=n,one_sided_95_iid_ub_combined=C32.exact_one_sided_95_ub(n) if combined_null else None,survey_ready=bool(n>=2995 and combined_null),detection_claim=False,verification='INDEPENDENT_FOLLOW_UP_REQUIRED' if survivors else 'NO_SURVIVOR_IN_EVALUATED_JOBS',diag_n_ruwe=int(dd.flag_ruwe_gt_1p4.eq(True).groupby(dd.gaia_source_id).any().sum()),diag_ruwe_unknown=int(dd.gaia_ruwe.isna().groupby(dd.gaia_source_id).all().sum()),diag_nss=int(dd.nss_multiplicity_flag.eq(True).groupby(dd.gaia_source_id).any().sum()),diag_binary=int(dd.flag_binary_excess_diag.eq(True).groupby(dd.gaia_source_id).any().sum()),environment=dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,openblas=os.environ['OPENBLAS_NUM_THREADS'],omp=os.environ['OMP_NUM_THREADS']))
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ('complete_source_ids','candidate_source_ids')},indent=2),flush=True);return summary
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);ap.add_argument('--gate-root',required=True);ap.add_argument('--workers',type=int,default=8);a=ap.parse_args();score(a.out,a.gate_root,a.workers)
