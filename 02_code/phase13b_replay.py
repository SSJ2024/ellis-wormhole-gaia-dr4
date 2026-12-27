"""Exact cascade re-evaluation from v0.13.0 immutable prescreen scores and injections.

Every event eligible for old CV is rerun, irrespective of old outcome.
Only unchanged, deterministic upstream gate failures and already computed
full-data scan/smooth comparisons are reused. No claim of independent blind data.
"""
import argparse, hashlib, json, time, tempfile, traceback
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase13_detector as P13
import phase13_fitter as UW
import phase13_competitors as C
import phase13b_detector as B

ROOT=Path(__file__).resolve().parents[1]
V=ROOT/'03_validation/phase13b'
UPSTREAM={'not_uw_flag','failed_robust','failed_dip','failed_orbit','failed_full_pre','failed_quality_pre','failed_visit'}
def load_baseline():
    frames=[]
    for cohort, path, dat, sim in [
      ('F13-F18','03_validation/phase13_on_p12/scores.csv','01_data/phase12','03_validation/phase12_holdout/sim'),
      ('F19-F24','03_validation/phase13_holdout/sim/injection_scores.csv','01_data/phase13_holdout','03_validation/phase13_holdout/sim'),
      ('F19-F24-real','03_validation/phase13_holdout/real/scores.csv','01_data/phase13_holdout',None),
      ('F25-F32-real','03_validation/phase13_hunt/real/scores.csv','01_data/phase13_hunt',None)]:
        d=pd.read_csv(ROOT/path,dtype={'source_id':str,'trial':str},low_memory=False)
        if sim:
            inj=pd.read_csv(ROOT/sim/'injection_scores.csv',dtype={'source_id':str,'trial':str},usecols=['source_id','trial','injection_path','injection_sha256'])
            d=d.drop(columns=['injection_path','injection_sha256'],errors='ignore').merge(inj,on=['source_id','trial'],validate='one_to_one')
            assert len(d)==len(inj)
        else: d['trial']='real';d['truth']='unlabeled_real'
        d['replay_cohort']=cohort;d['dat']=dat;frames.append(d)
    r=[]
    for p in sorted((ROOT/'03_validation/phase13_on_existing_real/shards').glob('*.json')):
        a=json.loads(p.read_text())
        if a.get('status')!='ok': continue
        if str(a['source_id']) in {'3089372935251242752','3095656369325529600'}: continue  # v0.13.0 documented too-few-transits record
        a.update(replay_cohort='earlier-real',dat='01_data/'+a['cohort'],trial='real',truth='unlabeled_real',source_id=str(a['source_id']))
        r.append(a)
    frames.append(pd.DataFrame(r))
    d=pd.concat(frames,ignore_index=True)
    assert len(d)==2748 and not d.duplicated(['replay_cohort','source_id','trial']).any()
    assert d[d.truth.eq('unlabeled_real')].source_id.nunique()==1054
    assert set(d.loc[~d.p13_visit_pass.astype(bool),'p13_status'])<=UPSTREAM
    assert set(d.loc[d.p13_visit_pass.astype(bool),'p13_status'])<= {'failed_cv','failed_scan','failed_smooth','evaluated'}
    return d

def output_identity(r):
    keep=['replay_cohort','source_id','trial','truth','field','p12b_screened','p13_screened','p13_status',
          'p13_cv_null_gap','p13_cv_point_gap','p13_visit_pass','p13_cv_pass','p13_lovo_n_candidates',
          'p13_lovo_n_evaluated','p13_l2vo_n_pairs','p13_l2vo_n_evaluated']
    return {k:r.get(k) for k in keep}

def replay_one(r):
    st=time.monotonic(); sid=r['source_id']; trial=r['trial']
    z=output_identity(r)
    z.update(p13b_screened=False,p13b_strict_screened=False,p13b_cv_pass=False,
             p13b_scan_pass=False,p13b_smooth_pass=False,p13b_lovo_pass=False,p13b_l2vo_pass=False,
             p13b_status=r['p13_status'],method='cached_upstream')
    if not bool(r['p13_visit_pass']):
        assert not r['p13_screened']
        return z
    z.update(method='corrected_cv',p13b_status='error')
    dat=ROOT/r['dat']; F.D=dat
    ep=V/'evidence'/r['replay_cohort']/(sid+'_'+trial)
    ep.mkdir(parents=True,exist_ok=True)
    try:
        s=F.Search(sid,1.,1.); c=P8.ccd_data(s,dat,sid)
        if trial=='real':
            f=s.ft.copy();w=s.wa.copy();shift=np.zeros(len(c))
        else:
            ip=ROOT/r['injection_path']; assert hashlib.sha256(ip.read_bytes()).hexdigest()==r['injection_sha256']
            with np.load(ip,allow_pickle=False) as ar:
                f=ar['G_flux'];w=ar['AL'];shift=ar['ccd_shift']
            np.testing.assert_allclose(w,s.wa+P8.convert_shift(c,shift,s.a.transit_id),rtol=1e-11,atol=1e-9)
        q={k[len('p13_uw_'):]:v for k,v in r.items() if k.startswith('p13_uw_') and pd.notna(v)}
        # Reconstruct and verify baseline full-data optimum using archived fit parameters.
        ev=UW.uw_evidence(s,f,w,q)
        np.testing.assert_allclose(ev.gap.sum(),r['p13_uw_delta'],rtol=1e-7,atol=1e-3)
        p,a=P8.quality_tables(s,c)
        with tempfile.TemporaryDirectory(prefix='p13b-replay-') as tmp:
            qs=P8.create_subset(tmp,'agis',sid,p,a,25)
            if qs is None:
                z['p13b_status']='unevaluable';return z
            fq=P8.match(f,s.p.transit_id,qs.p.transit_id)
            wq=qs.wa+P8.convert_shift(c,shift,qs.a.transit_id,agis=True)
            group=P8.visits(qs.a)
            cv,tab,params=B.kfold_conditional_cv(qs,fq,wq,group)
            if cv is None:
                z['p13b_status']='unevaluable';return z
            tab.to_csv(ep/'cv_predictions.csv',index=False);params.to_csv(ep/'fold_parameters.csv',index=False)
            z.update({f'p13b_cv_{k}':v for k,v in cv.items()})
            z['p13b_cv_pass']=bool(cv['null_gap']>=P13.CV_NULL_GAP_MIN and cv['point_gap']>=P13.CV_POINT_GAP_MIN)
            if not z['p13b_cv_pass']:
                z['p13b_status']='failed_cv';return z
            # Scan + smooth are full-data statistics independent of cross-fit.
            scan=[]
            for k in P13.SCAN_HARMONICS:
                col=f'p13_scan{k}_bic_minus_ellis'
                if pd.notna(r.get(col)):
                    sr=dict(bic_minus_ellis=float(r[col]))
                else:
                    sr=C.scan_harmonic_scaled_fit(s,c,f,w,k_al=k,wide_ellis_chi2=q['ellis_chi2'],max_width=P13.SCAN_MAX_WIDTH)
                scan.append(sr);z[f'p13b_scan{k}_bic_minus_ellis']=sr['bic_minus_ellis']
            z['p13b_scan_pass']=min(t['bic_minus_ellis'] for t in scan)>=P13.SCAN_BIC_MIN
            if not z['p13b_scan_pass']:
                z['p13b_status']='failed_scan';return z
            if pd.notna(r.get('p13_smooth_bic_minus_ellis')):
                sm=dict(bic_minus_ellis=float(r['p13_smooth_bic_minus_ellis']))
            else:
                sm=C.smooth_decoupled_scaled_fast(s,f,w,wide_ellis_chi2=q['ellis_chi2'],dip_multipliers=P13.SMOOTH_DIP_MULTIPLIERS,max_width=P13.SMOOTH_MAX_WIDTH)
            z['p13b_smooth_bic_minus_ellis']=sm['bic_minus_ellis']
            z['p13b_smooth_pass']=sm['bic_minus_ellis']>=P13.SMOOTH_BIC_MIN
            if not z['p13b_smooth_pass']:
                z['p13b_status']='failed_smooth';return z
            # No full AGIS solution was ever passed to new CV. Reconstruct
            # it ONLY for unchanged in-sample deletion diagnostic nomination.
            qold=qs.compare(fq,wq,'joint')
            zq=UW.UltraWide(qs).compare(fq,wq,old=qold,warm_starts=[q],max_nfev=160,n_seeds=3)
            qe=UW.uw_evidence(qs,fq,wq,zq);qe['visit']=P8.match(group,qs.a.transit_id,qe.transit_id)
            z['agis_delta_replay_difference']=float(zq['delta']-r['p13_q_delta'])
            z['agis_improvement_replay_difference']=float(zq['ellis_improvement']-r['p13_q_improvement'])
            # Floating-point platform optimizer drift is tracked, not silently ignored.
            np.testing.assert_allclose(zq['delta'],r['p13_q_delta'],rtol=1e-4,atol=.05)
            np.testing.assert_allclose(zq['ellis_improvement'],r['p13_q_improvement'],rtol=1e-4,atol=.05)
            lovo=C.lovo_screen_uw(s,sid,f,c,shift,dat,tab,full_q=zq,agis_ev=qe,max_candidates=P13.LOVO_MAX_CANDIDATES)
            pd.DataFrame(lovo.pop('details')).to_csv(ep/'lovo_details.csv',index=False)
            l2vo=C.l2vo_screen_uw(s,sid,f,c,shift,dat,tab,full_q=zq,agis_ev=qe,max_visits=P13.L2VO_MAX_VISITS)
            pd.DataFrame(l2vo.pop('details')).to_csv(ep/'l2vo_details.csv',index=False)
            for t in (lovo,l2vo):z.update({'p13b_'+k:v for k,v in t.items()})
            gate=P13.evaluate_p13_flags(True,True,True,True,True,True,cv,scan,sm,lovo,l2vo)
            z.update({k.replace('p13_','p13b_',1):v for k,v in gate.items()})
            z['p13b_ablation_complete']=bool(lovo['lovo_n_candidates']==lovo['lovo_n_evaluated'] and l2vo['l2vo_n_pairs']==l2vo['l2vo_n_evaluated'])
            z['p13b_strict_screened']=bool(z['p13b_screened'] and z['p13b_ablation_complete'])
            return z
    except Exception as exc:
        z.update(p13b_status='error',p13b_error=repr(exc));(ep/'error.txt').write_text(traceback.format_exc());return z
    finally:
        z['p13b_seconds']=time.monotonic()-st
        F.D=dat

def write_record(r):
    z=replay_one(r)
    p=V/'shards'/z['replay_cohort']/(z['source_id']+'_'+z['trial']+'.json')
    p.parent.mkdir(parents=True,exist_ok=True)
    temp=p.with_suffix('.tmp');temp.write_text(json.dumps(z,default=lambda x:x.item() if hasattr(x,'item') else str(x)))
    temp.replace(p)
    return z

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=7);ap.add_argument('--retry-errors',action='store_true');args=ap.parse_args()
    d=load_baseline();V.mkdir(parents=True,exist_ok=True)
    # Hash-check every original injection, NOT just the eligible ones.
    for r in d.loc[d.trial.ne('real')].to_dict('records'):
        assert hashlib.sha256((ROOT/r['injection_path']).read_bytes()).hexdigest()==r['injection_sha256']
    print('baseline rows:',len(d),'simulation:',sum(d.trial.ne('real')),'real:',sum(d.trial.eq('real')),'eligible:',sum(d.p13_visit_pass.astype(bool)),flush=True)
    todo=[];carry=[]
    for r in d.to_dict('records'):
        p=V/'shards'/r['replay_cohort']/(r['source_id']+'_'+r['trial']+'.json')
        if p.exists() and not(args.retry_errors and json.loads(p.read_text())['p13b_status']=='error'):continue
        if r['p13_visit_pass']:todo.append(r)
        else:carry.append(replay_one(r))
    pd.DataFrame(carry).to_csv(V/'unchanged_upstream.csv',index=False)
    print('rereplay',len(todo),'upstream cached',len(carry),flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        jobs=[ex.submit(write_record,r) for r in todo]
        for i,fut in enumerate(as_completed(jobs),1):
            r=fut.result()
            print(f'{i}/{len(todo)} {r["replay_cohort"]} {r["source_id"]} {r["trial"]} old={r["p13_status"]} new={r["p13b_status"]} flag={r["p13b_screened"]} {r.get("p13b_seconds",0):.1f}s {r.get("p13b_error","")}',flush=True)
    zs=[json.loads(p.read_text()) for p in sorted((V/'shards').glob('*/*.json'))]
    merged=pd.concat([pd.read_csv(V/'unchanged_upstream.csv',dtype={'source_id':str,'trial':str}),pd.DataFrame(zs)],ignore_index=True)
    assert len(merged)==len(d) and not merged.duplicated(['replay_cohort','source_id','trial']).any()
    merged.to_csv(V/'replay_scores.csv',index=False)
    print(merged.groupby(['replay_cohort','p13b_status']).size().to_string(),flush=True)

if __name__=='__main__':main()
