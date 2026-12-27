"""Reconcile Phase9 injection and prediction files; verify immutable Phase8 code."""
import hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
import dev_fit as F
from phase8_detector import ROOT,ccd_data,quality_tables,convert_shift
from phase9_detector import V,D
from phase9_simulate import DAT,draw,signals
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    frozen=['dev_fit.py','holdout_fit.py','dev_prepare.py','prepare.py','lens.py','finite_source.py','dip_veto.py','phase6_wide.py','phase6_orbit.py','phase8_detector.py','phase8_simulate.py']
    prior=ROOT.parent/'Ellis_Wormhole_Week8_Quality_Aware_Detector_Checkpoint.zip'
    with zipfile.ZipFile(prior) as z:
        for name in frozen:
            assert (ROOT/'02_code'/name).read_bytes()==z.read('Ellis_Wormhole/02_code/'+name),name
    x=pd.read_csv(V/'injection_scores.csv',dtype={'source_id':str,'trial':str});assert len(x)==210 and not x.duplicated(['source_id','trial','truth']).any()
    assert x.groupby('truth').size().to_dict()=={'aperiodic_blend':30,'ellis':60,'multivisit_confound':30,'point':60,'visit_artifact':30}
    assert list(x.groupby('source_id').size())==[7]*30
    assert not (x.quality_screened&~x.wide_after_orbit).any() and not (x.predictive_screened&~x.quality_screened).any()
    assert not (x.joint_supported&~x.wide_after_orbit).any() and not (x.conditional_predictive&~x.joint_supported).any()
    assert (x.wide_ellis_chi2<=x.old_ellis_chi2+1e-6).all() and (x.wide_point_chi2<=x.old_point_chi2+1e-6).all()
    draws,nu,cohort=draw()
    for dat,name in [(draws,'draws.csv'),(nu,'nuisance_draws.csv'),(cohort,'simulation_cadences.csv')]:
        pd.testing.assert_frame_equal(dat,pd.read_csv(V/name,dtype={'source_id':str,'trial':str,'phot_variable_best_class':object}),check_exact=False,rtol=1e-12,atol=1e-12)
    hashes={}
    for sid,g in x.groupby('source_id'):
        F.D=DAT;s=F.Search(sid,1.,1.);c=ccd_data(s,DAT,sid);pq,aq=quality_tables(s,c)
        for r in g.to_dict('records'):
            stem=V/'injections'/f"{sid}_{r['trial']}_{r['truth']}"
            tables=[]
            for suffix in ['_phot.csv','_ast.csv','_ccd_shift.csv']:
                p=Path(str(stem)+suffix);hashes[p.name]=sha(p);tables.append(pd.read_csv(p,dtype={'transit_id':str}))
            p,a,k=tables
            assert list(p.transit_id)==list(s.p.transit_id) and list(a.transit_id)==list(s.a.transit_id)
            assert k[['transit_id','ccd','agis']].reset_index(drop=True).equals(c[['transit_id','ccd','agis']].reset_index(drop=True))
            np.testing.assert_allclose(p.error,s.sf,rtol=1e-11);np.testing.assert_allclose(a.error,s.sw,rtol=1e-11)
            ratio,shift=signals(s,c,r)
            np.testing.assert_allclose(p.ratio,ratio,rtol=1e-9,atol=1e-10);np.testing.assert_allclose(k['shift'],shift,rtol=1e-8,atol=1e-9)
            np.testing.assert_allclose(p.flux,s.ft+s.fbase*(ratio-1),rtol=1e-9,atol=1e-8)
            np.testing.assert_allclose(a.al,s.wa+convert_shift(c,shift,s.a.transit_id),rtol=1e-9,atol=1e-8)
            if r['wide_after_orbit']:
                e=pd.read_csv(V/'evidence'/f"{sid}_{r['trial']}_{r['truth']}"/'full_evidence.csv')
                np.testing.assert_allclose(e.gap.sum(),r['wide_delta'],rtol=1e-8,atol=1e-5)
                np.testing.assert_allclose((e.al_p-e.al_e).sum(),r['delta_al'],rtol=1e-8,atol=1e-5)
            if r['quality_screened']:
                assert all(r[k] for k in ['channel_pass','absolute_pass','conventional_pass','quality_initial','quality_channel_pass','quality_absolute_pass','visit_pass'])
                assert r['predictive_status']=='evaluated'
                assert r['predictive_screened']==(r['predictive_null_gap']>=9 and r['predictive_point_gap']>=0)
                for name in ['null','point','ellis']:
                    np.testing.assert_allclose(r['predictive_'+name+'_chi2'],r['fold0_'+name+'_test_chi2']+r['fold1_'+name+'_test_chi2'])
            if r['joint_supported']:
                assert all(r[v]==True for v in ['joint_full_channel','joint_quality_channel','absolute_pass','conventional_pass','quality_initial','quality_absolute_pass','visit_pass'])
                if r['conditional_status']=='evaluated':
                    t=pd.read_csv(V/'evidence'/f"{sid}_{r['trial']}_{r['truth']}"/'conditional_predictions.csv',dtype={'transit_id':str})
                    assert t.transit_id.is_unique and set(t.transit_id)==set(aq.transit_id)
                    for name in ['null','point','ellis']:
                        np.testing.assert_allclose(t[name+'_sq_pull'].sum(),r['conditional_'+name+'_chi2'])
                        np.testing.assert_allclose(((t.observed_al-t[name+'_prediction'])/t.sigma)**2,t[name+'_sq_pull'],rtol=1e-7,atol=1e-7)
                    assert r['conditional_predictive']==(r['conditional_null_gap']>=9 and r['conditional_point_gap']>=-9)
                    for k in [0,1]:
                        assert (t[t.fold==k].visit%2!=k).all()
                        assert r[f'conditional_fold{k}_train_al_n']+r[f'conditional_fold{k}_test_al_n']==len(t)
                        assert r[f'conditional_fold{k}_train_g_n']==len(t)
    assert len(hashes)==630
    (V/'injection_file_manifest.json').write_text(json.dumps(hashes,indent=2))
    verification=dict(frozen_code_files_equal_phase8=frozen,verified_injection_files=len(hashes),verified_events=len(x),protocol_sha256=sha(V/'PROTOCOL.md'),detector_sha256=sha(ROOT/'02_code/phase9_detector.py'),draws_manifest_sha256=sha(V/'draws_manifest.json'))
    (V/'verification.json').write_text(json.dumps(verification,indent=2));print('VERIFIED',len(x),'events,',len(hashes),'files; 11 frozen code files')
if __name__=='__main__':main()
