"""Independent consistency audit of Phase 10 manifests, signals, evidence and classification."""
import json, hashlib, zipfile, concurrent.futures as cf
from pathlib import Path
import numpy as np, pandas as pd
from prepare import matrix
import dev_fit as F, phase8_detector as P8, phase10_simulate as S, phase10_influence as I
ROOT=F.ROOT;V=ROOT/'03_validation/phase10';D=ROOT/'01_data/phase10'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return pd.read_csv(p,dtype={'source_id':str,'transit_id':str,'trial':str})
def near(x,y):np.testing.assert_allclose(x,y,rtol=1e-8,atol=1e-7)
def manifest(paths,dest):
    d={str(p.relative_to(ROOT)):sha(p) for p in sorted(paths) if p.is_file() and not p.name.endswith(('.tmp','.download'))}
    dest.write_text(json.dumps(d,indent=2)+'\n');return len(d)
def pred(s,c,r,ep,f,shift):
    if r['wide_after_orbit']:
        z=read(ep/'full_evidence.csv')
        near(z.gap.sum(),r['wide_delta'])
        near((z.al_p-z.al_e).sum(),r['delta_al'])
    if r['conditional_status']=='evaluated':
        t=read(ep/'conditional_predictions.csv')
        p,a=P8.quality_tables(s,c);g=P8.visits(a);assert t.transit_id.is_unique and set(t.transit_id)==set(a.transit_id)
        assert np.array_equal(t.visit,P8.match(g,a.transit_id,t.transit_id))
        assert np.array_equal(t.fold,1-t.visit%2)
        near(t.observed_al,P8.match(a.w.to_numpy()+P8.convert_shift(c,shift,a.transit_id,agis=True),a.transit_id,t.transit_id))
        for name in ['point','ellis','null']:
            near(((t.observed_al-t[name+'_prediction'])/t.sigma)**2,t[name+'_sq_pull'])
            near(t[name+'_sq_pull'].sum(),r['conditional_'+name+'_chi2'])
            for fold in [0,1]:
                m=t.fold==fold;near(t.loc[m,name+'_sq_pull'].sum(),r[f'conditional_fold{fold}_{name}_test_chi2'])
                assert m.sum()==r[f'conditional_fold{fold}_test_al_n']
                assert len(t)-m.sum()==r[f'conditional_fold{fold}_train_al_n']
                assert len(t)==r[f'conditional_fold{fold}_train_g_n']
        near((t.null_sq_pull-t.ellis_sq_pull).sum(),r['conditional_null_gap'])
        near((t.point_sq_pull-t.ellis_sq_pull).sum(),r['conditional_point_gap'])
        assert bool(r['conditional_predictive'])==(r['conditional_null_gap']>=9 and r['conditional_point_gap']>=-9)
        if r['conditional_predictive']:
            z=I.gain_metrics(t)
            for k,v in z.items(): near(v,r[k])
            keep=g!=z['influence_top_visit'];assert keep.sum()==r['influence_remaining_n'] and (~keep).sum()==r['influence_removed_n']
            assert bool(r['influence_ablation_pass'])==(z['influence_gain_without_top']>=9)
            if r['influence_status']=='evaluated':
                assert keep.sum()>=25 and np.linalg.matrix_rank(matrix(a.loc[keep]))>=5
                assert bool(r['influence_refit_pass'])==(r['influence_refit_delta']>=15 and r['influence_refit_improvement']>=25)
            else:assert not r['influence_screened']
            assert bool(r['influence_screened'])==(r['influence_status']=='evaluated' and r['influence_ablation_pass'] and r['influence_refit_pass'])
        return 1
    assert not r['conditional_predictive'];return 0
def nested(r):
    assert not r['influence_screened'] or r['conditional_predictive']
    assert not r['conditional_predictive'] or r['joint_supported']
    assert not r['joint_supported'] or r['wide_after_orbit']
    assert not r['predictive_screened'] or r['quality_screened']
    assert not r['quality_screened'] or r['wide_after_orbit']
    if r['wide_after_orbit']:
        assert r['wide_ellis_chi2']<=r['old_ellis_chi2']+1e-6 and r['wide_point_chi2']<=r['old_point_chi2']+1e-6
    if r['quality_screened']:
        assert all(r[k]==True for k in ['channel_pass','absolute_pass','conventional_pass','quality_initial','quality_channel_pass','quality_absolute_pass','visit_pass'])
        if r['predictive_status']=='evaluated':
            assert r['predictive_screened']==(r['predictive_null_gap']>=9 and r['predictive_point_gap']>=0)
            for name in ['null','point','ellis']:
                near(r['predictive_'+name+'_chi2'],r['fold0_'+name+'_test_chi2']+r['fold1_'+name+'_test_chi2'])
    if r['joint_supported']:
        assert all(r[k]==True for k in ['joint_full_channel','joint_quality_channel','absolute_pass','conventional_pass','quality_initial','quality_absolute_pass','visit_pass'])
def check_group(job):
    sid,g,ph,nu=job
    assert len(g)==13 and g.truth.value_counts()['ellis']==4 and g.truth.value_counts()['point']==4
    F.D=ROOT/g.data_dir.iloc[0];s=F.Search(sid,1.,1.);c=P8.ccd_data(s,F.D,sid)
    names=set();evidence=0;events=0
    for r in g.to_dict('records'):
        nested(r)
        stem=f"{sid}_{r['trial']}_{r['truth']}";assert stem not in names;names.add(stem)
        true=ph[ph.trial==r['trial']] if r['truth'] in ['point','ellis'] else nu[nu.trial==r['trial']]
        assert len(true)==1;draw=true.iloc[0].to_dict();draw['truth']=r['truth']
        ratio,shift=S.signals(s,c,draw);w=P8.convert_shift(c,shift,s.a.transit_id);f=s.ft+s.fbase*(ratio-1)
        p=read(V/'injections'/(stem+'_phot.csv'));a=read(V/'injections'/(stem+'_ast.csv'));ccd=read(V/'injections'/(stem+'_ccd_shift.csv'))
        assert p.transit_id.tolist()==s.p.transit_id.tolist() and a.transit_id.tolist()==s.a.transit_id.tolist()
        assert ccd.transit_id.tolist()==c.transit_id.tolist() and ccd.ccd.tolist()==c.ccd.tolist() and ccd.agis.tolist()==c.agis.tolist()
        near(p.ratio,ratio);near(p.error,s.sf);near(p.flux,f);near(p.time,s.tp)
        near(a['shift'],w);near(a.al,s.wa+w);near(a.error,s.sw);near(a.time,s.ta);near(ccd['shift'],shift)
        evidence+=pred(s,c,r,V/'evidence'/stem,f,shift);events+=1
    return names,evidence,events
def main():
    out={};out['protocol_sha256']=sha(V/'PROTOCOL.md');assert out['protocol_sha256']==(V/'protocol_sha256.txt').read_text().split()[0]
    frozen=json.loads((V/'frozen_code.json').read_text())
    prev=ROOT.parent/'Ellis_Wormhole_Week9_Conditional_Prediction_Checkpoint.zip'
    with zipfile.ZipFile(prev) as z:
        for k,h in frozen.items():
            assert sha(ROOT/'02_code'/k)==h
            n=next(n for n in z.namelist() if n.endswith('/02_code/'+k))
            assert hashlib.sha256(z.read(n)).hexdigest()==h
    out['frozen_code_files']=len(frozen);print('Verified frozen protocol and',len(frozen),'inherited code modules',flush=True)
    for k,h in json.loads((V/'phase10_code_manifest.json').read_text()).items():assert sha(ROOT/'02_code'/k)==h
    catalogue=json.loads((V/'catalogue_manifest.json').read_text())
    for r in catalogue:
        if 'file' in r and 'sha256' in r:assert sha(ROOT/r['file'])==r['sha256']
    sample=read(D/'sample.csv');assert sample.source_id.is_unique and not sample.previously_seen.any()
    prior={'4511290951726598656'}
    for p in ROOT.glob('01_data/*/sample.csv'):
        if p.parent!=D:prior.update(read(p).source_id)
    assert not set(sample.source_id)&prior
    for (_, _),g in sample.groupby(['field','group'],sort=False):
        assert g.random_index.is_monotonic_increasing
    batches=json.loads((V/'real/batch_manifest.json').read_text());received={}
    for r in batches:
        if 'file' in r and 'sha256' in r:assert sha(ROOT/r['file'])==r['sha256']
        for x in r['received']:
            assert sha(ROOT/x['file'])==x['sha256'];assert len(read(ROOT/x['file']))==x['rows']
            received[(x['source_id'],r['product'])]=x['sha256']
    audit=read(V/'real/audit.csv');assert set(audit.source_id)==set(sample.source_id)
    ingest=read(V/'real/ingest.csv');reals=read(V/'real/scores.csv')
    assert set(audit.loc[audit.ingested,'source_id'])==set(ingest.loc[ingest.status=='ok','source_id'])
    assert set(audit.loc[audit.scored,'source_id'])==set(reals.source_id)
    for r in audit.to_dict('records'):
        assert r['has_phot']==((r['source_id'],'epoch_photometry') in received)
        assert r['has_ast']==((r['source_id'],'epoch_astrometry') in received)
    predn=0
    for r in reals.to_dict('records'):
        F.D=D;s=F.Search(r['source_id'],1.,1.);c=P8.ccd_data(s,D,r['source_id']);nested(r)
        predn+=pred(s,c,r,V/'real'/r['source_id'],s.ft,np.zeros(len(c)))
    print('Verified raw batch product hashes and real-source conditional evidence',len(received),'products',len(reals),'scores',flush=True)
    out.update(prospective_selected=len(sample),prospective_raw_pairs=int((audit.has_phot&audit.has_ast).sum()),prospective_scored=len(reals),real_conditional_evidence=predn,verified_raw_products=len(received))
    cohorts={};predn=0;events=0;names=set();previous=S.prior_injections();used=set()
    for which in ['archive_transfer','fresh']:
        dest=V/which;status=json.loads((dest/'status.json').read_text());d=S.cohort(which)
        if d.empty:cohorts[which]={'planned':0,'scored':0};continue
        for k,h in json.loads((dest/'draws_manifest.json').read_text()).items():assert sha(dest/k)==h
        ph,nu=S.draws(d)
        for p,frame in [('simulation_cadences.csv',d),('draws.csv',ph),('nuisance_draws.csv',nu)]:
            pd.testing.assert_frame_equal(read(dest/p),frame,check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-10)
        assert not set(d.source_id)&(previous|used);used.update(d.source_id)
        rr=read(dest/'injection_scores.csv')
        assert not rr.duplicated(['source_id','trial','truth']).any()
        assert len(rr)==status['scored_events']
        assert set(rr.source_id)<=set(d.source_id)
        if status['status']=='complete':assert set(rr.source_id)==set(d.source_id) and len(rr)==len(d)*13
        cohort_evidence=0;cohort_events=0
        jobs=[(sid,g,ph[ph.source_id==sid],nu[nu.source_id==sid]) for sid,g in rr.groupby('source_id')]
        with cf.ProcessPoolExecutor(max_workers=6) as pool:
            for group in cf.as_completed([pool.submit(check_group,j) for j in jobs]):
                nn,ee,ne=group.result();assert not names&nn;names.update(nn);cohort_evidence+=ee;cohort_events+=ne
                if cohort_events%65==0 or cohort_events==len(rr):print('Reconstructed',which,cohort_events,'/',len(rr),'events',flush=True)
        cohorts[which]={'cadences':len(d),'planned':len(d)*13,'scored':cohort_events,'conditional_evidence':cohort_evidence,'status':status['status']}
        events+=cohort_events;predn+=cohort_evidence
    out['cohorts']=cohorts;out['simulation_events_verified']=events;out['simulation_conditional_evidence_verified']=predn
    out['injection_files_hashed']=manifest((V/'injections').glob('*.csv'),V/'injection_file_manifest.json')
    out['new_data_files_hashed']=manifest(D.rglob('*.csv'),V/'raw_derived_manifest.json')
    out['evidence_files_hashed']=manifest([* (V/'evidence').rglob('*.csv'),*(V/'real').glob('*/*.csv')],V/'evidence_file_manifest.json')
    out['status']='passed';(V/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
