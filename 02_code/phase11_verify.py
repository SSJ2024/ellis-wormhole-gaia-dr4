"""Audit frozen baseline and exact injected arrays, score membership and nested gates.
This does NOT independently re-optimize each numerical fit."""
import argparse, concurrent.futures as cf, hashlib, json, zipfile, zlib
from pathlib import Path
import numpy as np, pandas as pd
import phase11_simulate as S
from phase10_influence import gain_metrics
ROOT=S.ROOT;V=S.V
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return pd.read_csv(p,dtype={'source_id':str,'trial':str,'old_drop_transit':str,'wide_drop_transit':str},low_memory=False)
def flag(row,k):return row.get(k,False)==True
def num(row,k):return float(row.get(k,np.nan))
def validate_gates(row,ep):
    # Gate verification from saved stage metrics, not independent optimizer run.
    assert not flag(row,'predictive_screened') or flag(row,'quality_screened')
    assert not flag(row,'quality_screened') or flag(row,'wide_after_orbit')
    assert not flag(row,'joint_supported') or flag(row,'wide_after_orbit')
    assert not flag(row,'conditional_predictive') or flag(row,'joint_supported')
    assert not flag(row,'influence_screened') or flag(row,'conditional_predictive')
    if row.get('conditional_status')=='evaluated':
        t=pd.read_csv(ep/'conditional_predictions.csv',dtype={'transit_id':str})
        assert len(t)>0 and t.transit_id.is_unique and set(t.fold.unique())=={0,1}
        assert np.array_equal(t.fold.to_numpy(),1-t.visit.to_numpy()%2)
        for name in ['null','point','ellis']:
            pull=((t.observed_al-t[name+'_prediction'])/t.sigma)**2
            np.testing.assert_allclose(pull,t[name+'_sq_pull'],rtol=1e-7,atol=1e-6)
            np.testing.assert_allclose(pull.sum(),num(row,'conditional_'+name+'_chi2'),rtol=1e-7,atol=1e-6)
        ng=t.null_sq_pull.sum()-t.ellis_sq_pull.sum();pg=t.point_sq_pull.sum()-t.ellis_sq_pull.sum()
        np.testing.assert_allclose([ng,pg],[num(row,'conditional_null_gap'),num(row,'conditional_point_gap')],rtol=1e-7,atol=1e-6)
        assert flag(row,'conditional_predictive')==bool(num(row,'conditional_null_gap')>=9 and num(row,'conditional_point_gap')>=-9)
        if flag(row,'conditional_predictive') and row.get('influence_status')=='evaluated':
            m=gain_metrics(t)
            for k,val in m.items():np.testing.assert_allclose(val,num(row,k),rtol=1e-7,atol=1e-6)
            assert flag(row,'influence_ablation_pass')==bool(num(row,'influence_gain_without_top')>=9)
            assert flag(row,'influence_refit_pass')==bool(num(row,'influence_refit_delta')>=15 and num(row,'influence_refit_improvement')>=25)
            assert flag(row,'influence_screened')==(flag(row,'influence_ablation_pass') and flag(row,'influence_refit_pass'))
        return 1
    return 0
def work(job):
    sid,which,draws,scores=job;S.F.D=ROOT/draws[0]['data_dir'];s=S.F.Search(sid,1.,1.);c=S.P8.ccd_data(s,S.F.D,sid)
    d={r['trial']:r for r in draws};assert len(d)==len(draws)
    evid=0;files=[]
    for row in scores:
        r={k:v for k,v in d[row['trial']].items() if not pd.isna(v)}
        assert r['truth']==row['truth'] and r['source_id']==row['source_id']
        ratio,shift=S.signals(s,c,r);alshift=S.P8.convert_shift(c,shift,s.a.transit_id);f=s.ft+s.fbase*(ratio-1);w=s.wa+alshift
        p=ROOT/row['injection_path'];assert sha(p)==row['injection_sha256']
        with np.load(p,allow_pickle=False) as o:
            for k,x in [('ratio',ratio),('ccd_shift',shift),('G_flux',f),('AL',w),('al_shift',alshift)]:np.testing.assert_allclose(o[k],x,rtol=1e-7,atol=1e-6)
        ep=V/'evidence'/which/f"{sid}_{row['trial']}"
        evid+=validate_gates(row,ep);files.append(dict(path=str(p.relative_to(ROOT)),sha256=row['injection_sha256'],bytes=p.stat().st_size))
    return dict(source_id=sid,cohort=which,n=len(scores),conditional_evidence=evid,files=files)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=7);args=ap.parse_args()
    frozen=json.loads((V/'frozen_code.json').read_text())
    for name,h in frozen.items():assert sha(ROOT/'02_code'/name)==h,name
    for checksum_manifest in ['initial_code_sha256.txt','real_code_sha256.txt','real_stream_code_sha256.txt']:
        mp=V/checksum_manifest
        if mp.exists():
            for line in mp.read_text().splitlines():
                h,rel=line.split(maxsplit=1);assert sha(ROOT/rel.strip())==h,rel
    proto=(V/'protocol_sha256.txt').read_text().split()[0];assert sha(V/'PROTOCOL.md')==proto
    chk=ROOT.parent/'Ellis_Wormhole_Week10_Predictive_Influence_Checkpoint.zip'
    manifest=json.loads((ROOT/'PHASE10_ARCHIVE_MANIFEST.json').read_text())
    assert sha(chk)==manifest['sha256']
    inherited=0
    with zipfile.ZipFile(chk) as z:
        for info in z.infolist():
            if info.is_dir():continue
            rel=Path(info.filename).relative_to('Ellis_Wormhole')
            if str(rel)=='README.md':continue
            p=ROOT/rel
            assert p.exists() and p.stat().st_size==info.file_size and zlib.crc32(p.read_bytes())==info.CRC,str(rel)
            inherited+=1
    print('BASELINE',inherited,'unchanged files; frozen',len(frozen),'modules',flush=True)
    jobs=[]; status={}
    for which in ['calibration','transfer']:
        dest=V/which
        if not (dest/'draws.csv').exists():status[which]={'status':'not_run','planned':None,'scored':0};continue
        manifest=json.loads((dest/'draws_manifest.json').read_text())
        for n,h in manifest.items():assert sha(dest/n)==h
        d=read(dest/'draws.csv')
        if not (dest/'injection_scores.csv').exists():S.combine(which)
        s=read(dest/'injection_scores.csv')
        assert not s.duplicated(['source_id','trial']).any()
        assert set(zip(s.source_id,s.trial))<=set(zip(d.source_id,d.trial))
        status[which]=dict(planned=len(d),scored=len(s),source_clusters=s.source_id.nunique(),status='complete' if len(s)==len(d) else 'incomplete')
        for sid,g in s.groupby('source_id'):jobs.append((sid,which,d[d.source_id.eq(sid)].to_dict('records'),g.to_dict('records')))
    done=[]
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for fut in cf.as_completed([pool.submit(work,j) for j in jobs]):
            result=fut.result();done.append(result)
            print('AUDIT',result['cohort'],result['source_id'],result['n'],result['conditional_evidence'],flush=True)
    real=0;revid=0
    if (V/'real/scores.csv').exists():
        r=read(V/'real/scores.csv');a=read(V/'real/audit.csv')
        assert r.source_id.is_unique and set(r.source_id)==set(a.loc[a.scored.eq(True),'source_id'])
        for row in r.to_dict('records'):revid+=validate_gates(row,V/'real'/row['source_id']);real+=1
        assert (a.loc[a.scored.eq(True),'ingested']==True).all()
        assert (a.loc[a.ingested.eq(True),'has_phot']==True).all() and (a.loc[a.ingested.eq(True),'has_ast']==True).all()
    # Verify catalogue target cohort and acquired split products against acquisition manifests.
    if (ROOT/'01_data/phase11/sample.csv').exists():
        sample=read(ROOT/'01_data/phase11/sample.csv')
        prior={'4511290951726598656'}
        for pp in (ROOT/'01_data').glob('*/sample.csv'):
            if pp.parent.name!='phase11':prior.update(read(pp).source_id)
        assert sample.source_id.is_unique and set(sample.loc[sample.previously_seen.eq(False),'source_id']).isdisjoint(prior)
        expected={'stable':16,'classified':9,'unclassified':24}
        if len(sample):
            assert sample.groupby(['field','group']).size().le(pd.Series({k:expected[k[1]] for k in sample.groupby(['field','group']).size().index})).all()
            assert sample.phot_g_mean_mag.between(15,19).all()
            stable=sample.group.eq('stable')
            assert (sample.loc[stable,'ruwe']<1.4).all() and (sample.loc[stable,'astrometric_matched_transits']>=45).all()
            assert (sample.loc[~stable,'ruwe']<2).all() and (sample.loc[~stable,'astrometric_matched_transits']>=30).all()
        if (V/'real/batch_manifest.json').exists():
            received={}
            for rec in json.loads((V/'real/batch_manifest.json').read_text()):
                if rec.get('status')=='ok':
                    assert sha(ROOT/rec['file'])==rec['sha256']
                    for x in rec['received']:received[(x['source_id'],rec['product'])]=x
            for x in received.values():assert sha(ROOT/x['file'])==x['sha256']
            acq=read(V/'real/acquisition_audit.csv')
            assert len(acq)==len(sample) and set(acq.source_id)==set(sample.source_id)
            assert all(bool(x.has_phot)==((x.source_id,'epoch_photometry') in received) and bool(x.has_ast)==((x.source_id,'epoch_astrometry') in received) for x in acq.itertuples())
    files=[f for r in done for f in r['files']]
    pd.DataFrame(files).sort_values('path').to_csv(V/'injection_file_manifest.csv',index=False)
    # All new raw/derived and evidence given an immutable byte hash.
    fs=[]
    for directory in [ROOT/'01_data/phase11',V/'evidence',V/'real']:
        for p in sorted(directory.rglob('*')):
            if p.is_file() and not p.name.endswith('.tmp'):fs.append(dict(path=str(p.relative_to(ROOT)),sha256=sha(p),bytes=p.stat().st_size))
    pd.DataFrame(fs,columns=['path','sha256','bytes']).to_csv(V/'acquisition_evidence_manifest.csv',index=False)
    verified=dict(status='passed',protocol_sha256=proto,inherited_files_verified=inherited,frozen_modules_verified=len(frozen),simulation_events_verified=sum(r['n'] for r in done),injection_arrays_verified=len(files),conditional_sim_evidence=sum(r['conditional_evidence'] for r in done),real_sources_checked=real,conditional_real_evidence=revid,acquisition_evidence_files_hashed=len(fs),cohorts=status,scope='recreated every completed synthetic input and verified score membership, nested boolean rules, saved conditional residuals and influence arithmetic; not a full independent refit')
    S.dump(V/'verification.json',verified);print(json.dumps(verified,indent=2),flush=True)
if __name__=='__main__':main()
