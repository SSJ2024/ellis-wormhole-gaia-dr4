"""Check new source disjointness, locked trials, NPZs and conditional predictions."""
import json,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np,pandas as pd
from phase13b_verify_archive import verify_source
ROOT=Path(__file__).resolve().parents[1]
V=ROOT/'03_validation/phase13b'
def main():
    prior=set()
    for p in (ROOT/'01_data').glob('*/sample.csv'):
        if p.parent.name!='phase13b_fresh':prior.update(pd.read_csv(p,dtype={'source_id':str}).source_id)
    old_sim=set()
    for path in ('phase12_holdout','phase13_holdout'):
        old_sim.update(pd.read_csv(ROOT/'03_validation'/path/'sim/draws.csv',dtype={'source_id':str}).source_id)
    report={}
    sets=[]
    for label,dat in [('fresh','phase13b_fresh'),('transfer','phase13_hunt')]:
        p=ROOT/'03_validation'/f'phase13b_{label}'/'sim'
        if not (p/'injection_scores.csv').exists():continue
        d=pd.read_csv(p/'draws.csv',dtype={'source_id':str,'trial':str})
        assert hashlib.sha256((p/'draws.csv').read_bytes()).hexdigest()==json.loads((p/'draws_manifest.json').read_text())['draws_sha256']
        s=pd.read_csv(p/'injection_scores.csv',dtype={'source_id':str,'trial':str},low_memory=False)
        assert len(s)==len(d) and not s.duplicated(['source_id','trial']).any()
        ids=set(s.source_id);sets.append(ids);assert ids.isdisjoint(old_sim)
        if label=='fresh':assert ids.isdisjoint(prior)
        if label=='transfer':assert ids<=set(pd.read_csv(ROOT/'01_data/phase13_hunt/sample.csv',dtype={'source_id':str}).source_id)
        assert set(d.groupby('source_id').size())=={14}
        d=d.merge(s[['source_id','trial','injection_path','injection_sha256']],on=['source_id','trial'],validate='one_to_one')
        fold_n=0;detailed=[]
        with ProcessPoolExecutor(max_workers=3) as ex:
            jobs=[ex.submit(verify_source,('01_data/'+dat,sid,g.to_dict('records'))) for sid,g in d.groupby('source_id')]
            for j in as_completed(jobs):detailed+=j.result()
        for r in s.to_dict('records'):
            ep=p/'evidence'/(r['source_id']+'_'+r['trial'])
            cvp=ep/'p13b_cv_predictions.csv'
            if not cvp.exists():continue
            a=pd.read_csv(cvp,dtype={'transit_id':str})
            assert a.transit_id.is_unique
            assert a.fold.nunique()==int(r['p13b_cv_folds'])
            for model in ('null','point','ellis'):
                np.testing.assert_allclose(((a.observed_al-a[model+'_pred_al'])/a.sigma_al)**2,a[model+'_sq_pull'],rtol=1e-8,atol=1e-7)
            np.testing.assert_allclose(a.null_sq_pull.sum()-a.ellis_sq_pull.sum(),r['p13b_cv_null_gap'],rtol=1e-8,atol=1e-7)
            np.testing.assert_allclose(a.point_sq_pull.sum()-a.ellis_sq_pull.sum(),r['p13b_cv_point_gap'],rtol=1e-8,atol=1e-7)
            fold_n+=1
        assert len(detailed)==len(s)
        pd.DataFrame(detailed).to_csv(V/f'{label}_injection_reconstruction.csv',index=False)
        report[label]={'source_clusters':len(ids),'verified_injections':len(detailed),'checked_fold_evidence_events':fold_n,'sample_disjoint_from_earlier_injections':True,'source_id_disjoint_from_all_previous_samples':label=='fresh'}
    if len(sets)==2:assert sets[0].isdisjoint(sets[1])
    (V/'new_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))
if __name__=='__main__':main()
