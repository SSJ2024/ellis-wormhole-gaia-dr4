"""Posthoc known-corruption visit mapping for Phase11 P9 flags; never available for real data."""
import json,tempfile,numpy as np,pandas as pd
import phase11_simulate as S
from phase11_report import read
ROOT=S.ROOT;V=S.V
def main():
    d=read(V/'non_ellis_conditional_flags.csv');rows=[]
    for r in d[d.truth.isin(['visit_artifact','double_visit_artifact'])].itertuples():
        sid=r.source_id;dat=ROOT/r.data_dir;S.F.D=dat;s=S.F.Search(sid,1.,1.);c=S.P8.ccd_data(s,dat,sid);p,a=S.P8.quality_tables(s,c)
        group=S.P8.visits(s.a);orig=[int(r.visit)] if r.truth=='visit_artifact' else [int(r.visit1),int(r.visit2)];ids=set(s.a.transit_id[np.isin(group,orig)])
        qg=S.P8.visits(a);corrupted=set(qg[a.transit_id.isin(ids)]);nom=int(r.influence_top_visit)
        t=pd.read_csv(V/'evidence'/r.cohort/f'{sid}_{r.trial}'/'conditional_predictions.csv',dtype={'transit_id':str});gain=t.null_sq_pull-t.ellis_sq_pull
        out=dict(source_id=sid,cohort=r.cohort,trial=r.trial,truth=r.truth,nominated_visit=nom,simulated_corrupted_visits=';'.join(map(str,sorted(corrupted))),nominated_matches_corruption=nom in corrupted,known_corruption_gain=float(gain[t.visit.isin(corrupted)].sum()),total_gain=float(gain.sum()),gain_after_nominated=r.influence_gain_without_top,P10_flag=bool(r.influence_screened))
        with np.load(ROOT/r.injection_path) as ar:f=ar['G_flux'];ccd=ar['ccd_shift']
        fq=S.P8.match(f,s.p.transit_id,p.transit_id);wq=a.w.to_numpy()+S.P8.convert_shift(c,ccd,a.transit_id,agis=True)
        keep=~a.transit_id.isin(ids);remain=set(a.loc[keep,'transit_id'])
        try:
            with tempfile.TemporaryDirectory(prefix='p11-known-visit-') as tmp:
                ss=S.P8.create_subset(tmp,'oracle',sid,p[p.transit_id.isin(remain)],a[keep],25)
                if ss is None:out['oracle_refit_status']='unavailable'
                else:
                    q=S.P8.fit_subset(ss,S.P8.match(fq,p.transit_id,ss.p.transit_id),S.P8.match(wq,a.transit_id,ss.a.transit_id))
                    out.update(oracle_refit_status='evaluated',oracle_wide_delta=q['delta'],oracle_wide_improvement=q['ellis_improvement'],oracle_wide_initial_flag=bool(q['ellis_flag']))
        except Exception as exc:out.update(oracle_refit_status='failed',error=repr(exc))
        finally:S.F.D=dat
        rows.append(out);print('ORACLE',out,flush=True)
    pd.DataFrame(rows,columns=list(rows[0]) if rows else ['source_id','trial','truth','nominated_matches_corruption']).to_csv(V/'oracle_corruption_diagnostic.csv',index=False)
if __name__=='__main__':main()
