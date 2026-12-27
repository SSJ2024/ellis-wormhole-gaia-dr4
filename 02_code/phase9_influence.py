"""Post-hoc diagnostic of predictive evidence concentration, never changes Phase9 flags."""
import tempfile
from pathlib import Path
import numpy as np,pandas as pd
import dev_fit as F
import phase8_detector as P
from phase9_detector import ROOT,V,D
def metrics(path):
    t=pd.read_csv(path,dtype={'transit_id':str})
    t['gain']=t.null_sq_pull-t.ellis_sq_pull
    visits=t.groupby('visit').gain.sum();folds=t.groupby('fold').gain.sum();top=int(visits.idxmax())
    return dict(top_predictive_visit=top,top_positive_gain=float(visits.loc[top]),total_gain=float(visits.sum()),gain_without_top=float(visits.sum()-visits.loc[top]),max_positive_share=float(visits.loc[top]/visits.clip(lower=0).sum()) if visits.clip(lower=0).sum()>0 else np.nan,fold0_gain=float(folds.loc[0]),fold1_gain=float(folds.loc[1])),t
def refit(sid,dat,row,sim,met,t):
    F.D=dat;s=F.Search(sid,1.,1.);c=P.ccd_data(s,dat,sid);p,a=P.quality_tables(s,c)
    if sim:
        stem=V/'injections'/f"{sid}_{row['trial']}_{row['truth']}"
        ph=pd.read_csv(str(stem)+'_phot.csv',dtype={'transit_id':str});k=pd.read_csv(str(stem)+'_ccd_shift.csv',dtype={'transit_id':str})
        assert k[['transit_id','ccd','agis']].reset_index(drop=True).equals(c[['transit_id','ccd','agis']].reset_index(drop=True))
        f=ph.flux.to_numpy();shift=k['shift'].to_numpy()
    else:f=s.ft;shift=np.zeros(len(c))
    fq=P.match(f,s.p.transit_id,p.transit_id);wq=a.w.to_numpy()+P.convert_shift(c,shift,a.transit_id,agis=True)
    vv=P.visits(a);top=met['top_predictive_visit'];masks={'max_predictive_gain':vv==top}
    if sim and row['truth']=='visit_artifact':
        ids=set(s.a.transit_id[P.visits(s.a)==int(row['visit'])])
        actual=set(a.transit_id[a.transit_id.isin(ids)]);vset=set(vv[a.transit_id.isin(actual)])
        masks['oracle_corrupted_visit']=np.isin(vv,list(vset))
        met.update(injected_visit=int(row['visit']),n_corrupted_transits_in_quality=len(actual),quality_visits_corrupted=','.join(map(str,sorted(vset))),locked_deletion_hit_corrupted=bool(int(row['removed_visit']) in vset),top_prediction_hit_corrupted=bool(top in vset))
    with tempfile.TemporaryDirectory(prefix='phase9-influence-') as tmp:
        try:
            for label,mask in masks.items():
                ids=set(a.transit_id[~mask]);ps=p[p.transit_id.isin(ids)];aa=a[a.transit_id.isin(ids)]
                ss=P.create_subset(tmp,label,sid,ps,aa,25)
                met[label+'_n']=len(aa)
                if ss is None:continue
                q=P.fit_subset(ss,P.match(fq,p.transit_id,ss.p.transit_id),P.match(wq,a.transit_id,ss.a.transit_id))
                met.update({label+'_delta':q['delta'],label+'_improvement':q['ellis_improvement'],label+'_initial_pass':bool(q['ellis_flag'])})
        finally:F.D=dat
def main():
    out=[]
    sim=pd.read_csv(V/'injection_scores.csv',dtype={'source_id':str,'trial':str})
    for row in sim[sim.conditional_status.eq('evaluated')].to_dict('records'):
        sid=row['source_id'];stem=V/'evidence'/f"{sid}_{row['trial']}_{row['truth']}";m,t=metrics(stem/'conditional_predictions.csv')
        if row['conditional_predictive']:refit(sid,ROOT/'01_data/phase8',row,True,m,t)
        out.append(dict(source_id=sid,trial=row['trial'],truth=row['truth'],conditional_predictive=row['conditional_predictive'],**m))
    if (V/'real/scores.csv').exists():
        real=pd.read_csv(V/'real/scores.csv',dtype={'source_id':str})
        for row in real[real.conditional_status.eq('evaluated')].to_dict('records'):
            sid=row['source_id'];m,t=metrics(V/'real'/sid/'conditional_predictions.csv')
            if row['conditional_predictive']:refit(sid,D,row,False,m,t)
            out.append(dict(source_id=sid,trial='observed',truth='real',conditional_predictive=row['conditional_predictive'],**m))
    pd.DataFrame(out).to_csv(V/'posthoc_influence.csv',index=False);print('INFLUENCE',len(out),flush=True)
if __name__=='__main__':main()
