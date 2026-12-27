"""Retrospective development bridge, no modification of Phase8 records."""
import concurrent.futures as cf
import numpy as np,pandas as pd
import dev_fit as F
from phase8_detector import ccd_data
from phase9_detector import ROOT,V,screen
def worker(job):
    dat,row,sim=job;sid=row['source_id'];F.D=dat;s=F.Search(sid,1.,1.);c=ccd_data(s,dat,sid)
    if sim:
        trial=row['trial'];truth=row['truth'];stem=ROOT/'03_validation/phase8/injections'/f"{sid}_{trial}_{truth}"
        p=pd.read_csv(str(stem)+'_phot.csv',dtype={'transit_id':str});a=pd.read_csv(str(stem)+'_ast.csv',dtype={'transit_id':str});k=pd.read_csv(str(stem)+'_ccd_shift.csv',dtype={'transit_id':str})
        assert list(p.transit_id)==list(s.p.transit_id) and list(a.transit_id)==list(s.a.transit_id)
        assert k[['transit_id','ccd','agis']].reset_index(drop=True).equals(c[['transit_id','ccd','agis']].reset_index(drop=True))
        f=p.flux.to_numpy();w=a.al.to_numpy();shift=k['shift'].to_numpy();key=f'{sid}_{trial}_{truth}'
    else:
        trial='observed';truth='real_flag';f=s.ft;w=s.wa;shift=np.zeros(len(c));key='retro_'+sid
    q={k[5:]:v for k,v in row.items() if k.startswith('wide_')}
    res=screen(s,sid,f,w,c,shift,q,dict(wide_after_orbit=True),dat,row,V/'retrospective'/key)
    return dict(source_id=sid,trial=trial,truth=truth,reference=True,quality_screened=row['quality_screened'],predictive_screened=row['predictive_screened'],delta_al=row.get('delta_al'),al_improvement=row.get('al_improvement'),absolute_pass=row.get('absolute_pass'),conventional_pass=row.get('conventional_pass'),visit_pass=row.get('visit_pass'),**res)
def main():
    a=pd.read_csv(ROOT/'03_validation/phase8/injection_scores.csv',dtype={'source_id':str,'trial':str});r=pd.read_csv(ROOT/'03_validation/phase8/retrospective_flags.csv',dtype={'source_id':str})
    jobs=[(ROOT/'01_data/phase7',row,True) for row in a[a.wide_after_orbit].to_dict('records')]
    for row in r.to_dict('records'):
        dat=ROOT/'01_data'/('pilot' if row['cohort']=='phase6_pilot' else 'phase7');jobs.append((dat,row,False))
    assert len(jobs)==23
    ans=[]
    with cf.ProcessPoolExecutor(max_workers=3) as ex:
        for f in cf.as_completed([ex.submit(worker,x) for x in jobs]):
            z=f.result();ans.append(z);print('BRIDGE',len(ans),z['truth'],z['joint_supported'],z['conditional_predictive'],flush=True)
    pd.DataFrame(ans).to_csv(V/'retrospective_scores.csv',index=False)
if __name__=='__main__':main()
