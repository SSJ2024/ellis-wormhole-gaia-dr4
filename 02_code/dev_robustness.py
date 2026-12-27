"""Exploratory sensitivity of the detected Ellis injections to one dropped transit.
The diagnostic was motivated by the observed control false flags, not a frozen rule.
"""
import pandas as pd,numpy as np,json,concurrent.futures
from dev_fit import Search,track,MODELS,V

def run(job):
 sid,group,nf,na=job;s=Search(sid,nf,na);out=[]
 for q in group:
  trial=q['trial'];p=pd.read_csv(V/'injections'/f'{sid}_{trial}_ellis_phot.csv',dtype={'transit_id':str}).set_index('transit_id');a=pd.read_csv(V/'injections'/f'{sid}_{trial}_ellis_ast.csv',dtype={'transit_id':str}).set_index('transit_id');f=p.loc[s.p.transit_id,'flux'].to_numpy();w=a.loc[s.a.transit_id,'al'].to_numpy();part={}
  for name,fun in MODELS.items():
   x=np.array([q[name+'_t0'],np.log(q[name+'_tE']),np.log(abs(q[name+'_u0'])),q[name+'_phi'],q[name+'_piE']]);sign=np.sign(q[name+'_u0']);th=q[name+'_thetaE'];_,_,u=track(s.tp,s.e,s.n,x,sign);mag,_=fun(u);m=mag/s.sf;f0=(m@(f/s.sf))/(m@m);ue,un,u=track(s.ta,s.ae,s.an,x,sign);_,sc=fun(u);shift=th*sc*(ue*s.s+un*s.c);base=np.linalg.lstsq(s.Xw,(w-shift)/s.sw,rcond=None)[0];wp=s.X@base+shift;part[name]=pd.DataFrame({'id':s.p.transit_id,'g':((f-f0*mag)/s.sf)**2}).merge(pd.DataFrame({'id':s.a.transit_id,'al':((w-wp)/s.sw)**2}),on='id')
  z=part['point'].merge(part['ellis'],on='id',suffixes=('_p','_e'));z['d']=z.g_p+z.al_p-z.g_e-z.al_e;assert abs(z.d.sum()-q['delta'])<1e-4;drop=str(z.loc[z.d.idxmax(),'id']);ss=Search(sid,nf,na,drop_transit=drop);rep=ss.compare(p.loc[ss.p.transit_id,'flux'].to_numpy(),a.loc[ss.a.transit_id,'al'].to_numpy(),'joint');out.append(dict(source_id=sid,trial=trial,true_tE=q['true_tE'],true_thetaE=q['true_thetaE'],original_delta=q['delta'],dropped_transit=drop,dropped_contribution=z.d.max(),refit_delta=rep['delta'],refit_ellis_improvement=rep['ellis_improvement'],refit_flag=rep['ellis_flag']))
 return out
if __name__=='__main__':
 r=pd.read_csv(V/'dev_scores.csv',dtype={'source_id':str,'trial':str});r=r[(r.truth=='ellis')&(r['mode']=='joint')&r.ellis_flag];cfg=json.loads((V/'dev_settings.json').read_text());jobs=[(sid,g.to_dict('records'),cfg['phot_scale'],cfg['ast_scale']) for sid,g in r.groupby('source_id')];out=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=7) as ex:
  fs=[ex.submit(run,j) for j in jobs]
  for f in concurrent.futures.as_completed(fs):
   ans=f.result();out.extend(ans);print(ans[0]['source_id'],sum(x['refit_flag'] for x in ans),len(ans),flush=True);pd.DataFrame(out).to_csv(V/'injection_leave_one_out.csv',index=False)
 print('SURVIVED',sum(x['refit_flag'] for x in out),'/',len(out),flush=True)
