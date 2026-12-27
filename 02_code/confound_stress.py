"""Synthetic non-lensing confound stress test on development observations."""
import numpy as np,pandas as pd,concurrent.futures as cf
import dev_fit as F
from holdout_fit import select_path,robust
ROOT=F.ROOT;V=ROOT/'03_validation/holdout'
def run(job):
 sid,index=job;select_path(False);s=F.Search(sid,1.,1.);rng=np.random.default_rng(298531+index);t=s.tp;w=s.wa
 t0=rng.uniform(t.min(),t.max());depth=[.025,.05,.12][index%3];dur=[12.,30.,80.][index%3]
 # Eclipsing-like repeating gaussian primary and secondary eclipses; width 0.035 phase.
 per=[2.5,20.,100.][index%3];phase=((t-t0)/per+.5)%1-.5;secondary=(phase%1)-.5
 periodic=-depth*np.exp(-.5*(phase/.035)**2)-.5*depth*np.exp(-.5*(secondary/.04)**2)
 # Two simple localized dust/occultation-like events, deliberately retaining real residuals.
 single=-depth*np.exp(-.5*((t-t0)/dur)**2)
 pair=-depth*(np.exp(-.5*((t-t0-dur*1.7)/(dur*.55))**2)+np.exp(-.5*((t-t0+dur*1.7)/(dur*.55))**2))
 out=[]
 for kind,curve in [('periodic_eclipses',periodic),('single_dip',single),('two_dips',pair)]:
  f=s.ft+s.fbase*curve
  q=s.compare(f,w,'joint');r=robust(s,sid,f,w,q,'joint')
  out.append(dict(source_id=sid,truth=kind,depth=depth,duration=dur,period=per if kind=='periodic_eclipses' else np.nan,injected_time=t0,maximum_sampled_dimming=-min(curve),**q,**r))
 return out
if __name__=='__main__':
 d=pd.read_csv(ROOT/'01_data/development/sample.csv',dtype={'source_id':str});d=d[d['class']=='stable'];out=[]
 with cf.ProcessPoolExecutor(max_workers=4) as ex:
  for fut in cf.as_completed([ex.submit(run,(r.source_id,i)) for i,r in d.iterrows()]):
   a=fut.result();out.extend(a);pd.DataFrame(out).to_csv(V/'synthetic_confound_scores.csv',index=False);print('CONFOUND',a[0]['source_id'],[(r['truth'],r['ellis_flag'],r['robust_flag']) for r in a],flush=True)
