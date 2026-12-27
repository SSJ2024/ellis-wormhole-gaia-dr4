"""Idealized timing coverage on real development Gaia transits (not detector efficiency).
Use rectilinear nearly central point-source peak/dip windows; ignore parallax, blending and noise.
"""
import numpy as np,pandas as pd
import dev_fit as F
from holdout_fit import select_path
from phase4_physics import theta_mas,MAS,PC
ROOT=F.ROOT;V=ROOT/'03_validation/phase4'
N=10000
def hits(t,l,h):return np.searchsorted(t,h,side='right')>np.searchsorted(t,l,side='left')
if __name__=='__main__':
 d=pd.read_csv(ROOT/'01_data/development/sample.csv',dtype={'source_id':str});d=d[d['class']=='stable'];out=[]
 select_path(False)
 for i,r in d.iterrows():
  s=F.Search(r.source_id,1.,1.);t=np.sort(s.tp);t0=np.random.default_rng(74021+i).uniform(t.min(),t.max(),N)
  for a in [1,10,100,1000,10000,100000,1000000]:
   th=theta_mas(a,4,8)
   for speed in [10.,100.]:
    te=th*MAS*4*1000*PC/(speed*1000*86400);peak=hits(t,t0-.5*te,t0+.5*te);before=hits(t,t0-2.17*te,t0-1.17*te);after=hits(t,t0+1.17*te,t0+2.17*te)
    out.append(dict(source_id=r.source_id,throat_radius_km=a,speed_kms=speed,tE_days=te,placements=N,peak_sampled=int(peak.sum()),both_shoulders_sampled=int((before&after).sum()),all_three_sampled=int((peak&before&after).sum())))
 df=pd.DataFrame(out);df.to_csv(V/'cadence_by_star.csv',index=False)
 ag=df.groupby(['throat_radius_km','speed_kms','tE_days'],as_index=False)[['placements','peak_sampled','both_shoulders_sampled','all_three_sampled']].sum()
 ag['peak_pct']=100*ag.peak_sampled/ag.placements;ag['all_three_pct']=100*ag.all_three_sampled/ag.placements
 ag.to_csv(V/'cadence_summary.csv',index=False);print(ag.to_string(index=False))
