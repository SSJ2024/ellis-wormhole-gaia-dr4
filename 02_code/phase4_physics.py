"""Theoretical uniform disk curves and physical-size interpretation; not observational limits."""
import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar
from finite_source import disk
from lens import point,ellis
from dev_fit import ROOT
V=ROOT/'03_validation/phase4'
PC=3.085677581491367e16;MAS=np.pi/(180*3600*1000);RSUN=6.957e8
def theta_mas(a_km,Dl_kpc,Ds_kpc):
 a=a_km*1000;dl=Dl_kpc*1000*PC;ds=Ds_kpc*1000*PC
 return ((np.pi/4*a*a*(ds-dl)/(dl**2*ds))**(1/3))/MAS
def physical(theta,te,dl,ds):
 rad=theta*MAS;DL=dl*1000*PC;DS=ds*1000*PC
 a=np.sqrt((4/np.pi)*rad**3*DL**2*DS/(DS-DL))/1000
 v=rad*DL/(te*86400)/1000
 return a,v
if __name__=='__main__':
 rows=[];curves=[]
 u=np.unique(np.r_[np.geomspace(.01,1,90),np.linspace(1,9,321)])
 for rho in [0.,.01,.1,.5,1.,2.,4.]:
  ae,ce=disk(u,rho,ellis);ap,cp=disk(u,rho,point)
  j=int(np.argmin(ae));z=minimize_scalar(lambda x:float(disk(np.array([x]),rho,ellis)[0][0]),bounds=(u[max(j-1,0)],u[min(j+1,len(u)-1)]),method='bounded',options={'xatol':1e-7})
  rows.append(dict(rho=rho,min_A=float(z.fun),u_at_min=float(z.x),max_demag_percent=float(100*(1-z.fun)),max_centroid_difference_thetaE=float(np.max(np.abs((ce-cp)*u)))))
  curves.extend(dict(rho=rho,u=float(x),ellis_A=float(a),point_A=float(b),ellis_centroid_thetaE=float(c*x),point_centroid_thetaE=float(d*x)) for x,a,b,c,d in zip(u,ae,ap,ce,cp))
 pd.DataFrame(rows).to_csv(V/'finite_source_theory.csv',index=False);pd.DataFrame(curves).to_csv(V/'finite_source_curves.csv',index=False)
 r=[]
 for a in [1.,10.,100.,1000.,10000.,100000.,1000000.]:
  th=theta_mas(a,4,8);te=(th*MAS*4*1000*PC)/(100*1000*86400);test,_=physical(th,te,4,8);assert np.isclose(a,test)
  r.append(dict(throat_radius_km=a,thetaE_mas=th,tE_days_at_100kms=te,tE_days_at_10kms=10*te,rho_solar_radius=RSUN/(8*1000*PC)/(th*MAS),rho_100_solar_radius=100*RSUN/(8*1000*PC)/(th*MAS)))
 pd.DataFrame(r).to_csv(V/'physical_examples.csv',index=False)
 # Interpret the earlier 72 Ellis placements only assuming D_S=8 kpc, using injected relative parallax (piE*thetaE).
 d=pd.read_csv(ROOT/'03_validation/development/dev_scores.csv',dtype={'source_id':str,'trial':str});d=d[(d.truth=='ellis')&(d['mode']=='joint')].copy()
 dl=1/(1/8+d.true_piE*d.true_thetaE);a,v=physical(d.true_thetaE,d.true_tE,dl,8)
 d['assumed_source_distance_kpc']=8;d['inferred_lens_distance_kpc']=dl;d['implied_throat_radius_km']=a;d['implied_transverse_velocity_kms']=v;d['rho_solar_radius']=RSUN/(8*1000*PC)/(d.true_thetaE*MAS);d['rho_100_solar_radius']=d.rho_solar_radius*100
 d[['source_id','trial','true_thetaE','true_tE','true_piE','assumed_source_distance_kpc','inferred_lens_distance_kpc','implied_throat_radius_km','implied_transverse_velocity_kms','rho_solar_radius','rho_100_solar_radius','ellis_flag']].to_csv(V/'previous_injection_physical_mapping.csv',index=False)
 print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(r).to_string(index=False));print(d[['inferred_lens_distance_kpc','implied_throat_radius_km','implied_transverse_velocity_kms']].describe())
