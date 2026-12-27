"""First-pass fits to real matched transit photometry + along-scan astrometry.
Unblended point-source models; annual relative parallax projected using Gaia's
own per-transit parallax factors. Profile baseline linear coefficients.
"""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from lens import point,ellis,checks
from prepare import ROOT,TREF,matrix

def main():
    arg=argparse.ArgumentParser();arg.add_argument('--phot-floor',type=float,default=.005);arg.add_argument('--ast-floor',type=float,default=.15);arg.add_argument('--starts',type=int,default=32);arg.add_argument('--tag',default='primary');arg.add_argument('--photometry',choices=['fov','ccd'],default='fov');arg.add_argument('--drop-transit',default=None);opt=arg.parse_args()
    dat=ROOT/'01_data/derived';p=pd.read_csv(dat/('photometry_transit.csv' if opt.photometry=='fov' else 'photometry_ccd_transit.csv'),dtype={'transit_id':str});a=pd.read_csv(dat/'astrometry_transit.csv',dtype={'transit_id':str})
    if opt.drop_transit is not None:
        p=p[p.transit_id!=opt.drop_transit].copy();a=a[a.transit_id!=opt.drop_transit].copy()
    tp=p.g_obs_time.to_numpy();ta=a.t.to_numpy();ft=p.g_flux.to_numpy();wt=a.w.to_numpy();sf=np.hypot(p.g_flux_error.to_numpy(),opt.phot_floor*ft);sw=np.hypot(a.sigma.to_numpy(),opt.ast_floor)
    pe=p.p_e.to_numpy();pn=p.p_n.to_numpy();ae=a.p_e.to_numpy();an=a.p_n.to_numpy();s=a.sin.to_numpy();c=a.cos.to_numpy();X=matrix(a);Xw=X/sw[:,None];Xw4=Xw[:,:4];P=np.linalg.pinv(Xw);P4=np.linalg.pinv(Xw4)
    def baseline(y,physical=False):
        z=P@(y/sw)
        if physical and (z[4]<.01 or z[4]>1.):
            z[4]=np.clip(z[4],.01,1.);z[:4]=P4@((y-z[4]*X[:,4])/sw)
        return z
    def track(t,e,n,x,sign):
        t0,lt,lu,lp,angle,lth=x;te=np.exp(lt);u0=sign*np.exp(lu);pie=np.exp(lp);theta=np.exp(lth);q=(t-t0)/te
        ue=q*np.cos(angle)-u0*np.sin(angle)-pie*e;un=q*np.sin(angle)+u0*np.cos(angle)-pie*n
        return ue,un,np.hypot(ue,un),theta
    def evaluate(x,sign,model):
        _,_,u,_=track(tp,pe,pn,x,sign);mag,_=model(u);f0=np.dot(mag/sf,ft/sf)/np.dot(mag/sf,mag/sf);fp=f0*mag
        ue,un,u,theta=track(ta,ae,an,x,sign);_,scale=model(u);shift=theta*scale*(ue*s+un*c)
        b=baseline(wt-shift,physical=True);wp=X@b+shift
        return np.r_[(ft-fp)/sf,(wt-wp)/sw],(f0,b,fp,wp,shift)
    bas=baseline(wt);f0=np.average(ft,weights=sf**-2);chi0=np.sum(((ft-f0)/sf)**2)+np.sum(((wt-X@bas)/sw)**2)
    # Independent starts in both impact signs + broad angles; time region anchored
    # to the peak of the known event, not an all-window discovery search.
    peak=tp[np.argmax(ft)];rng=np.random.default_rng(20261226)
    lo=np.array([peak-250,np.log(10),np.log(.02),np.log(.001),-8*np.pi,np.log(.1)])
    hi=np.array([peak+250,np.log(500),np.log(3),np.log(1),8*np.pi,np.log(20)])
    summary={'settings':vars(opt),'counts':{'photometry':len(tp),'astrometry':len(ta)},'constant_flux_five_parameter_chi2':float(chi0),'model_checks':checks(),'models':{}}
    predictions=pd.DataFrame({'transit_id':a.transit_id,'t_bjd_minus_2455197_5':ta,'al_observed_mas':wt,'al_sigma_mas':sw,'al_baseline_no_lens_mas':X@bas})
    photpred=pd.DataFrame({'transit_id':p.transit_id,'t_bjd_minus_2455197_5':tp,'g_flux':ft,'g_flux_sigma':sf})
    for name,model in [('point',point),('ellis',ellis)]:
        results=[]
        for sign in (-1,1):
            for j in range(opt.starts):
                angle=2*np.pi*j/opt.starts; x0=np.array([peak+rng.normal(0,20),np.log(rng.uniform(60,160)),np.log(rng.uniform(.4,1.1)),np.log(rng.uniform(.04,.2)),angle,np.log(rng.uniform(2,7))]);x0=np.clip(x0,lo+1e-6,hi-1e-6)
                res=least_squares(lambda x:evaluate(x,sign,model)[0],x0,bounds=(lo,hi),max_nfev=450,x_scale=[100,1,1,1,1,1],ftol=1e-9,xtol=1e-9)
                results.append((float(res.fun@res.fun),sign,res))
        results.sort(key=lambda z:z[0]);chi,sign,res=results[0];x=res.x;err,aux=evaluate(x,sign,model);fbase,b,fp,wp,shift=aux;t0,lt,lu,lp,ang,lth=x
        cov=np.linalg.pinv(res.jac.T@res.jac);sd=np.sqrt(np.maximum(np.diag(cov),0));dof=len(err)-12
        stats=dict(chi2=chi,chi2_g=float(err[:len(tp)]@err[:len(tp)]),chi2_al=float(err[len(tp):]@err[len(tp):]),dof=dof,delta_chi2_vs_baseline=float(chi0-chi),t0_bjd_minus_2455197_5=float(t0),tE_days=float(np.exp(lt)),tE_local_sigma_days=float(np.exp(lt)*sd[1]),u0=float(sign*np.exp(lu)),piE=float(np.exp(lp)),thetaE_mas=float(np.exp(lth)),thetaE_local_sigma_mas=float(np.exp(lth)*sd[5]),angle_deg=float(np.rad2deg(ang)%360),baseline_flux=float(fbase),source_astrometry=dict(zip(['east_offset_mas','north_offset_mas','pmra_masyr','pmdec_masyr','parallax_mas'],b.tolist())),successful_starts=sum(x[2].success for x in results),near_minimum_starts=sum(x[0]-chi<.01 for x in results),starts_total=len(results),at_bound=bool(np.any(np.isclose(x,lo,atol=1e-5)|np.isclose(x,hi,atol=1e-5))),local_sigma_warning='Curvature only; not calibrated confidence intervals; parallax bounds/noise and multi-modal fitting matter.')
        summary['models'][name]=stats;print(name,json.dumps(stats,indent=2),flush=True)
        predictions[name+'_al_model_mas']=wp;predictions[name+'_al_baseline_mas']=X@b;predictions[name+'_lensing_shift_mas']=shift;photpred[name+'_flux_model']=fp
    summary['delta_chi2_ellis_minus_point']=summary['models']['ellis']['chi2']-summary['models']['point']['chi2'];print('delta chi2 Ellis - point:',summary['delta_chi2_ellis_minus_point'])
    for df,n in [(predictions,'astrometry_predictions'),(photpred,'photometry_predictions')]:df.to_csv(ROOT/'03_validation'/f'{opt.tag}_{n}.csv',index=False)
    (ROOT/'03_validation'/f'{opt.tag}_fit.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':main()
