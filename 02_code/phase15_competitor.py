"""Phase 15R replacement full-data composite conventional competitors.
P13b conditional AL cross-fit remains untouched; these are in-sample BIC vetoes.
"""
import numpy as np
from scipy.optimize import least_squares, nnls
import dev_fit as F
import phase8_detector as P8
import phase13_detector as P13
K_ELLIS=13
K_JOINT=19 # 13 point parameters + envelope center,width and four harmonic coefficients
K_SMOOTH=15 # 5 astrometric linear + 4 G linear + 2 G shape + 2 AL linear + 2 AL shape
HARMONICS=(2,3)
WIDTHS=(20.,40.,80.,160.,320.,600.)
def _bounded_al(s,wy,lens,al):
    L=s.pro(lens/s.sw);A=al/s.sw[:,None];A=A-s.U@(s.U.T@A);y=s.pro(wy)
    M=np.column_stack([L,A]);co=np.linalg.lstsq(M,y,rcond=None)[0]
    if not 0<=co[0]<=P13.THMAX:
        th=float(np.clip(co[0],0,P13.THMAX));co=np.r_[th,np.linalg.lstsq(A,y-L*th,rcond=None)[0]]
    return y-M@co,co
def _basis(s,c,k):
    angle=np.arctan2(c.sin.to_numpy(),c.cos.to_numpy());t=c.t.to_numpy()
    ap=P8.match(np.arctan2(s.s,s.c),s.a.transit_id,s.p.transit_id)
    idx=c.transit_id.map({v:i for i,v in enumerate(s.a.transit_id)}).to_numpy(dtype=int)
    wt=1/c.sigma.to_numpy()**2;den=np.bincount(idx,weights=wt,minlength=len(s.ta));assert np.all(den>0)
    qc=wt*np.where(c.agis,1.,1.75)*np.cos(k*angle);qs=wt*np.where(c.agis,1.,1.75)*np.sin(k*angle)
    gc,gs=np.cos(2*ap),np.sin(2*ap)
    def basis(t0,width):
        e=np.exp(-.5*((t-t0)/width)**2);g=np.exp(-.5*((s.tp-t0)/width)**2)
        G=np.column_stack([g*gc,g*gs])
        AL=np.column_stack([np.bincount(idx,weights=e*qc,minlength=len(den))/den,np.bincount(idx,weights=e*qs,minlength=len(den))/den])
        return G,AL
    return basis
def _physical(s,p,sign):
    x=p[:5];fr=p[5];m=F.MODELS['point']
    _,_,u=F.track(s.tp,s.e,s.n,x,sign);mag,_=m(u)
    ue,un,u=F.track(s.ta,s.ae,s.an,x,sign);ma,sc=m(u)
    return 1+fr*(mag-1),sc*(ue*s.s+un*s.c)*(fr*ma/(1-fr+fr*ma))
def _seed(q,name):
    v=[q[f'p13b_uw_{name}_{x}'] for x in ['t0','tE','u0','phi','piE','frac']]
    return np.array([v[0],np.log(v[1]),np.log(abs(v[2])),v[3],v[4],v[5]]),float(np.sign(v[2]) or 1)
def joint_point_scan(s,c,f,w,q,k):
    """Both impact signs, two physical starts, diversified envelope grid; joint least squares."""
    fy=f/s.sf;wy=w/s.sw;basis=_basis(s,c,k)
    lo=np.r_[s.lo,.2,s.tp.min(),np.log(15.)];hi=np.r_[s.hi,1.,s.tp.max(),np.log(600.)]
    lo[1]=np.log(P13.TE_MIN);hi[1]=np.log(P13.TE_MAX);hi[4]=P13.PIE_MAX
    def calc(p,sign,details=False):
        mag,lens=_physical(s,p,sign);g,a=basis(p[6],np.exp(p[7]));M=np.column_stack([mag,g])/s.sf[:,None]
        bg=np.linalg.lstsq(M,fy,rcond=None)[0]
        if bg[0]<0:bg=np.r_[0.,np.linalg.lstsq(M[:,1:],fy,rcond=None)[0]]
        rg=fy-M@bg;ra,ba=_bounded_al(s,wy,lens,a);res=np.r_[rg,ra]
        if details:
            pred_g=np.column_stack([mag,g])@bg;shift=lens*ba[0]+a@ba[1:]
            pos=np.linalg.lstsq(s.Xw,(w-shift)/s.sw,rcond=None)[0]
            return res,bg,ba,pred_g,s.X@pos+shift
        return res
    # Score deterministic envelope grid at each seed; refine best diverse basins from both signs.
    env=[(t,np.log(width)) for width in WIDTHS for t in np.linspace(s.tp.min(),s.tp.max(),max(9,int(np.ceil((s.tp.max()-s.tp.min())/max(20,width/2)))+1))]
    best=None;counts=0;converged=0
    for name in ('point','ellis'):
        p0,sg0=_seed(q,name)
        for sign in (sg0,-sg0):
            cand=[]
            for t,lw in env:
                p=np.clip(np.r_[p0,t,lw],lo+1e-7,hi-1e-7);r=calc(p,sign);cand.append((float(r@r),p))
            cand.sort(key=lambda a:a[0]);seen=[]
            for val,p in cand:
                if any(abs(p[6]-z[6])<max(15.,np.exp(p[7])*.35) and abs(p[7]-z[7])<.5 for z in seen):continue
                seen.append(p)
                if best is None or val<best[0]:best=(val,p.copy(),sign)
                r=least_squares(lambda x:calc(x,sign),p,bounds=(lo,hi),x_scale=[100,1,1,1,.3,.3,100,1],max_nfev=200,ftol=1e-7,xtol=1e-7,gtol=1e-7)
                counts+=1;converged+=int(r.success);val=float(r.fun@r.fun)
                if val<best[0]:best=(val,r.x.copy(),sign)
                if len(seen)>=2:break
    chi,p,sg=best;res,bg,ba,pg,pa=calc(p,sg,True)
    ec=float(q['p13b_uw_ellis_chi2']);n=len(f)+len(w);gap=float(chi-ec+(K_JOINT-K_ELLIS)*np.log(n))
    assert np.isfinite(gap) and np.isfinite(res).all()
    return dict(chi2=chi,bic_minus_ellis=gap,harmonic=k,sign=sg,t0=p[0],tE=np.exp(p[1]),u0=sg*np.exp(p[2]),phi=p[3],piE=p[4],frac=p[5],thetaE=ba[0],base_flux=bg[0],scan_t0=p[6],scan_width=np.exp(p[7]),phot_cos=bg[1],phot_sin=bg[2],al_cos=ba[1],al_sin=ba[2],n_starts=counts,n_converged=converged,pred_G=pg,pred_AL=pa)
def smooth_asymmetric(s,f,w,q):
    """Independent G bump/two dips and AL Gaussian center/width, with nonnegative G amplitudes."""
    fy=f/s.sf;ya=s.pro(w/s.sw);lo=np.array([s.tp.min(),np.log(10.)]);hi=np.array([s.tp.max(),np.log(600.)])
    def gcalc(p,detail=False):
        t,l=p;width=np.exp(l);k=lambda a:np.exp(-.5*((s.tp-a)/width)**2)
        M=np.column_stack([np.ones(len(s.tp)),k(t),-k(t-2*width),-k(t+2*width)])/s.sf[:,None]
        # Scale the response to tame flux units, preserve exact nonnegative fit.
        scale=max(np.linalg.norm(fy),1.);co=nnls(M,fy/scale,maxiter=100)[0]*scale;res=fy-M@co
        return (res,co,M@co*s.sf) if detail else res
    def acalc(p,detail=False):
        t,l=p;env=np.exp(-.5*((s.ta-t)/np.exp(l))**2);M=np.column_stack([env*s.s,env*s.c]);A=M/s.sw[:,None];A=A-s.U@(s.U.T@A);co=np.linalg.lstsq(A,ya,rcond=None)[0];res=ya-A@co
        if detail:
            sh=M@co;pos=np.linalg.lstsq(s.Xw,(w-sh)/s.sw,rcond=None)[0];return res,co,s.X@pos+sh
        return res
    def fit(fun):
        grid=[]
        for width in WIDTHS:
            for t in np.linspace(lo[0],hi[0],max(12,int(np.ceil((hi[0]-lo[0])/max(15.,width/2)))+1)):
                p=np.array([t,np.log(width)]);r=fun(p);grid.append((float(r@r),p))
        grid.sort(key=lambda x:x[0]);best=grid[0];seeds=[]
        for v,p in grid:
            if any(abs(p[0]-z[0])<max(15,np.exp(p[1])*.35) and abs(p[1]-z[1])<.4 for z in seeds):continue
            seeds.append(p)
            r=least_squares(fun,np.clip(p,lo+1e-7,hi-1e-7),bounds=(lo,hi),x_scale=[60,1],max_nfev=180,ftol=1e-8,xtol=1e-8,gtol=1e-8)
            v=float(r.fun@r.fun)
            if v<best[0]:best=(v,r.x)
            if len(seeds)>=6:break
        return best
    gg,gp=fit(gcalc);aa,ap=fit(acalc);rg,gco,pg=gcalc(gp,True);ra,aco,pa=acalc(ap,True);chi=gg+aa
    return dict(chi2=chi,bic_minus_ellis=float(chi-q['p13b_uw_ellis_chi2']+(K_SMOOTH-K_ELLIS)*np.log(len(f)+len(w))),g_t0=gp[0],g_width=np.exp(gp[1]),al_t0=ap[0],al_width=np.exp(ap[1]),g_base=gco[0],g_bump=gco[1],g_dip_left=gco[2],g_dip_right=gco[3],al_sin=aco[0],al_cos=aco[1],pred_G=pg,pred_AL=pa)
